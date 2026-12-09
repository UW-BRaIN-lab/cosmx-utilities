#!/usr/bin/env python3
"""Tests for match_denovo_profiles.py on two synthetic anchor fits with known answers.

The reference fit has de-novo programs a-d. The test fit relabels them and changes them:
  test b = reference a,  test c = reference b,  test e = reference b again (a split program),
  test d = a program the reference never had,   reference d is recovered by nothing.

Runnable under pytest or directly:
    python pipeline/python/tests/test_match_denovo_profiles.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

_PY_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_PY_DIR))
import match_denovo_profiles as mdp  # noqa: E402

SCRIPT = _PY_DIR / "match_denovo_profiles.py"
N_GENES = 300
GENES = [f"G{i}" for i in range(N_GENES)]


def _program(rng, base, marker_fold=12.0):
    """A cell-type profile: the shared baseline plus its own block of marker genes."""
    profile = base.copy()
    profile[rng.choice(N_GENES, 25, replace=False)] *= marker_fold
    return profile


def _write_fit(path: Path, profiles: dict, calls: dict) -> None:
    types = list(profiles)
    matrix = np.column_stack([profiles[t] for t in types])
    with h5py.File(path, "w") as f:
        f.create_dataset("profiles", data=matrix)
        f.create_dataset("profile_genes", data=np.array(GENES, dtype=object), dtype=h5py.string_dtype())
        f.create_dataset("profile_types", data=np.array(types, dtype=object), dtype=h5py.string_dtype())
        f.create_dataset("cell_id", data=np.array(list(calls), dtype=object), dtype=h5py.string_dtype())
        f.create_dataset("cell_type", data=np.array(list(calls.values()), dtype=object),
                         dtype=h5py.string_dtype())


def _fixture(tmp: Path) -> None:
    rng = np.random.default_rng(0)
    base = rng.gamma(2.0, 0.5, N_GENES)
    named = {"Oligodendrocyte": _program(rng, base), "TAM-MG": _program(rng, base)}
    programs = {k: _program(rng, base) for k in ("P1", "P2", "P3", "P4", "NEW")}

    def noisy(profile):
        return profile * rng.lognormal(0, 0.15, N_GENES)

    reference = {**named, "a": programs["P1"], "b": programs["P2"], "c": programs["P3"], "d": programs["P4"]}
    test = {**{k: noisy(v) for k, v in named.items()},
            "a": noisy(programs["P3"]), "b": noisy(programs["P1"]), "c": noisy(programs["P2"]),
            "d": noisy(programs["NEW"]), "e": noisy(programs["P2"]) * 0.97}
    # Shared cells: test b cells were reference a, test a cells were reference c.
    ref_calls = {f"cell{i}": lab for i, lab in enumerate(["a"] * 30 + ["c"] * 30 + ["b"] * 30 + ["d"] * 10)}
    test_calls = {f"cell{i}": lab for i, lab in enumerate(["b"] * 30 + ["a"] * 30 + ["c"] * 30 + ["d"] * 10)}
    test_calls.update({f"new{i}": "e" for i in range(5)})
    _write_fit(tmp / "reference.h5", reference, ref_calls)
    _write_fit(tmp / "test.h5", test, test_calls)
    pd.DataFrame({"denovo_label": ["a", "b", "c", "d"], "keep": ["TRUE", "TRUE", "FALSE", "TRUE"],
                  "new_name": ["MES1_like_denovo", "AClike_denovo", "", "OPC_denovo"],
                  "pi_annotation": ["MES1-like", "AC like", "endothelial", "OPC"]}
                 ).to_csv(tmp / "annotations.csv", index=False)


def test_adjusted_rand_index_known_values():
    same = pd.Series(list("aabbcc"))
    assert mdp.adjusted_rand_index(same, same.map({"a": "x", "b": "y", "c": "z"})) == 1.0
    assert abs(mdp.adjusted_rand_index(pd.Series(list("aabb")), pd.Series(list("abab"))) + 0.5) < 1e-9


def test_centring_separates_programs_that_raw_cosine_calls_alike():
    """Raw cosine between expression profiles is high for any pair (the shared baseline
    dominates); after centring on the mean over types, unrelated programs no longer match."""
    rng = np.random.default_rng(1)
    base = rng.gamma(2.0, 0.5, N_GENES)
    # Modest markers on a shared baseline, as in real profiles where housekeeping dominates.
    profiles = pd.DataFrame({k: _program(rng, base, marker_fold=3.0) for k in "wxyz"}, index=GENES)
    x, y = profiles["x"].to_numpy(), profiles["y"].to_numpy()
    cosine = float(x @ y / np.linalg.norm(x) / np.linalg.norm(y))
    centred = mdp.centred_log_profiles(profiles)
    r = mdp.correlation_matrix(centred[["x"]], centred[["y"]]).iat[0, 0]
    print(f"unrelated programs: raw cosine {cosine:.2f}, centred r {r:.2f}")
    assert cosine > 0.5 and r < 0.2


def test_end_to_end_calls_names_and_recovery():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        _fixture(tmp)
        out = subprocess.run([sys.executable, str(SCRIPT), "--reference-h5", str(tmp / "reference.h5"),
                              "--test-h5", str(tmp / "test.h5"), "--annotations", str(tmp / "annotations.csv"),
                              "--output-dir", str(tmp / "out")], capture_output=True, text=True)
        print(out.stdout, out.stderr)
        assert out.returncode == 0, out.stderr
        m = pd.read_csv(tmp / "out" / "test_denovo_matches.csv", dtype=str).set_index("test_denovo")
        assert m.loc["b", "best_reference"] == "a" and m.loc["b", "call"] == "matched"
        assert m.loc["a", "best_reference"] == "c" and m.loc["a", "call"] == "matched"
        assert m.loc["d", "call"] == "new" and pd.isna(m.loc["d", "new_name"])
        assert {m.loc["c", "call"], m.loc["e", "call"]} == {"matched", "merged"}
        assert m.loc["b", "new_name"] == "MES1_like_denovo", "PI name carried over"
        assert m.loc["a", "keep"] == "FALSE", "a dropped reference cluster stays dropped"
        assert m.loc["b", "shared_top_reference_label"] == "a" and m.loc["b", "shared_cells_agree"] == "True"
        recovery = pd.read_csv(tmp / "out" / "reference_denovo_recovery.csv").set_index("reference_denovo")
        assert bool(recovery.loc["d", "not_recovered"]) and not bool(recovery.loc["a", "not_recovered"])
        assert "1 new" in out.stdout and "not recovered: d" in out.stdout


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
