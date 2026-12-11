#!/usr/bin/env python3
"""Tests for typing_confidence_by_depth.py on synthetic cohorts with exact answers.

Cohort "surgical" (D1) is LENIENT in the shallow bin: at depth 150 only 1 of 10 cells is
Low_signal, but 6 of its 9 typed cells have a level-1 posterior of 0.5. Cohort "postmortem"
(D1 tumour bulk) keeps 8 of 10 shallow cells in Low_signal and types the other 2 confidently.
Postmortem contralateral cells must be excluded; D2 is postmortem-only, so not a shared donor.

Runnable under pytest or directly:
    python pipeline/python/tests/test_typing_confidence_by_depth.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

_PY_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_PY_DIR))
import typing_confidence_by_depth as tcd  # noqa: E402

SCRIPT = _PY_DIR / "typing_confidence_by_depth.py"
TYPED_LABEL, TYPED_COMPARTMENT = "OPC-like", "OPC_NPC"
LOW = "Low_signal"


def _cells(prefix, donor, region, depth, labels, level1_probs, leaf_prob=0.99):
    n = len(labels)
    return pd.DataFrame({
        "cell_id": [f"{prefix}_{donor}_{region[:4]}_{depth}_{i}" for i in range(n)],
        "Case": donor, "Region": region, "cell_type": labels,
        "total_counts": float(depth), "insitutype_prob": leaf_prob,
        "annotLevel_1": [LOW if lab == LOW else TYPED_COMPARTMENT for lab in labels],
        "probs_annotLevel_1": level1_probs,
    })


def _surgical():
    return pd.concat([
        _cells("s", "D1", "Surgical", 150, [LOW] + [TYPED_LABEL] * 9, [0.9] + [0.5] * 6 + [0.95] * 3),
        _cells("s", "D1", "Surgical", 1000, [TYPED_LABEL] * 10, [0.99] * 10),
    ], ignore_index=True)


def _postmortem():
    return pd.concat([
        _cells("p", "D1", "Tumor bulk", 150, [LOW] * 8 + [TYPED_LABEL] * 2, [0.9] * 8 + [0.95] * 2),
        _cells("p", "D1", "Contralateral uninvolved", 150, [TYPED_LABEL] * 10, [0.1] * 10),
        _cells("p", "D2", "Tumor bulk", 1000, [TYPED_LABEL] * 10, [0.99] * 10),
    ], ignore_index=True)


def _write(cells, tmp, name, drop_from_summary=0):
    obs = cells[["Case", "Region", "cell_type", "total_counts", "insitutype_prob"]].copy()
    obs.index = cells["cell_id"].to_numpy()
    for col in ("Case", "Region", "cell_type"):
        obs[col] = obs[col].astype("category")
    h5ad = tmp / f"{name}.h5ad"
    ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs).write_h5ad(h5ad)
    summaries = tmp / f"{name}_summaries"
    summaries.mkdir()
    summary = cells[["cell_id", "annotLevel_1", "probs_annotLevel_1"]].assign(annotLevel_2="x")
    summary = summary.iloc[drop_from_summary:]
    half = len(summary) // 2   # two slides, to exercise the concatenation
    summary.iloc[:half].to_csv(summaries / "slideA.csv", index=False)
    summary.iloc[half:].to_csv(summaries / "slideB.csv", index=False)
    return h5ad, summaries


def _run(tmp, surgical, postmortem, pair="surgical:postmortem"):
    return subprocess.run(
        [sys.executable, str(SCRIPT),
         "--typed", f"surgical={surgical[0]}", "--summaries", f"surgical={surgical[1]}",
         "--typed", f"postmortem={postmortem[0]}", "--summaries", f"postmortem={postmortem[1]}",
         "--pair", pair, "--output", str(tmp / "conf.csv")],
        capture_output=True, text=True)


def test_confidence_stats_exposes_a_lenient_shallow_bin():
    frame = tcd.add_depth_bin(_surgical().set_index("cell_id").assign(
        low_signal=lambda f: f["cell_type"] == LOW))
    stats = tcd.confidence_stats(frame, [tcd.DEPTH_BIN_COL])
    print(stats.to_string())
    shallow, deep = stats.loc["100-200"], stats.loc["800-1300"]
    assert shallow["n_cells"] == 10 and shallow["frac_low_signal"] == 0.1
    assert shallow["n_typed"] == 9 and shallow["typed_level1_median"] == 0.5
    assert abs(shallow["typed_level1_below"] - 6 / 9) < 1e-12
    assert shallow["typed_leaf_below"] == 0.0, "leaf posteriors stay high: only level 1 shows it"
    assert shallow["low_signal_level1_median"] == 0.9
    assert deep["typed_level1_below"] == 0.0 and deep["frac_low_signal"] == 0.0


def test_end_to_end_restricts_cohort_b_to_tumour_and_pairs_shared_donors():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        out = _run(tmp, _write(_surgical(), tmp, "surgical"), _write(_postmortem(), tmp, "postmortem"))
        print(out.stdout, out.stderr)
        assert out.returncode == 0
        assert "level-1 posterior found for 100.00% of cells" in out.stdout
        assert "0 cells where level-1 Low_signal and the final label disagree" in out.stdout
        by_bin = pd.read_csv(tmp / "conf.csv").set_index(["cohort", "depth_bin"])
        pm_shallow = by_bin.loc[("postmortem", "100-200")]
        assert pm_shallow["n_cells"] == 10, "contralateral cells excluded from cohort B"
        assert pm_shallow["frac_low_signal"] == 0.8 and pm_shallow["typed_level1_below"] == 0.0
        assert by_bin.loc[("surgical", "100-200"), "frac_low_signal"] == 0.1
        by_donor = pd.read_csv(tmp / "conf_by_donor.csv", dtype={"Case": str})
        assert set(by_donor["Case"]) == {"D1"}, "D2 is postmortem-only"
        assert "1 shared donors" in out.stdout


def test_fails_when_summaries_do_not_cover_the_cells():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        out = _run(tmp, _write(_surgical(), tmp, "surgical", drop_from_summary=5),
                   _write(_postmortem(), tmp, "postmortem"))
        print(out.stdout, out.stderr)
        assert out.returncode != 0 and "summaries cover only 75.00% of cells" in out.stderr


def test_rejects_a_pair_cohort_without_summaries():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        surgical = _write(_surgical(), tmp, "surgical")
        out = subprocess.run(
            [sys.executable, str(SCRIPT), "--typed", f"surgical={surgical[0]}",
             "--summaries", f"surgical={surgical[1]}", "--typed", f"postmortem={surgical[0]}",
             "--pair", "surgical:postmortem", "--output", str(tmp / "conf.csv")],
            capture_output=True, text=True)
        print(out.stderr)
        assert out.returncode != 0 and "missing: ['postmortem']" in out.stderr


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
