#!/usr/bin/env python3
"""Tests for marker_enrichment_by_depth.py on deterministic counts with exact answers.

60 gene probes + 1 negative probe. Reference profiles: type A is high on genes 0-19, B on
20-39, C on 40-59, so A's 20 markers are exactly genes 0-19.

Per-cell counts (gene totals):
  real A, shallow    genes 0-19 x6, rest x1      = 160   (A-marker fraction 0.75)
  forced A, shallow  every gene x2               = 120   (flat; A-marker fraction 1/3)
  Low_signal         every gene x2               = 120
  real A, deep       genes 0-19 x40, rest x5     = 1000
The negative probe carries 500 counts in every cell and must be ignored.

Surgical shallow bin: 10 real A + 10 forced A + 10 Low_signal.
Postmortem tumour shallow bin: 10 real A + 10 Low_signal; 10 forced A in contralateral tissue
must be excluded.

Runnable under pytest or directly:
    python pipeline/python/tests/test_marker_enrichment_by_depth.py
"""
import contextlib
import io
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

_PY_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_PY_DIR))
import marker_enrichment_by_depth as med  # noqa: E402

SCRIPT = _PY_DIR / "marker_enrichment_by_depth.py"
N_GENES = 60
GENES = [f"G{i}" for i in range(N_GENES)]
NEG = "NegPrb1"


def _profiles():
    prof = pd.DataFrame(0.1, index=GENES, columns=["A", "B", "C"])
    for j, cell_type in enumerate(prof.columns):
        prof.iloc[j * 20:(j + 1) * 20, j] = 10.0
    return prof


def _cell(kind):
    counts = np.zeros(N_GENES + 1)
    if kind == "real_shallow":
        counts[:N_GENES] = 1
        counts[:20] = 6
    elif kind in ("forced", "low"):
        counts[:N_GENES] = 2
    elif kind == "real_deep":
        counts[:N_GENES] = 5
        counts[:20] = 40
    counts[N_GENES] = 500
    return counts


def _write(path, spec):
    """spec: list of (kind, label, region, n)."""
    rows, obs = [], []
    for kind, label, region, n in spec:
        for _ in range(n):
            rows.append(_cell(kind))
            obs.append({"cell_type": label, "Region": region,
                        "total_counts": float(_cell(kind)[:N_GENES].sum()), "Case": "D1"})
    obs = pd.DataFrame(obs, index=[f"{path.stem}_{i}" for i in range(len(obs))])
    for col in ("cell_type", "Region", "Case"):
        obs[col] = obs[col].astype("category")
    var = pd.DataFrame({"probe_type": ["gene"] * N_GENES + ["negprobe"]}, index=GENES + [NEG])
    ad.AnnData(X=sp.csr_matrix(np.vstack(rows)), obs=obs, var=var).write_h5ad(path)
    return path


def _surgical(tmp):
    return _write(tmp / "surgical.h5ad", [
        ("real_shallow", "A", "Surgical", 10), ("forced", "A", "Surgical", 10),
        ("low", "Low_signal", "Surgical", 10), ("real_deep", "A", "Surgical", 10)])


def _postmortem(tmp):
    return _write(tmp / "postmortem.h5ad", [
        ("real_shallow", "A", "Tumor bulk", 10), ("low", "Low_signal", "Infiltrating edge", 10),
        ("forced", "A", "Contralateral uninvolved", 10), ("real_deep", "A", "Tumor bulk", 10)])


def test_markers_are_the_type_specific_genes():
    markers = med.select_markers(_profiles(), pd.Index(GENES))
    print({k: v[:3] for k, v in markers.items()})
    assert sorted(markers["A"]) == sorted(GENES[:20])
    assert sorted(markers["C"]) == sorted(GENES[40:60])


def test_forced_shallow_calls_lower_enrichment_against_the_strict_cohort():
    med.MIN_GROUP_CELLS, med.CHUNK_CELLS = 5, 7     # small groups; several chunks
    markers = med.select_markers(_profiles(), pd.Index(GENES))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        surg = med.cohort_table(_surgical(tmp), "surgical", False, markers).set_index(["cell_type", "depth_bin"])
        post = med.cohort_table(_postmortem(tmp), "postmortem", True, markers).set_index(["cell_type", "depth_bin"])
    print(surg.to_string(), post.to_string(), sep="\n")
    # surgical shallow A: (10*120 + 10*40) / (10*160 + 10*120) = 0.5714; bin: 2000/4000 = 0.5
    assert abs(surg.loc[("A", "100-200"), "marker_frac"] - 1600 / 2800) < 1e-12
    assert abs(surg.loc[("A", "100-200"), "enrichment"] - (1600 / 2800) / 0.5) < 1e-12
    assert abs(surg.loc[("A", "100-200"), "low_signal_null"] - (1 / 3) / 0.5) < 1e-12
    # postmortem tumour shallow A: 1200/1600 = 0.75; bin: 1600/2800; contralateral excluded
    assert post.loc[("A", "100-200"), "n_cells"] == 10
    assert abs(post.loc[("A", "100-200"), "enrichment"] - 0.75 / (1600 / 2800)) < 1e-12
    assert surg.loc[("A", "100-200"), "enrichment"] < post.loc[("A", "100-200"), "enrichment"]
    # deep A is the only deep group in both: enrichment exactly 1, frac 800/1000
    assert surg.loc[("A", "800-1300"), "marker_frac"] == 0.8
    assert np.isnan(surg.loc[("A", "800-1300"), "low_signal_null"]), "no Low_signal cells deep"
    assert "Low_signal" not in surg.index.get_level_values("cell_type"), "no profile, no row"


def test_cohort_comparison_uses_raw_marker_share_and_reports_baselines():
    med.MIN_GROUP_CELLS, med.CHUNK_CELLS = 5, 7
    markers = med.select_markers(_profiles(), pd.Index(GENES))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        table = pd.concat([med.cohort_table(_surgical(tmp), "surgical", False, markers),
                           med.cohort_table(_postmortem(tmp), "postmortem", True, markers)])
    wide = med.compare_cohorts(table, "surgical", "postmortem")
    print(wide.to_string())
    shallow = wide.loc[("A", "100-200")]
    # raw: (1600/2800) / 0.75; baselines: 0.5 / (1600/2800)
    assert abs(shallow["raw_ratio"] - (1600 / 2800) / 0.75) < 1e-12
    assert abs(shallow["baseline_ratio"] - 0.5 / (1600 / 2800)) < 1e-12
    assert wide.loc[("A", "800-1300"), "raw_ratio"] == 1.0

    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        med._print_summary(table, "surgical", "postmortem", split_suffix="A")
    printed = out.getvalue()
    print(printed)
    assert "RAW marker share" in printed
    assert "*A: 30 surgical cells" in printed, "suffix group summarised on its own"
    assert "not *A" not in printed, "an empty group is skipped"


def test_end_to_end_writes_tables_and_markers():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        prof = tmp / "profiles.csv"
        _profiles().rename_axis("gene").to_csv(prof)
        out = subprocess.run(
            [sys.executable, str(SCRIPT), "--typed", f"surgical={_surgical(tmp)}",
             "--typed", f"postmortem={_postmortem(tmp)}", "--pair", "surgical:postmortem",
             "--profiles", str(prof), "--output", str(tmp / "enr.csv")],
            capture_output=True, text=True)
        print(out.stdout, out.stderr)
        assert out.returncode == 0
        assert "from 60 gene probes both cohorts carry" in out.stdout, "negative probe excluded"
        table = pd.read_csv(tmp / "enr.csv")
        assert set(table["cohort"]) == {"surgical", "postmortem"}
        used = pd.read_csv(tmp / "enr_markers.csv")
        assert len(used) == 60 and NEG not in set(used["gene"])


def test_rejects_an_anndata_without_probe_types():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bare = tmp / "bare.h5ad"
        obs = pd.DataFrame({"cell_type": ["A"], "Region": ["Surgical"], "total_counts": [1.0]},
                           index=["c0"])
        ad.AnnData(X=sp.csr_matrix(np.ones((1, 2))), obs=obs).write_h5ad(bare)
        prof = tmp / "profiles.csv"
        _profiles().rename_axis("gene").to_csv(prof)
        out = subprocess.run(
            [sys.executable, str(SCRIPT), "--typed", f"a={bare}", "--typed", f"b={bare}",
             "--pair", "a:b", "--profiles", str(prof), "--output", str(tmp / "x.csv")],
            capture_output=True, text=True)
        print(out.stderr)
        assert out.returncode != 0 and "lacks 'probe_type'" in out.stderr


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
