#!/usr/bin/env python3
"""Tests for compare_anchor_cohorts.py.

Runnable under pytest or directly:
    python pipeline/python/tests/test_compare_anchor_cohorts.py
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
import compare_anchor_cohorts as cac  # noqa: E402

SCRIPT = _PY_DIR / "compare_anchor_cohorts.py"


def test_sampling_by_counts_and_shares_per_group():
    groups = pd.Series(["big"] * 8 + ["rare"] * 2)
    kept = {"stratified": np.array([1, 1, 0, 0, 0, 0, 0, 0, 1, 1], dtype=bool),
            "geosketch": np.array([1, 1, 1, 1, 0, 0, 0, 0, 0, 0], dtype=bool)}
    table = cac.sampling_by(groups, kept)
    print(table)
    assert table.index.tolist() == ["rare", "big"], "smallest group first"
    assert table.loc["rare", "share_stratified"] == 1.0 and table.loc["rare", "share_geosketch"] == 0.0
    assert table.loc["big", "share_ratio_geosketch_over_stratified"] == 2.0


def _fixture(tmp: Path) -> None:
    ids = [f"S{s}_F1_C{c}" for s in (1, 2) for c in range(50)]
    obs = pd.DataFrame({"leiden": ["0"] * 90 + ["7"] * 10, "slide_id": ["S1"] * 50 + ["S2"] * 50,
                        "Case": ["7488"] * 50 + ["7302"] * 50}, index=ids)
    ad.AnnData(np.zeros((100, 1), dtype=np.float32), obs=obs).write_h5ad(tmp / "clustered.h5ad")
    # Stratified kept the whole rare cluster 7; geosketch kept a spread of cluster 0 and one rare cell.
    pd.DataFrame({"cell_id": ids[:20] + ids[90:]}).to_csv(tmp / "stratified.csv", index=False)
    pd.DataFrame({"cell_id": ids[0:90:3] + ids[99:]}).to_csv(tmp / "geosketch.csv", index=False)


def test_end_to_end_tables_and_summary():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        _fixture(tmp)
        out = subprocess.run([sys.executable, str(SCRIPT), "--clustered-h5ad", str(tmp / "clustered.h5ad"),
                              "--reference-anchor-cells", str(tmp / "stratified.csv"),
                              "--test-anchor-cells", str(tmp / "geosketch.csv"),
                              "--output-dir", str(tmp / "out")], capture_output=True, text=True)
        print(out.stdout, out.stderr)
        assert out.returncode == 0, out.stderr
        by_cluster = pd.read_csv(tmp / "out" / "by_cluster.csv", dtype={"leiden": str}).set_index("leiden")
        assert by_cluster.loc["7", "share_stratified"] == 1.0
        assert by_cluster.loc["7", "share_geosketch"] == 0.1
        assert (tmp / "out" / "by_slide.csv").exists() and (tmp / "out" / "by_case.csv").exists()
        assert "in both anchors: 8 cells" in out.stdout
        assert "1 of 2 clusters have a smaller share in geosketch" in out.stdout


def test_ids_from_another_run_are_refused():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        _fixture(tmp)
        pd.DataFrame({"cell_id": ["other_F1_C1", "other_F1_C2"]}).to_csv(tmp / "wrong.csv", index=False)
        out = subprocess.run([sys.executable, str(SCRIPT), "--clustered-h5ad", str(tmp / "clustered.h5ad"),
                              "--reference-anchor-cells", str(tmp / "stratified.csv"),
                              "--test-anchor-cells", str(tmp / "wrong.csv"),
                              "--output-dir", str(tmp / "out")], capture_output=True, text=True)
        assert out.returncode != 0 and "different runs" in out.stderr


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
