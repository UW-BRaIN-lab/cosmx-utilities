#!/usr/bin/env python3
"""Tests for celltype_by_donor_region.py and plot_celltype_by_donor.py with exact answers.

D1: bulk 40 Low_signal + 30 OPC-like (10 of them shallow) + 30 Neuron; edge 10 Oligodendrocyte.
D2: bulk 20 Low_signal only, so it has no typed cells to draw.

Runnable under pytest or directly:
    python pipeline/python/tests/test_celltype_by_donor.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from assertpy import assert_that

_PY_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_PY_DIR))
import celltype_by_donor_region as counter  # noqa: E402
import plot_celltype_by_donor as plotter  # noqa: E402

LEAVES = ["OPC-like", "Neuron", "Oligodendrocyte"]
BULK, EDGE = "Tumor bulk", "Infiltrating edge"
AT_FLOOR = float(counter.MIN_LEAF_DEPTH)


def _cells(donor, region, label, n, depth=500.0):
    return pd.DataFrame({"Case": [donor] * n, "Region": [region] * n,
                         "cell_type": [label] * n, "total_counts": [depth] * n})


def _obs():
    return pd.concat([
        _cells("D1", BULK, "Low_signal", 40), _cells("D1", BULK, "OPC-like", 20, AT_FLOOR),
        _cells("D1", BULK, "OPC-like", 10, AT_FLOOR - 1), _cells("D1", BULK, "Neuron", 30),
        _cells("D1", EDGE, "Oligodendrocyte", 10), _cells("D2", BULK, "Low_signal", 20),
    ], ignore_index=True)


def test_counts_split_at_the_leaf_depth_floor():
    table = counter.count_cells(_obs(), "pm").set_index(["Case", "Region", "cell_type"])
    print(table.to_string())
    opc = table.loc[("D1", BULK, "OPC-like")]
    assert_that(opc["n_cells"]).is_equal_to(30)
    assert_that(opc["n_cells_leaf_depth"]).described_as(
        "a cell exactly at the floor counts, one below does not").is_equal_to(20)
    assert_that(table["n_cells"].sum()).is_equal_to(130)


def test_shares_exclude_low_signal_and_keep_untyped_donor_in_totals():
    counts = counter.count_cells(_obs(), "pm")
    shares, totals = plotter.panel_table(counts, ["Case"], "n_cells_leaf_depth", LEAVES)
    print(shares.to_string(), totals.to_string(), sep="\n")
    assert_that(shares.loc["D1"].tolist()).is_equal_to([20 / 60, 30 / 60, 10 / 60])
    assert_that(list(shares.index)).is_equal_to(["D1"])
    assert_that(list(totals.index)).is_equal_to(["D1", "D2"])
    assert_that(totals["low_signal"].tolist()).is_equal_to([40 / 110, 1.0])
    assert_that(totals["n_shown"].tolist()).is_equal_to([60, 0])


def test_pool_rare_keeps_a_type_common_in_one_panel_only():
    shares = pd.DataFrame({"a": [0.98, 0.5], "b": [0.0, 0.5], "c": [0.02, 0.0]}, index=["D1", "D2"])
    pooled = plotter.pool_rare(shares, 0.05)
    print(pooled.to_string())
    assert_that(list(pooled.columns)).is_equal_to(["a", "b", plotter.OTHER])
    assert_that(np.allclose(pooled.sum(axis=1), 1.0)).is_true()


def test_unknown_label_is_refused():
    counts = counter.count_cells(_obs(), "pm")
    with pytest.raises(SystemExit, match="Oligodendrocyte"):
        plotter.panel_table(counts, ["Case"], "n_cells", ["OPC-like", "Neuron"])


def test_end_to_end_from_h5ad_to_figures():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        obs = _obs()
        obs.index = obs.index.map("cell_{}".format)
        ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs).write_h5ad(tmp / "pm.h5ad")
        for command in (
            ["celltype_by_donor_region.py", "--typed", f"pm={tmp / 'pm.h5ad'}",
             "--output", str(tmp / "counts.csv")],
            ["plot_celltype_by_donor.py", "--counts", str(tmp / "counts.csv"), "--cohort", "pm",
             "--output-dir", str(tmp / "out")],
        ):
            run = subprocess.run([sys.executable, str(_PY_DIR / command[0]), *command[1:]],
                                 capture_output=True, text=True)
            print(run.stdout, run.stderr)
            assert_that(run.returncode).is_equal_to(0)
        made = {path.name for path in (tmp / "out").iterdir()}
        print(sorted(made))
        assert_that(made).is_equal_to({
            "by_donor.pdf", "by_donor_p01.png", "by_donor_region.pdf", "by_donor_region_D1.png",
            "by_donor_region_D2.png", "by_donor_shares.csv", "by_donor_region_shares.csv"})


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
