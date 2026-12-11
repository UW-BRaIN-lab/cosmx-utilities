#!/usr/bin/env python3
"""Tests for lowsignal_by_donor_region.py on synthetic typed cohorts with exact answers.

Cohort "surgical": donors D1, D2, each Region "Surgical"; D2 also has a second region, so the
pooled pairing must combine both. Cohort "postmortem": D1 in Tumor bulk + Infiltrating edge
+ Contralateral, D2 in Tumor bulk only (no edge), D3 only in postmortem (unpaired).

Runnable under pytest or directly:
    python pipeline/python/tests/test_lowsignal_by_donor_region.py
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
import lowsignal_by_donor_region as lsd  # noqa: E402

SCRIPT = _PY_DIR / "lowsignal_by_donor_region.py"
TYPED_LABEL = "OPC-like"


def _block(donor, region, n_low, n_typed, depth_low, depth_typed):
    """n_low Low_signal cells at depth_low and n_typed typed cells at depth_typed."""
    return pd.DataFrame({
        "Case": [donor] * (n_low + n_typed),
        "Region": [region] * (n_low + n_typed),
        "cell_type": [lsd.LOW_SIGNAL] * n_low + [TYPED_LABEL] * n_typed,
        "total_counts": [float(depth_low)] * n_low + [float(depth_typed)] * n_typed,
    })


def _surgical_obs():
    return pd.concat([
        _block("D1", "Surgical", 10, 90, 200, 1500),        # 10% LS
        _block("D2", "Surgical", 5, 45, 200, 1800),         # pooled with the next: 10/100
        _block("D2", "Surgical_rim", 5, 45, 200, 1800),
    ], ignore_index=True)


def _postmortem_obs():
    return pd.concat([
        _block("D1", "Tumor bulk", 40, 60, 150, 700),       # 40% LS
        _block("D1", "Infiltrating edge", 50, 50, 150, 600),
        _block("D1", "Contralateral uninvolved", 30, 70, 150, 800),
        _block("D2", "Tumor bulk", 5, 95, 150, 2000),       # D2 lower LS postmortem, deeper
        _block("D3", "Tumor bulk", 20, 80, 150, 900),
    ], ignore_index=True)


def _write_h5ad(obs, path):
    obs = obs.copy()
    obs.index = [f"{path.stem}_{i}" for i in range(len(obs))]
    for col in ("Case", "Region", "cell_type"):
        if col in obs.columns:
            obs[col] = obs[col].astype("category")
    ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs).write_h5ad(path)


def _with_flag(obs):
    return obs.assign(low_signal=obs["cell_type"] == lsd.LOW_SIGNAL)


def test_summarise_counts_and_medians():
    table = lsd.summarise(_with_flag(_postmortem_obs()), "postmortem").set_index(["Case", "Region"])
    print(table.to_string())
    bulk = table.loc[("D1", "Tumor bulk")]
    assert bulk["n_cells"] == 100 and bulk["n_low_signal"] == 40
    assert bulk["frac_low_signal"] == 0.40
    assert bulk["median_total_counts"] == 700.0, "60 of 100 cells sit at 700"
    assert bulk["median_total_counts_typed"] == 700.0
    assert len(table) == 5


def test_paired_pools_cohort_a_regions_and_keeps_missing_regions():
    paired = lsd.paired_view(_with_flag(_surgical_obs()), _with_flag(_postmortem_obs()),
                             "surgical", "postmortem").set_index("Case")
    print(paired.to_string())
    assert list(paired.index) == ["D1", "D2"], "D3 has no surgical cells, so it is unpaired"
    assert paired.loc["D2", "surgical_n"] == 100, "both surgical regions of D2 pooled"
    assert paired.loc["D2", "surgical_LS"] == 0.10
    assert paired.loc["D1", "postmortem_bulk_LS"] == 0.40
    assert paired.loc["D1", "postmortem_edge_LS"] == 0.50
    assert paired.loc["D1", "postmortem_bulk_depth"] == 700.0
    assert np.isnan(paired.loc["D2", "postmortem_edge_LS"]), "D2 has no edge tissue"
    assert paired.loc["D2", "postmortem_edge_n"] == 0
    assert "Contralateral" not in " ".join(paired.columns), "only tumour regions are paired"


def test_end_to_end_writes_tables_and_counts_donors():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        _write_h5ad(_surgical_obs(), tmp / "surgical.h5ad")
        _write_h5ad(_postmortem_obs(), tmp / "postmortem.h5ad")
        out = subprocess.run(
            [sys.executable, str(SCRIPT),
             "--typed", f"surgical={tmp / 'surgical.h5ad'}",
             "--typed", f"postmortem={tmp / 'postmortem.h5ad'}",
             "--pair", "surgical:postmortem",
             "--output", str(tmp / "ls.csv")],
            capture_output=True, text=True)
        print(out.stdout, out.stderr)
        assert out.returncode == 0
        table = pd.read_csv(tmp / "ls.csv", dtype={"Case": str})
        assert set(table["cohort"]) == {"surgical", "postmortem"} and len(table) == 8
        paired = pd.read_csv(tmp / "ls_paired.csv", dtype={"Case": str})
        assert list(paired["Case"]) == ["D1", "D2"]
        assert "surgical Low_signal below postmortem bulk: 1 of 2 donors" in out.stdout
        assert "surgical deeper than postmortem bulk: 1 of 2 donors" in out.stdout
        assert "surgical Low_signal below postmortem edge: 1 of 1 donors" in out.stdout


def test_rejects_missing_columns_and_unknown_pair():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        _write_h5ad(_surgical_obs().drop(columns=["Region"]), tmp / "noregion.h5ad")
        _write_h5ad(_surgical_obs(), tmp / "surgical.h5ad")
        missing = subprocess.run(
            [sys.executable, str(SCRIPT), "--typed", f"s={tmp / 'noregion.h5ad'}",
             "--output", str(tmp / "x.csv")], capture_output=True, text=True)
        print(missing.stderr)
        assert missing.returncode != 0 and "lacks ['Region']" in missing.stderr
        bad_pair = subprocess.run(
            [sys.executable, str(SCRIPT), "--typed", f"surgical={tmp / 'surgical.h5ad'}",
             "--pair", "surgical:postmortem", "--output", str(tmp / "x.csv")],
            capture_output=True, text=True)
        print(bad_pair.stderr)
        assert bad_pair.returncode != 0 and "unknown: ['postmortem']" in bad_pair.stderr


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
