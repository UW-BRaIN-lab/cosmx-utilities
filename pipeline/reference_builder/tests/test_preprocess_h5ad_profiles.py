#!/usr/bin/env python3
"""Tests for preprocess_h5ad_profiles.py on a tiny synthetic CELLxGENE-style H5AD.

Checks the per-type mean against a hand computation, duplicate-symbol summing,
Ensembl->feature_name mapping, --obs-filter, --min-cells, and that a
log-normalized X is refused when no raw slot exists.

Run:  uv run --with assertpy --with pandas --with numpy --with anndata --with scipy python pipeline/reference_builder/tests/test_preprocess_h5ad_profiles.py
"""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path
from typing import NamedTuple

import anndata as ad
import numpy as np
import pandas as pd
from assertpy import assert_that
from scipy.sparse import csr_matrix

SCRIPT = Path(__file__).resolve().parents[1] / "preprocess_h5ad_profiles.py"
GENE_SYMBOLS = ["SLC17A7", "GAD1", "MBP", "MBP"]  # MBP duplicated on purpose
ENSEMBL_IDS = ["ENSG1", "ENSG2", "ENSG3", "ENSG4"]
CELL_TYPES = ["L2/3 IT"] * 4 + ["Sst"] * 3 + ["Rare"] * 1
DISEASE = ["normal", "normal", "dementia", "normal", "normal", "dementia", "normal", "normal"]


def make_h5ad(path: Path, counts: np.ndarray, raw_in_raw: bool = False) -> None:
    obs = pd.DataFrame({"Supertype": CELL_TYPES, "disease": DISEASE},
                       index=[f"c{i}" for i in range(len(CELL_TYPES))])
    var = pd.DataFrame({"feature_name": GENE_SYMBOLS}, index=ENSEMBL_IDS)
    adata = ad.AnnData(X=csr_matrix(counts), obs=obs, var=var)
    if raw_in_raw:
        adata.raw = ad.AnnData(X=csr_matrix(counts), var=var)
        adata.X = csr_matrix(np.log1p(counts))
    adata.write_h5ad(path)


def run(*args: str) -> subprocess.CompletedProcess:
    cmd = [sys.executable, "-I", str(SCRIPT), *args]
    print("  $", " ".join(cmd))
    res = subprocess.run(cmd, capture_output=True, text=True)
    print(res.stdout[-1500:], res.stderr[-1500:])
    return res


class Setup(NamedTuple):
    counts: np.ndarray
    h5ad: Path
    out: Path
    base: list[str]  # the script's arguments, without --obs-filter


def _setup(tmp: Path) -> Setup:
    rng = np.random.default_rng(0)
    counts = rng.integers(0, 20, size=(len(CELL_TYPES), len(GENE_SYMBOLS))).astype(np.float32)
    h5ad, out = tmp / "a.h5ad", tmp / "out.csv"
    make_h5ad(h5ad, counts)
    base = ["--h5ad", str(h5ad), "--cell-type-col", "Supertype", "--min-cells", "2",
            "--chunk-size", "3", "--prefix", "SEAAD_", "--output", str(out)]
    return Setup(counts, h5ad, out, base)


def test_means_dups_and_min_cells(tmp_path: Path) -> None:
    setup = _setup(tmp_path)
    counts = setup.counts
    assert_that(run(*setup.base).returncode).is_equal_to(0)
    prof = pd.read_csv(setup.out, index_col=0)
    assert_that(list(prof.columns)).is_equal_to(["SEAAD_L2/3 IT", "SEAAD_Sst"])  # Rare dropped
    assert_that(list(prof.index)).is_equal_to(["GAD1", "MBP", "SLC17A7"])
    expect_l23 = counts[:4].mean(axis=0)
    np.testing.assert_allclose(prof.loc["SLC17A7", "SEAAD_L2/3 IT"], expect_l23[0])
    np.testing.assert_allclose(prof.loc["MBP", "SEAAD_L2/3 IT"], expect_l23[2] + expect_l23[3])
    np.testing.assert_allclose(prof.loc["GAD1", "SEAAD_Sst"], counts[4:7, 1].mean())


def test_obs_filter(tmp_path: Path) -> None:
    setup = _setup(tmp_path)
    assert_that(run(*setup.base, "--obs-filter", "disease=normal").returncode).is_equal_to(0)
    prof = pd.read_csv(setup.out, index_col=0)
    normal = np.array(DISEASE) == "normal"
    l23 = normal & (np.array(CELL_TYPES) == "L2/3 IT")
    np.testing.assert_allclose(prof.loc["GAD1", "SEAAD_L2/3 IT"], setup.counts[l23, 1].mean())


def test_bad_obs_filter_value_is_refused(tmp_path: Path) -> None:
    base = _setup(tmp_path).base
    assert_that(run(*base, "--obs-filter", "disease=nope").returncode).is_not_equal_to(0)


def test_raw_slot_preferred_over_lognormalized_X(tmp_path: Path) -> None:
    counts, h5ad, out, base = _setup(tmp_path)
    make_h5ad(h5ad, counts, raw_in_raw=True)
    assert_that(run(*base).returncode).is_equal_to(0)
    prof = pd.read_csv(out, index_col=0)
    expect_l23 = counts[:4].mean(axis=0)
    np.testing.assert_allclose(prof.loc["SLC17A7", "SEAAD_L2/3 IT"], expect_l23[0])


def test_lognormalized_X_without_raw_is_refused(tmp_path: Path) -> None:
    setup = _setup(tmp_path)
    make_h5ad(setup.h5ad, np.log1p(setup.counts))
    res = run(*setup.base)
    assert_that(res.returncode).is_not_equal_to(0)
    assert_that(res.stdout + res.stderr).contains("non-integer")


def main() -> None:
    for test in (test_means_dups_and_min_cells, test_obs_filter,
                 test_bad_obs_filter_value_is_refused,
                 test_raw_slot_preferred_over_lognormalized_X,
                 test_lognormalized_X_without_raw_is_refused):
        print(test.__name__)
        with tempfile.TemporaryDirectory() as tmp:
            test(Path(tmp))
    print("ALL PASSED")


if __name__ == "__main__":
    main()
