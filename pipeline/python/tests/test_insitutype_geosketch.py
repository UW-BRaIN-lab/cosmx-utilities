#!/usr/bin/env python3
"""Tests for the InSituType geosketch anchor path: insitutype_geosketch.py (the draw),
export_embedding.py, pipeline/R/geosketch_plaids.R (the plaid step, run with a stand-in binning
function so it does not need InSituType installed) and prep_insitutype_anchor.py's modes.

Runnable under pytest or directly:
    python pipeline/python/tests/test_insitutype_geosketch.py
"""
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

_PY_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_PY_DIR))
import insitutype_geosketch as ig  # noqa: E402

PREP = _PY_DIR / "prep_insitutype_anchor.py"
EXPORT = _PY_DIR / "export_embedding.py"
PLAIDS_R = _PY_DIR.parent / "R" / "geosketch_plaids.R"
# Stand-in for InSituType::geoSketch_get_plaid: bins on the first feature only, returns a named
# character vector like the real one. The real binning is InSituType's; this tests our plumbing.
STAND_IN_R = """
geoSketch_get_plaid <- function(X, N, alpha = 0.1, max_iter = 200, returnBins = FALSE, minCellsPerBin = 1) {
  plaid <- as.character(floor(X[, 1]))
  names(plaid) <- rownames(X)
  plaid
}
"""


def test_weights_are_one_over_plaid_size():
    assert ig.plaid_weights(np.array([7, 7, 7, 7, 2])).tolist() == [0.25, 0.25, 0.25, 0.25, 1.0]


def test_draw_is_distinct_sorted_and_seeded():
    plaids = np.repeat(np.arange(20), 50)
    first = ig.sample_from_plaids(plaids, 300, seed=1)
    assert first.size == 300 and np.unique(first).size == 300 and np.all(np.diff(first) > 0)
    assert np.array_equal(first, ig.sample_from_plaids(plaids, 300, seed=1))
    assert not np.array_equal(first, ig.sample_from_plaids(plaids, 300, seed=2))


def test_draw_matches_sequential_weighted_sampling():
    """The Efraimidis-Spirakis draw must give the same inclusion probabilities as R's
    sample(prob = 1 / plaid size, replace = FALSE), which draws one cell at a time."""
    plaids = np.array([0, 1, 2, 2, 2, 2, 2, 2, 2, 2])
    weights = ig.plaid_weights(plaids)
    reps, n = 20_000, 3
    rng = np.random.default_rng(0)
    sequential = np.zeros(plaids.size)
    for _ in range(reps):
        sequential[rng.choice(plaids.size, n, replace=False, p=weights / weights.sum())] += 1
    keyed = np.zeros(plaids.size)
    for seed in range(reps):
        keyed[ig.sample_from_plaids(plaids, n, seed=seed)] += 1
    print("inclusion, sequential:", np.round(sequential / reps, 3).tolist())
    print("inclusion, keyed:     ", np.round(keyed / reps, 3).tolist())
    assert np.abs(sequential - keyed).max() / reps < 0.02


def test_a_small_plaid_is_drawn_whole():
    """The point of coarse plaids: a 5-cell population in its own plaid survives a 30% draw."""
    plaids = np.r_[np.repeat(np.arange(10), 100), np.full(5, 99)]
    kept = [int((ig.sample_from_plaids(plaids, 300, seed=s) >= 1000).sum()) for s in range(50)]
    print(f"rare plaid cells kept over 50 draws: min {min(kept)}, mean {np.mean(kept):.2f} of 5; "
          f"a random draw keeps {5 * 300 / 1005:.1f}")
    assert np.mean(kept) > 4.5


def test_plaid_summary_reports_coarseness():
    summary = ig.plaid_summary(np.array([1, 1, 1, 2, 3]))
    assert summary["n_plaids"] == 3 and summary["max_cells"] == 3
    assert abs(summary["share_cells_alone"] - 0.4) < 1e-9


def _clustered_h5ad(path: Path, n_cells: int = 600) -> pd.Index:
    rng = np.random.default_rng(0)
    var = pd.DataFrame({"probe_type": ["gene"] * 8 + ["negprobe"] * 2},
                       index=[f"G{i}" for i in range(8)] + ["Neg1", "Neg2"])
    obs = pd.DataFrame({"slide_id": np.repeat(["SA", "SB", "SC"], n_cells // 3),
                        "leiden": (np.arange(n_cells) % 4).astype(str)},
                       index=[f"S{i // 200}_F1_C{i}" for i in range(n_cells)])
    adata = ad.AnnData(sp.csr_matrix(rng.poisson(2, (n_cells, 10)).astype(np.float32)),
                       obs=obs, var=var)
    adata.obsm["X_pearson_pca"] = rng.normal(0, 3, size=(n_cells, 30)).astype(np.float32)
    adata.write_h5ad(path)
    return adata.obs_names


def _run(*cmd, env=None):
    out = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, env=env)
    print(out.stdout, out.stderr)
    return out


def test_export_embedding_keeps_the_first_pcs():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        names = _clustered_h5ad(tmp / "clustered.h5ad")
        assert _run(sys.executable, EXPORT, "--h5ad", tmp / "clustered.h5ad",
                    "--output", tmp / "emb.h5", "--n-pcs", "20").returncode == 0
        with h5py.File(tmp / "emb.h5") as f:
            assert f["embedding"].shape == (600, 20)
            assert [x.decode() for x in f["cell_id"][:3]] == list(names[:3])


def _r_ready() -> bool:
    if shutil.which("Rscript") is None:
        return False
    probe = subprocess.run(["Rscript", "-e", "library(hdf5r); library(data.table)"],
                           capture_output=True)
    return probe.returncode == 0


def test_r_plaid_step_and_prep_end_to_end():
    if not _r_ready():
        print("SKIP: Rscript with hdf5r + data.table not available")
        return
    import os
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        names = _clustered_h5ad(tmp / "clustered.h5ad")
        (tmp / "stand_in.R").write_text(STAND_IN_R)
        assert _run(sys.executable, EXPORT, "--h5ad", tmp / "clustered.h5ad",
                    "--output", tmp / "emb.h5", "--n-pcs", "20").returncode == 0
        env = {**os.environ, "GEOSKETCH_R_SOURCE": str(tmp / "stand_in.R")}
        r = _run("Rscript", PLAIDS_R, tmp / "emb.h5", tmp / "plaids.csv", "50", "20", env=env)
        assert r.returncode == 0, r.stderr
        assert "cells per plaid" in r.stderr
        plaids = pd.read_csv(tmp / "plaids.csv")
        assert list(plaids.columns) == ["cell_id", "plaid"] and plaids["cell_id"].tolist() == list(names)
        emb = ad.read_h5ad(tmp / "clustered.h5ad").obsm["X_pearson_pca"]
        expected = pd.Series(np.floor(emb[:, 0])).factorize()[0]
        assert pd.Series(plaids["plaid"]).factorize()[0].tolist() == expected.tolist(), \
            "plaids follow the binning function on the right (cells x dims) orientation"

        out = _run(sys.executable, PREP, "--clustered-h5ad", tmp / "clustered.h5ad",
                   "--output", tmp / "anchor_input.h5", "--sample-mode", "geosketch",
                   "--plaids-csv", tmp / "plaids.csv", "--n-cells", "150")
        assert out.returncode == 0, out.stderr
        with h5py.File(tmp / "anchor_input.h5") as f:
            assert tuple(f["counts/shape"][()]) == (8, 150), "genes x cells, gene probes only"
        sidecar = pd.read_csv(tmp / "anchor_cells.csv")
        assert list(sidecar.columns) == ["cell_id", "slide_id", "plaid"] and len(sidecar) == 150
        assert "drawn with probability 1 / plaid size" in out.stdout


def test_prep_refuses_plaids_from_another_anndata():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        _clustered_h5ad(tmp / "clustered.h5ad")
        pd.DataFrame({"cell_id": ["other_F1_C1"], "plaid": [1]}).to_csv(tmp / "plaids.csv", index=False)
        out = _run(sys.executable, PREP, "--clustered-h5ad", tmp / "clustered.h5ad",
                   "--output", tmp / "a.h5", "--sample-mode", "geosketch",
                   "--plaids-csv", tmp / "plaids.csv", "--n-cells", "10")
        assert out.returncode != 0 and "different AnnData" in out.stderr


def test_prep_refuses_geosketch_without_plaids():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        _clustered_h5ad(tmp / "clustered.h5ad")
        out = _run(sys.executable, PREP, "--clustered-h5ad", tmp / "clustered.h5ad",
                   "--output", tmp / "a.h5", "--sample-mode", "geosketch", "--n-cells", "10")
        assert out.returncode != 0 and "--plaids-csv" in out.stderr


def test_prep_stratified_column_mode_still_works():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        _clustered_h5ad(tmp / "clustered.h5ad")
        out = _run(sys.executable, PREP, "--clustered-h5ad", tmp / "clustered.h5ad",
                   "--output", tmp / "anchor_input.h5", "--cluster-mode", "column",
                   "--cap-per-stratum", "10")
        assert out.returncode == 0, out.stderr
        sidecar = pd.read_csv(tmp / "anchor_cells.csv")
        assert list(sidecar.columns) == ["cell_id", "slide_id", "leiden"] and len(sidecar) == 120
        assert "Anchor cells per stratum: min 10" in out.stdout


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
