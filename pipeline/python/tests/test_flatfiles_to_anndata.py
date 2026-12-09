#!/usr/bin/env python3
"""Tests for flatfiles_to_anndata.py on synthetic AtoMx flat files.

The regression case is slide 7706A7plusnerves (2026-12-09): its Case column holds donor 7706
for the brain FOVs and "Nerve" for the nerve FOVs. pandas parsed the long metadata file in
chunks, giving a column of mixed ints and strings that write_h5ad refused ("Can't implicitly
convert non-string objects to strings ... key 'Case'").

Runnable under pytest or directly:
    python pipeline/python/tests/test_flatfiles_to_anndata.py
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
import flatfiles_to_anndata as ff  # noqa: E402

CONVERTER = _PY_DIR / "flatfiles_to_anndata.py"
SLIDE = "7706A7plusnerves"
# Enough rows that pandas' low-memory reader parses the metadata in several chunks.
N_BRAIN, N_NERVE = 150_000, 50_000


def _write_flat_files(fdir: Path, case_by_cell: np.ndarray) -> None:
    n = case_by_cell.size
    fov = np.where(np.arange(n) < N_BRAIN, 1, 2)
    cell_id = np.arange(1, n + 1)
    rng = np.random.default_rng(0)
    expr = pd.DataFrame({"fov": fov, "cell_ID": cell_id,
                         "GFAP": rng.poisson(2, n), "Negative1": rng.poisson(0.1, n)})
    expr.to_csv(fdir / f"{SLIDE}_exprMat_file.csv.gz", index=False)
    meta = pd.DataFrame({"fov": fov, "cell_ID": cell_id, "Case": case_by_cell,
                         "Block": np.where(fov == 1, "A7", "Nerve"),
                         "Region": np.where(fov == 1, "Contralateral uninvolved", "Nerve"),
                         "Area": rng.integers(100, 5000, n)})
    meta.to_csv(fdir / f"{SLIDE}_metadata_file.csv.gz", index=False)
    pd.DataFrame({"fov": [1, 2], "x_global_px": [0.0, 1.0], "y_global_px": [0.0, 1.0]}).to_csv(
        fdir / f"{SLIDE}_fov_positions_file.csv.gz", index=False)


def test_mixed_case_column_is_read_as_text():
    with tempfile.TemporaryDirectory() as d:
        fdir = Path(d)
        _write_flat_files(fdir, np.r_[np.full(N_BRAIN, "7706"), np.full(N_NERVE, "Nerve")])
        unpatched = pd.read_csv(fdir / f"{SLIDE}_metadata_file.csv.gz")["Case"]
        kinds = set(map(type, unpatched))
        print("plain read_csv gives Case values of types:", sorted(k.__name__ for k in kinds))
        meta = ff.read_metadata(fdir / f"{SLIDE}_metadata_file.csv.gz")
        assert set(map(type, meta["Case"])) == {str}
        assert sorted(meta["Case"].unique()) == ["7706", "Nerve"]
        assert set(map(type, meta["cell_ID"])) == {str}
        assert meta["Area"].dtype.kind == "i", "non-annotation columns keep their types"


def test_converter_writes_the_mixed_case_slide():
    with tempfile.TemporaryDirectory() as d:
        fdir = Path(d)
        _write_flat_files(fdir, np.r_[np.full(N_BRAIN, "7706"), np.full(N_NERVE, "Nerve")])
        out = subprocess.run([sys.executable, str(CONVERTER), "--flatfiles-dir", str(fdir),
                              "--slide-id", SLIDE, "--output", str(fdir / "out.h5ad")],
                             capture_output=True, text=True)
        print(out.stdout[-500:], out.stderr[-2000:])
        assert out.returncode == 0
        adata = ad.read_h5ad(fdir / "out.h5ad")
        counts = adata.obs["Case"].astype(str).value_counts().to_dict()
        print("Case counts:", counts)
        assert counts == {"7706": N_BRAIN, "Nerve": N_NERVE}
        assert adata.obs_names[0] == f"{SLIDE}_F1_C1"


def test_metadata_without_annotation_columns_still_reads():
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "m.csv"
        pd.DataFrame({"fov": [1], "cell_ID": [5], "Area": [10]}).to_csv(path, index=False)
        meta = ff.read_metadata(path)
        assert meta["cell_ID"].tolist() == ["5"] and meta["Area"].tolist() == [10]


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok  {name}")
    print("all tests passed")
