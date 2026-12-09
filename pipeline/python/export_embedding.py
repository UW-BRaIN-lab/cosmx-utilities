#!/usr/bin/env python3
"""Write a clustered AnnData's embedding (obsm, e.g. the patient-batch scPearsonPCA PCs) and cell
ids to a small HDF5 file that R can read with hdf5r, for pipeline/R/geosketch_plaids.R.

Output: /cell_id (strings), /embedding (cells x dims, float32; hdf5r sees it transposed and the R
side orients it by the cell count). Only obsm is read; the expression matrix is never touched.

Usage:
    python pipeline/python/export_embedding.py --h5ad cosmx_clustered.h5ad --output embedding.h5 \\
        --n-pcs 20
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np

REP_KEY = "X_pearson_pca"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--rep-key", default=REP_KEY)
    p.add_argument("--n-pcs", type=int, default=0,
                   help="keep only the first N dimensions (default: all)")
    args = p.parse_args()

    adata = ad.read_h5ad(args.h5ad, backed="r")
    try:
        if args.rep_key not in adata.obsm:
            sys.exit(f"ERROR: obsm has no {args.rep_key!r}; present: {list(adata.obsm)}")
        embedding = np.asarray(adata.obsm[args.rep_key], dtype=np.float32)
        cell_id = adata.obs_names.astype(str).to_numpy()
    finally:
        adata.file.close()
    if args.n_pcs > 0:
        embedding = embedding[:, :args.n_pcs]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.output, "w") as f:
        f.create_dataset("cell_id", data=np.asarray(cell_id, dtype=object), dtype=h5py.string_dtype())
        f.create_dataset("embedding", data=embedding)
    print(f"Wrote {args.output}: {embedding.shape[0]:,} cells x {embedding.shape[1]} dims "
          f"of obsm['{args.rep_key}']")


if __name__ == "__main__":
    main()
