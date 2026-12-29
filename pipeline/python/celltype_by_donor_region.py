#!/usr/bin/env python3
"""Cell counts per donor x region x cell type for one or more typed cohorts, read from obs only.

Each row also counts the cells at or above MIN_LEAF_DEPTH total counts. Below that depth the
InSituTree leaf call is unreliable while the compartment call still holds, so a figure of leaf
types should use n_cells_leaf_depth and a figure of compartments can use n_cells.

Writes <output> with one row per cohort x donor x region x cell type that has any cells
(n_cells, n_cells_leaf_depth). plot_celltype_by_donor.py draws it.

Usage:
    python pipeline/python/celltype_by_donor_region.py \\
        --typed postmortem=postmortem_typed.h5ad --output celltype_by_donor_region.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from lowsignal_by_donor_region import (
    DEPTH_COL, DONOR_COL, LABEL_COL, REGION_COL, parse_typed, read_obs,
)

MIN_LEAF_DEPTH = 100
MISSING = "nan"


def count_cells(frame: pd.DataFrame, cohort: str) -> pd.DataFrame:
    keys = [DONOR_COL, REGION_COL, LABEL_COL]
    deep = frame[DEPTH_COL] >= MIN_LEAF_DEPTH
    table = (frame.assign(deep=deep).groupby(keys, observed=True)["deep"]
             .agg(n_cells="size", n_cells_leaf_depth="sum").reset_index())
    table.insert(0, "cohort", cohort)
    return table


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--typed", action="append", required=True, metavar="COHORT=H5AD",
                   help="cohort name and typed AnnData; repeat per cohort")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()

    tables = []
    for cohort, path in parse_typed(args.typed).items():
        frame = read_obs(path)
        table = count_cells(frame, cohort)
        if table["n_cells"].sum() != len(frame):
            raise SystemExit(f"ERROR: {cohort}: {table['n_cells'].sum():,} cells counted, "
                             f"{len(frame):,} in obs")
        unannotated = int(((frame[DONOR_COL] == MISSING) | (frame[REGION_COL] == MISSING)).sum())
        print(f"{cohort}: {len(frame):,} cells, {frame[DONOR_COL].nunique()} donors, "
              f"{frame[LABEL_COL].nunique()} cell types, regions {sorted(frame[REGION_COL].unique())}; "
              f"{table['n_cells_leaf_depth'].sum():,} at >= {MIN_LEAF_DEPTH} counts; "
              f"{unannotated:,} without a donor or region", flush=True)
        tables.append(table)

    pd.concat(tables, ignore_index=True).to_csv(args.output, index=False)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
