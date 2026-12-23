#!/usr/bin/env python3
"""Keep a type's pinned cells only where that type can exist.

With `refit = TRUE`, InSituType rebuilds each named profile as the mean of its pinned cells, so
a pool drawn partly from the wrong tissue becomes a profile of the wrong tissue. On the retina
refit (2026-12-22) 79b's 500 `Mona_myelinating Schwann cell` pinned cells were 47% adjacent
soft tissue but 39% white matter and optic nerve, where the myelinating cells are
oligodendrocytes. The refit turned that blend into a myelin profile that took 95,402 cells,
92% of them in brain and optic nerve. `Mona_Schwann cell` was worse: 31.6% of its pinned cells
sat in retina, which has no Schwann cells.

This removes the pinned cells of the named types whose Region is outside an allowed set and
passes every other row through unchanged, so a fit on the output differs from one on the input
only in those types' pinned cells.

It refuses rather than guesses:
    - a --type or --allowed-region spelled differently from the data (a typo would otherwise
      filter nothing, or everything, and the fit would still run);
    - a restricted type's pinned cell that is missing from the AnnData, whose Region it cannot
      check;
    - a restricted type left with INSUFFICIENT_ANCHORS_THRESH or fewer pinned cells, the count
      at which InSituType itself drops a type.

Terminology: "pinned cells" are InSituType's `anchors`; the CSV keeps that column name.

    uv run python pipeline/python/filter_anchors_by_region.py \\
        --anchors union_anchors.csv --h5ad combined_qc.h5ad \\
        --type "Mona_Schwann cell" --type "Mona_myelinating Schwann cell" \\
        --allowed-region "Adjacent soft tissue" --allowed-region Choroid \\
        --output union_anchors_by_region.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

from anchor_regions import load_anchors

# InSituType's default `insufficient_anchors_thresh`: a type with this many pinned cells or
# fewer is "removed from consideration" when InSituType picks its own.
INSUFFICIENT_ANCHORS_THRESH = 20


def cell_regions(h5ad: Path, region_col: str) -> pd.Series:
    """Region of every cell in the AnnData, indexed by cell id. Reads obs only, backed."""
    adata = ad.read_h5ad(h5ad, backed="r")
    try:
        obs = adata.obs
        if region_col not in obs.columns:
            raise ValueError(f"obs has no {region_col!r}; it has {list(obs.columns)[:12]}")
        return pd.Series(obs[region_col].astype(str).to_numpy(),
                         index=obs.index.astype(str), name="region")
    finally:
        adata.file.close()


def filter_anchors(anchors: pd.DataFrame, regions: pd.Series, restricted_types: list[str],
                   allowed_regions: list[str],
                   min_kept: int = INSUFFICIENT_ANCHORS_THRESH,
                   ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Drop the restricted types' pinned cells outside `allowed_regions`.

    Returns the kept rows (every column and the row order of `anchors`) and a report with one
    row per restricted type and Region: n_pinned, and whether that Region was kept.
    """
    unknown_types = sorted(set(restricted_types) - set(anchors["anchor_type"]))
    if unknown_types:
        raise ValueError(f"no pinned cells of type {unknown_types}; the list has "
                         f"{sorted(anchors['anchor_type'].unique())}")
    unknown_regions = sorted(set(allowed_regions) - set(regions.unique()))
    if unknown_regions:
        raise ValueError(f"no cell has Region {unknown_regions}; the regions are "
                         f"{sorted(regions.unique())}")

    restricted = anchors["anchor_type"].isin(restricted_types)
    restricted_cells = anchors.loc[restricted, "cell_id"]
    unplaced = restricted_cells[~restricted_cells.isin(regions.index)]
    if len(unplaced):
        raise ValueError(f"{len(unplaced)} pinned cell(s) of the restricted types are not in "
                         f"the AnnData, so their Region cannot be checked, e.g. "
                         f"{unplaced.head(3).tolist()}")

    region_of_row = anchors["cell_id"].map(regions)
    outside = restricted & ~region_of_row.isin(allowed_regions)
    kept = anchors.loc[~outside]

    report = (pd.DataFrame({"anchor_type": anchors.loc[restricted, "anchor_type"],
                            "region": region_of_row[restricted]})
              .value_counts().rename("n_pinned").reset_index()
              .sort_values(["anchor_type", "n_pinned"], ascending=[True, False],
                           ignore_index=True))
    report["kept"] = report["region"].isin(allowed_regions)

    n_kept = kept.loc[kept["anchor_type"].isin(restricted_types), "anchor_type"].value_counts()
    too_few = {t: int(n_kept.get(t, 0)) for t in restricted_types
               if n_kept.get(t, 0) <= min_kept}
    if too_few:
        raise ValueError(f"after the Region filter these types keep {min_kept} or fewer pinned "
                         f"cells, which InSituType would drop: {too_few}")
    return kept, report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--anchors", type=Path, required=True,
                        help="pinned-cell list: cell_id, anchor_type, any other columns")
    parser.add_argument("--h5ad", type=Path, required=True,
                        help="the QC'd AnnData the fit was built from (read backed, obs only)")
    parser.add_argument("--type", dest="types", action="append", required=True,
                        help="a type to restrict; repeat for several")
    parser.add_argument("--allowed-region", dest="allowed_regions", action="append",
                        required=True, help="a Region the restricted types may keep; repeat")
    parser.add_argument("--region-col", default="Region")
    parser.add_argument("--output", type=Path, required=True,
                        help="the filtered pinned-cell list, same columns as --anchors")
    parser.add_argument("--report", type=Path,
                        help="per type and Region counts (default: <output stem>_report.csv)")
    args = parser.parse_args(argv)

    anchors = load_anchors(args.anchors)
    try:
        regions = cell_regions(args.h5ad, args.region_col)
        kept, report = filter_anchors(anchors, regions, args.types, args.allowed_regions)
    except ValueError as err:
        sys.exit(f"ERROR: {err}")

    print(f"{args.anchors.name}: {len(anchors):,} pinned cells over "
          f"{anchors['anchor_type'].nunique()} types")
    print(f"allowed Regions: {args.allowed_regions}\n")
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(report.to_string(index=False))

    before = anchors["anchor_type"].value_counts()
    after = kept["anchor_type"].value_counts()
    print()
    for type_name in args.types:
        print(f"{type_name}: {before[type_name]:,} -> {after[type_name]:,} pinned cells")
    untouched = ~anchors["anchor_type"].isin(args.types)
    print(f"other types: {int(untouched.sum()):,} pinned cells, passed through unchanged")
    print(f"total: {len(anchors):,} -> {len(kept):,}")

    report_path = args.report or args.output.with_name(f"{args.output.stem}_report.csv")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    kept.to_csv(args.output, index=False)
    report.to_csv(report_path, index=False)
    print(f"\nWrote {args.output} and {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
