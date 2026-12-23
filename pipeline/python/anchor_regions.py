#!/usr/bin/env python3
"""Where in the tissue do a type's anchor cells sit?

79b reports two numbers per reference type: `med_cos`, how well its anchors match the
reference profile, and `coherence`, how well they match each other. Four types came back low
on both -- Mona_Schwann 0.14/0.32, Mona_VSMC 0.15/0.35, Mona_myelinating_Schwann 0.20/0.46,
Mona_pigmented_epithelial 0.19/0.46 -- which reads as "the tissue does not hold this type".

But all four are Mona types, and Schwann cells belong in optic nerve, not retina. A type that
really is present only in one region would have anchors CONCENTRATED there; a type that is
nothing but the least-bad match for noise would have anchors spread like the cohort. Low
coherence alone cannot tell those apart, and dropping a type from the reference on the wrong
one of them removes real biology.

So this reports, per anchor type, where its anchors landed:

    pct_of_type        the type's anchors, split across regions
    concentration      (share - baseline) / (1 - baseline), the same cohort-normalised
                       statistic 79 uses: 1.0 = every anchor is in this region, 0.0 = spread
                       exactly like the cohort, negative = avoids it. It means the same thing
                       in a region of any size, which raw percentages do not -- in a cohort
                       where one region holds most cells, nearly every type's modal region is
                       that one.

Read it beside 79b's coherence: concentrated + incoherent is a real but hard-to-profile
population, spread + incoherent is a scattering.

    uv run python pipeline/python/anchor_regions.py \
        --anchors anchors.csv --h5ad combined_qc.h5ad \
        [--anchor-report anchor_report.csv] --output-dir anchor_regions
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

# A type whose anchors sit no more densely in their best region than the cohort does is not
# localised at all. Well below 79's STRONG_CONCENTRATION (0.5), because the question here is
# only "is this better than spread evenly", not "does this type own a region".
SPREAD_CONCENTRATION = 0.10
# 79b's coherence bar for "its anchors do not resemble each other".
LOW_COHERENCE = 0.50


def load_anchors(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, dtype={"cell_id": str})
    missing = [c for c in ("cell_id", "anchor_type") if c not in frame.columns]
    if missing:
        sys.exit(f"ERROR: {path} has no {missing} column(s)")
    frame["anchor_type"] = frame["anchor_type"].astype(str)
    return frame


def concentration(shares: pd.DataFrame, baseline: pd.Series) -> pd.DataFrame:
    """Cohort-normalised localisation. Same statistic as atlas_duplicates_by_region.py.

    Kept inline rather than imported: that module keys on the FOV sheet's lowercase `region`
    and this one reads obs['Region'] straight off the QC'd AnnData the fit was built from, so
    sharing the surrounding machinery would mean reconciling two column conventions to reuse
    one line of arithmetic.
    """
    return shares.sub(baseline, axis=0).div(1 - baseline, axis=0)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--anchors", type=Path, required=True,
                        help="rank_anchors.R output: cell_id, anchor_type, ...")
    parser.add_argument("--h5ad", type=Path, required=True,
                        help="the QC'd AnnData the fit was built from (read backed, obs only)")
    parser.add_argument("--anchor-report", type=Path,
                        help="79b's per-type report, to carry med_cos and coherence across")
    parser.add_argument("--region-col", default="Region")
    parser.add_argument("--slide-col", default="slide_id")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs
    if args.region_col not in obs.columns:
        sys.exit(f"ERROR: obs has no {args.region_col!r}; it has {list(obs.columns)[:12]}")
    cohort = pd.DataFrame({
        "region": obs[args.region_col].astype(str).to_numpy(),
        "slide": (obs[args.slide_col].astype(str).to_numpy()
                  if args.slide_col in obs.columns else "NA"),
    }, index=obs.index.astype(str))
    print(f"{args.h5ad.name}: {len(cohort):,} cells, "
          f"{cohort['region'].nunique()} regions")

    anchors = load_anchors(args.anchors)
    known = anchors["cell_id"].isin(cohort.index)
    if not known.any():
        sys.exit("ERROR: no anchor cell_id appears in the AnnData -- wrong cohort?")
    if not known.all():
        print(f"WARNING: {(~known).sum():,} of {len(anchors):,} anchor cells are not in this "
              f"AnnData and are dropped -- the two should be the same cohort")
        anchors = anchors.loc[known]
    cells = anchors.join(cohort, on="cell_id")
    print(f"{len(cells):,} anchor cells across {cells['anchor_type'].nunique()} types")

    baseline = cohort["region"].value_counts(normalize=True)
    print("\nregion share of the cohort (the denominator):")
    for region, share in baseline.items():
        print(f"  {region:<28} {100 * share:5.1f}%")

    counts = pd.crosstab(cells["region"], cells["anchor_type"])
    counts = counts.reindex(index=baseline.index, fill_value=0)
    shares = counts.div(counts.sum(axis=0).replace(0, np.nan), axis=1)
    conc = concentration(shares, baseline)
    table = pd.concat({"n_anchors": counts, "pct_of_type": 100 * shares,
                       "concentration": conc}, axis=1)

    rows = []
    for type_name in counts.columns:
        column = conc[type_name]
        home = column.idxmax()
        rows.append({
            "type": type_name,
            "n_anchors": int(counts[type_name].sum()),
            "n_regions": int((counts[type_name] > 0).sum()),
            "n_slides": int(cells.loc[cells["anchor_type"] == type_name, "slide"].nunique()),
            "home_region": home,
            "home_concentration": float(column.loc[home]),
            "home_pct_of_type": float(100 * shares[type_name].loc[home]),
        })
    summary = pd.DataFrame(rows)

    if args.anchor_report is not None:
        report = pd.read_csv(args.anchor_report)
        carry = [c for c in ("median_cosine", "coherence") if c in report.columns]
        if carry:
            summary = summary.merge(report[["type", *carry]], on="type", how="left")

    summary = summary.sort_values("home_concentration")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output_dir / "anchor_regions.csv")
    summary.to_csv(args.output_dir / "anchor_region_summary.csv", index=False)

    print("\n================ anchors by region, least localised first ================")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(summary.to_string(index=False))

    if "coherence" in summary.columns:
        spread = summary["home_concentration"] < SPREAD_CONCENTRATION
        incoherent = summary["coherence"] < LOW_COHERENCE
        scattering = summary.loc[spread & incoherent, "type"].tolist()
        localised = summary.loc[~spread & incoherent, "type"].tolist()
        print(f"\nSCATTERING ({len(scattering)}): incoherent anchors, spread like the cohort. "
              f"Nothing holds these together and nothing places them; dropping the type from "
              f"the reference is the move.")
        for t in scattering:
            print(f"  {t}")
        print(f"\nLOCALISED BUT INCOHERENT ({len(localised)}): the anchors sit somewhere "
              f"specific even though they do not resemble each other. That is a real "
              f"population the profile describes badly -- do NOT drop it on coherence alone.")
        for t in localised:
            print(f"  {t}")

    print(f"\nWrote {args.output_dir / 'anchor_regions.csv'} and "
          f"{args.output_dir / 'anchor_region_summary.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
