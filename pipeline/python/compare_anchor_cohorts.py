#!/usr/bin/env python3
"""What did two anchor cohorts each keep? The current Leiden-stratified anchor against a
geometric sketch of the same size, scored on populations neither method sampled on.

For every cohort-wide Leiden cluster (obs['leiden'], the stage-3c clustering), slide and Case,
the tables give the population's size and the share of it each anchor kept. The question the
geosketch test asks is whether the small populations survive: geosketch samples each region of
expression space in proportion to the space it covers, so a tight rare cluster can be thinned
where the stratified draw kept it whole. Sorting by_cluster.csv by n_cells puts those first.

Writes <output-dir>/by_cluster.csv, by_slide.csv, by_case.csv (when obs has Case) and prints how
many cells the two anchors share and the smallest clusters side by side.

Usage:
    python pipeline/python/compare_anchor_cohorts.py --clustered-h5ad cosmx_clustered.h5ad \\
        --reference-anchor-cells stage4_anchor/anchor_cells.csv \\
        --test-anchor-cells stage4_anchor_geosketch/anchor_cells.csv --output-dir compare/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from plot_rare_cluster_sampling import anchor_membership, reject_per_slide_labels

GROUP_KEYS = {"cluster": "leiden", "slide": "slide_id", "case": "Case"}
N_SMALLEST_SHOWN = 10


def sampling_by(groups: pd.Series, kept: dict[str, np.ndarray]) -> pd.DataFrame:
    """One row per group: its size and, per anchor, the cells kept and the share kept."""
    frame = pd.DataFrame({"group": groups.astype(str).to_numpy()})
    for name, mask in kept.items():
        frame[name] = mask
    table = frame.groupby("group").agg(n_cells=("group", "size"),
                                       **{f"n_{name}": (name, "sum") for name in kept})
    for name in kept:
        table[f"share_{name}"] = table[f"n_{name}"] / table["n_cells"]
    names = list(kept)
    if len(names) == 2:
        first, second = names
        table[f"share_ratio_{second}_over_{first}"] = (
            table[f"share_{second}"] / table[f"share_{first}"].replace(0, np.nan))
    return table.sort_values("n_cells")


def read_anchor_ids(path: Path) -> pd.Series:
    return pd.read_csv(path, usecols=["cell_id"], dtype=str)["cell_id"]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--clustered-h5ad", type=Path, required=True,
                   help="the AnnData both anchors were drawn from (obs only is read)")
    p.add_argument("--reference-anchor-cells", type=Path, required=True,
                   help="anchor_cells.csv of the current (Leiden-stratified) anchor")
    p.add_argument("--test-anchor-cells", type=Path, required=True,
                   help="anchor_cells.csv of the anchor under test (geosketch)")
    p.add_argument("--reference-label", default="stratified")
    p.add_argument("--test-label", default="geosketch")
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args()

    adata = ad.read_h5ad(args.clustered_h5ad, backed="r")
    try:
        present = [key for key in GROUP_KEYS.values() if key in adata.obs.columns]
        obs = adata.obs[present].copy()
        cell_ids = pd.Index(adata.obs_names.astype(str))
    finally:
        adata.file.close()
    for required in (GROUP_KEYS["cluster"], GROUP_KEYS["slide"]):
        if required not in obs.columns:
            sys.exit(f"ERROR: obs has no {required!r}")
    reject_per_slide_labels(obs[GROUP_KEYS["cluster"]])

    kept = {
        args.reference_label: anchor_membership(cell_ids, read_anchor_ids(args.reference_anchor_cells)),
        args.test_label: anchor_membership(cell_ids, read_anchor_ids(args.test_anchor_cells)),
    }
    both = kept[args.reference_label] & kept[args.test_label]
    for name, mask in kept.items():
        print(f"{name}: {int(mask.sum()):,} cells ({mask.mean():.1%} of {len(mask):,})")
    print(f"in both anchors: {int(both.sum()):,} cells")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for label, key in GROUP_KEYS.items():
        if key not in obs.columns:
            print(f"NOTE: obs has no {key!r}; skipping by_{label}.csv")
            continue
        table = sampling_by(obs[key].reset_index(drop=True), kept)
        table.rename_axis(key).to_csv(args.output_dir / f"by_{label}.csv")
        if label == "cluster":
            print(f"\nThe {N_SMALLEST_SHOWN} smallest cohort Leiden clusters:")
            print(table.head(N_SMALLEST_SHOWN).to_string(float_format=lambda v: f"{v:.3f}"))
            thinned = table[table[f"share_{args.test_label}"]
                            < table[f"share_{args.reference_label}"]]
            print(f"\n{len(thinned)} of {len(table)} clusters have a smaller share in "
                  f"{args.test_label} than in {args.reference_label}")
    print(f"\nWrote by_*.csv to {args.output_dir}")


if __name__ == "__main__":
    main()
