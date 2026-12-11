#!/usr/bin/env python3
"""Low_signal share per donor and region for one or more typed cohorts, read from obs only,
and a within-donor pairing of two of them.

The question it answers: is a cohort's Low_signal share a property of the tissue's handling
(surgical resection vs postmortem) or of the patients? Pairing the SAME donors across two
cohorts takes the patient out. Median total_counts is reported alongside, because shallower
cells fall into Low_signal more easily, so a depth difference is the first alternative to rule
out before reading a Low_signal difference as handling.

The paired view puts each donor's cells in cohort A (all its regions pooled) next to the same
donor's cells in each tumour region of cohort B.

Writes <output> with one row per cohort x donor x region (n_cells, n_low_signal,
frac_low_signal, median_total_counts, median_total_counts_typed) and <output stem>_paired.csv.

Usage:
    python pipeline/python/lowsignal_by_donor_region.py \\
        --typed surgical=surgical_typed.h5ad --typed postmortem=postmortem_typed.h5ad \\
        --pair surgical:postmortem --output lowsignal_by_donor_region.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd

LOW_SIGNAL = "Low_signal"
DONOR_COL = "Case"
REGION_COL = "Region"
LABEL_COL = "cell_type"
DEPTH_COL = "total_counts"
TUMOUR_REGIONS = {"Tumor bulk": "bulk", "Infiltrating edge": "edge"}


def read_obs(path: Path, extra: tuple[str, ...] = ()) -> pd.DataFrame:
    """Donor, region, label, depth and any `extra` obs columns for every cell, with a boolean
    low_signal column."""
    obs = ad.read_h5ad(path, backed="r").obs
    needed = (DONOR_COL, REGION_COL, LABEL_COL, DEPTH_COL, *extra)
    missing = [c for c in needed if c not in obs.columns]
    if missing:
        raise SystemExit(f"ERROR: {path} obs lacks {missing}; present: {list(obs.columns)}")
    frame = obs[list(needed)].copy()
    for col in (DONOR_COL, REGION_COL, LABEL_COL):
        frame[col] = frame[col].astype(str)
    frame["low_signal"] = frame[LABEL_COL] == LOW_SIGNAL
    return frame


def _stats(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    grouped = frame.groupby(keys, observed=True)
    typed = frame[~frame["low_signal"]].groupby(keys, observed=True)
    table = pd.DataFrame({
        "n_cells": grouped.size(),
        "n_low_signal": grouped["low_signal"].sum(),
        "median_total_counts": grouped[DEPTH_COL].median(),
        "median_total_counts_typed": typed[DEPTH_COL].median(),
    })
    table["frac_low_signal"] = table["n_low_signal"] / table["n_cells"]
    return table


def summarise(frame: pd.DataFrame, cohort: str) -> pd.DataFrame:
    table = _stats(frame, [DONOR_COL, REGION_COL]).reset_index()
    table.insert(0, "cohort", cohort)
    return table


def paired_view(frame_a: pd.DataFrame, frame_b: pd.DataFrame, name_a: str, name_b: str) -> pd.DataFrame:
    """One row per donor present in both: cohort A pooled over its regions, cohort B per tumour
    region. Donors missing a cohort-B region get NaN there rather than being dropped."""
    a = _stats(frame_a, [DONOR_COL])
    b = _stats(frame_b[frame_b[REGION_COL].isin(TUMOUR_REGIONS)], [DONOR_COL, REGION_COL])
    donors = sorted(set(a.index) & set(b.index.get_level_values(DONOR_COL)))
    rows = []
    for donor in donors:
        row = {DONOR_COL: donor,
               f"{name_a}_n": int(a.loc[donor, "n_cells"]),
               f"{name_a}_LS": a.loc[donor, "frac_low_signal"],
               f"{name_a}_depth": a.loc[donor, "median_total_counts"]}
        for region, tag in TUMOUR_REGIONS.items():
            key = (donor, region)
            present = key in b.index
            row[f"{name_b}_{tag}_n"] = int(b.loc[key, "n_cells"]) if present else 0
            row[f"{name_b}_{tag}_LS"] = b.loc[key, "frac_low_signal"] if present else float("nan")
            row[f"{name_b}_{tag}_depth"] = b.loc[key, "median_total_counts"] if present else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def _parse_typed(specs: list[str]) -> dict[str, Path]:
    typed = {}
    for spec in specs:
        name, sep, path = spec.partition("=")
        if not sep or not name or not path:
            raise SystemExit(f"ERROR: --typed expects COHORT=H5AD, got {spec!r}")
        if name in typed:
            raise SystemExit(f"ERROR: cohort {name!r} given twice")
        typed[name] = Path(path)
    return typed


def _print_paired(paired: pd.DataFrame, name_a: str, name_b: str) -> None:
    print(f"\nPaired donors ({len(paired)}): {name_a} (all regions) vs {name_b} tumour regions")
    with pd.option_context("display.width", 220, "display.float_format", "{:.3f}".format):
        print(paired.to_string(index=False))
    for tag in TUMOUR_REGIONS.values():
        ls_col, depth_col = f"{name_b}_{tag}_LS", f"{name_b}_{tag}_depth"
        both = paired[paired[ls_col].notna()]
        lower = int((both[f"{name_a}_LS"] < both[ls_col]).sum())
        deeper = int((both[f"{name_a}_depth"] > both[depth_col]).sum())
        print(f"{name_a} Low_signal below {name_b} {tag}: {lower} of {len(both)} donors; "
              f"{name_a} deeper than {name_b} {tag}: {deeper} of {len(both)} donors")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--typed", action="append", required=True, metavar="COHORT=H5AD",
                   help="cohort name and typed AnnData; repeat per cohort")
    p.add_argument("--pair", metavar="A:B",
                   help="pair donors of cohort A (pooled) with cohort B's tumour regions")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()

    typed = _parse_typed(args.typed)
    pair = None
    if args.pair:
        pair = tuple(args.pair.split(":", 1))
        unknown = [n for n in pair if n not in typed]
        if len(pair) != 2 or unknown:
            raise SystemExit(f"ERROR: --pair {args.pair!r} must name two --typed cohorts; "
                             f"unknown: {unknown}")

    frames = {}
    for name, path in typed.items():
        print(f"Reading obs of {name}: {path}", flush=True)
        frames[name] = read_obs(path)
        frame = frames[name]
        print(f"  {len(frame):,} cells, {frame[DONOR_COL].nunique()} donors, "
              f"regions {sorted(frame[REGION_COL].unique())}", flush=True)

    table = pd.concat([summarise(f, n) for n, f in frames.items()], ignore_index=True)
    table.to_csv(args.output, index=False)
    print(f"Wrote {args.output} ({len(table)} cohort x donor x region rows)\n")
    for (cohort, region), sub in table.groupby(["cohort", REGION_COL]):
        n, ls = sub["n_cells"].sum(), sub["n_low_signal"].sum()
        print(f"{cohort:12s} {region:26s} {ls:>10,} / {n:>10,} = {ls / n:6.1%}")

    if pair is None:
        return
    paired = paired_view(frames[pair[0]], frames[pair[1]], *pair)
    if paired.empty:
        print(f"\nNo donor is in both {pair[0]} and a {pair[1]} tumour region.")
        return
    paired_path = args.output.with_name(f"{args.output.stem}_paired.csv")
    paired.to_csv(paired_path, index=False)
    _print_paired(paired, *pair)
    print(f"\nWrote {paired_path}")


if __name__ == "__main__":
    main()
