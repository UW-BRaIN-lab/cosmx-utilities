#!/usr/bin/env python3
"""Typing confidence at matched depth for two typed cohorts: is a lower Low_signal share real
signal, or the classifier going easier on weak cells?

A cohort can have less Low_signal because its cells carry more cell-type signal, or because
InSituTree assigns weak cells a type anyway. The two look the same in a label count. They
separate when cells are compared at the SAME depth: with real signal, cohort A's typed cells
are as confident as cohort B's in every depth bin while fewer of them are Low_signal; with a
lenient classifier, A's extra typed cells are the low-confidence ones, concentrated in the
shallow bins.

Two posteriors are read:
  level-1  probs_annotLevel_1 from each slide's InSituTree summaryAnnotation: the top-level call
           between the compartments and Low_signal, i.e. how confidently a cell was kept OUT of
           (or put IN) Low_signal.
  leaf     obs insitutype_prob: the finest-level posterior, among sibling leaves only.

Cohort A is taken whole; cohort B is restricted to its tumour regions, matching
lowsignal_by_donor_region.py's pairing. Writes <output> (cohort x depth bin) and
<output stem>_by_donor.csv (cohort x donor x depth bin, donors present in both).

Usage:
    python pipeline/python/typing_confidence_by_depth.py \\
        --typed surgical=surgical_typed.h5ad --summaries surgical=surgical_summaries/ \\
        --typed postmortem=postmortem_typed.h5ad --summaries postmortem=postmortem_summaries/ \\
        --pair surgical:postmortem --output confidence_by_depth.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from lowsignal_by_donor_region import (
    DEPTH_COL,
    DONOR_COL,
    LOW_SIGNAL,
    REGION_COL,
    TUMOUR_REGIONS,
    read_obs,
)

LEAF_PROB_COL = "insitutype_prob"
LEVEL1_LABEL_COL = "annotLevel_1"
LEVEL1_PROB_COL = "probs_annotLevel_1"
SUMMARY_ID_COL = "cell_id"
# Posterior below which a call is treated as unconfident (InSituType posteriors run
# overconfident, so 0.8 is the usual "unclassified" line).
CONFIDENT_PROB = 0.8
DEPTH_EDGES = (0, 100, 200, 300, 500, 800, 1300, 2000, np.inf)
MIN_SUMMARY_COVERAGE = 0.99
DEPTH_BIN_COL = "depth_bin"


def read_level1(summaries_dir: Path) -> pd.DataFrame:
    """Level-1 label and posterior per cell id, from every per-slide summary CSV."""
    paths = sorted(summaries_dir.glob("*.csv"))
    if not paths:
        raise SystemExit(f"ERROR: no summary CSVs in {summaries_dir}")
    cols = [SUMMARY_ID_COL, LEVEL1_LABEL_COL, LEVEL1_PROB_COL]
    parts = []
    for path in paths:
        header = pd.read_csv(path, nrows=0).columns
        missing = [c for c in cols if c not in header]
        if missing:
            raise SystemExit(f"ERROR: {path} lacks {missing}; present: {list(header)}")
        parts.append(pd.read_csv(path, usecols=cols, dtype={SUMMARY_ID_COL: str,
                                                            LEVEL1_LABEL_COL: str}))
    level1 = pd.concat(parts, ignore_index=True)
    if level1[SUMMARY_ID_COL].duplicated().any():
        raise SystemExit(f"ERROR: duplicate cell ids across the summaries in {summaries_dir}")
    return level1.set_index(SUMMARY_ID_COL)


def attach_level1(frame: pd.DataFrame, level1: pd.DataFrame, cohort: str) -> pd.DataFrame:
    """Join the level-1 posterior onto obs; fail if the summaries miss more than 1% of cells."""
    joined = frame.join(level1, how="left")
    coverage = joined[LEVEL1_PROB_COL].notna().mean()
    print(f"  {cohort}: level-1 posterior found for {coverage:.2%} of cells", flush=True)
    if coverage < MIN_SUMMARY_COVERAGE:
        raise SystemExit(f"ERROR: {cohort} summaries cover only {coverage:.2%} of cells; "
                         "they do not belong to this typed AnnData")
    resolved = joined[LEVEL1_LABEL_COL].notna()
    disagree = int(((joined[LEVEL1_LABEL_COL] == LOW_SIGNAL) != joined["low_signal"])[resolved].sum())
    print(f"  {cohort}: {disagree:,} cells where level-1 Low_signal and the final label disagree",
          flush=True)
    return joined


def add_depth_bin(frame: pd.DataFrame) -> pd.DataFrame:
    labels = [f"{int(lo)}-{int(hi)}" if np.isfinite(hi) else f"{int(lo)}+"
              for lo, hi in zip(DEPTH_EDGES[:-1], DEPTH_EDGES[1:])]
    frame = frame.copy()
    frame[DEPTH_BIN_COL] = pd.cut(frame[DEPTH_COL], bins=list(DEPTH_EDGES), right=False,
                                  labels=labels)
    return frame


def confidence_stats(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Per group: Low_signal share, and how confident the typed and the Low_signal calls are."""
    typed = frame[~frame["low_signal"]]
    low = frame[frame["low_signal"]]
    grouped = frame.groupby(keys, observed=True)
    typed_g = typed.groupby(keys, observed=True)
    table = pd.DataFrame({
        "n_cells": grouped.size(),
        "frac_low_signal": grouped["low_signal"].mean(),
        "n_typed": typed_g.size(),
        "typed_level1_median": typed_g[LEVEL1_PROB_COL].median(),
        "typed_level1_below": typed_g[LEVEL1_PROB_COL].apply(lambda p: (p < CONFIDENT_PROB).mean()),
        "typed_leaf_median": typed_g[LEAF_PROB_COL].median(),
        "typed_leaf_below": typed_g[LEAF_PROB_COL].apply(lambda p: (p < CONFIDENT_PROB).mean()),
        "low_signal_level1_median": low.groupby(keys, observed=True)[LEVEL1_PROB_COL].median(),
    })
    table["n_typed"] = table["n_typed"].fillna(0).astype(int)
    return table


def _parse_named(specs: list[str], flag: str) -> dict[str, Path]:
    named = {}
    for spec in specs:
        name, sep, path = spec.partition("=")
        if not sep or not name or not path:
            raise SystemExit(f"ERROR: {flag} expects COHORT=PATH, got {spec!r}")
        if name in named:
            raise SystemExit(f"ERROR: cohort {name!r} given twice to {flag}")
        named[name] = Path(path)
    return named


def _print_side_by_side(table: pd.DataFrame, name_a: str, name_b: str) -> None:
    cols = ["n_cells", "frac_low_signal", "typed_level1_median", "typed_level1_below",
            "typed_leaf_below"]
    wide = table[cols].unstack("cohort")
    wide = wide.reindex(columns=pd.MultiIndex.from_product([cols, [name_a, name_b]]))
    wide.columns = [f"{stat}:{cohort}" for stat, cohort in wide.columns]
    print(f"\nBy depth bin (total_counts), {name_a} vs {name_b} tumour regions. "
          f"'below' = share of typed cells with posterior < {CONFIDENT_PROB}")
    with pd.option_context("display.width", 250, "display.float_format", "{:.3f}".format):
        print(wide.to_string())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--typed", action="append", required=True, metavar="COHORT=H5AD")
    p.add_argument("--summaries", action="append", required=True, metavar="COHORT=DIR",
                   help="directory of that cohort's per-slide InSituTree summary CSVs")
    p.add_argument("--pair", required=True, metavar="A:B",
                   help="cohort A whole vs cohort B's tumour regions")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()

    typed = _parse_named(args.typed, "--typed")
    summaries = _parse_named(args.summaries, "--summaries")
    pair = tuple(args.pair.split(":", 1))
    unknown = [n for n in pair if n not in typed or n not in summaries]
    if len(pair) != 2 or unknown:
        raise SystemExit(f"ERROR: --pair {args.pair!r} must name two cohorts given to both "
                         f"--typed and --summaries; missing: {unknown}")
    name_a, name_b = pair

    frames = {}
    for name in pair:
        print(f"Reading {name}: obs of {typed[name]}, summaries in {summaries[name]}", flush=True)
        frame = read_obs(typed[name], extra=(LEAF_PROB_COL,))
        frame.index = frame.index.astype(str)
        frame = attach_level1(frame, read_level1(summaries[name]), name)
        if name == name_b:
            frame = frame[frame[REGION_COL].isin(TUMOUR_REGIONS)]
            print(f"  {name}: {len(frame):,} cells in {sorted(TUMOUR_REGIONS)}", flush=True)
        frames[name] = add_depth_bin(frame).assign(cohort=name)

    both = pd.concat(frames.values(), ignore_index=True)
    by_bin = confidence_stats(both, ["cohort", DEPTH_BIN_COL])
    by_bin.reset_index().to_csv(args.output, index=False)
    _print_side_by_side(by_bin, name_a, name_b)

    shared = sorted(set(frames[name_a][DONOR_COL]) & set(frames[name_b][DONOR_COL]))
    by_donor = confidence_stats(both[both[DONOR_COL].isin(shared)],
                                ["cohort", DONOR_COL, DEPTH_BIN_COL])
    donor_path = args.output.with_name(f"{args.output.stem}_by_donor.csv")
    by_donor.reset_index().to_csv(donor_path, index=False)
    print(f"\nWrote {args.output} and {donor_path} ({len(shared)} shared donors)")


if __name__ == "__main__":
    main()
