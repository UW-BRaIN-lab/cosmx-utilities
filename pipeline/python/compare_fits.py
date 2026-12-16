#!/usr/bin/env python3
"""Compare two InSituType fits cell by cell: who took whose cells, and where are they.

Built for one question on the retina refit. Anchoring raised earned calls (unanchored 76,059,
79b 86,059, union 80,676) but Oligodendrocyte's earned calls fell from 2,130 to ~220, and
restoring its 2,000 native anchors did not bring them back. A per-type count says THAT it
lost cells; only a per-cell comparison says to WHOM, and the Region of those cells says
whether the move was right. Oligodendrocytes moving to OPC in white matter would be a
calibration error; moving to a de novo cluster in gray matter might be a correction.

Inputs are two export_fit_labels.R tables (cell_id, label, pinned_type, prob). The pinned
column matters: insitutype() overwrites the label of every anchor cell -- including the
anchors it derives itself under anchors = NULL -- so a pinned cell's label is a guarantee,
not a call. Every count here is split into PINNED and EARNED, in both fits.

De novo clusters are relabelled between runs. Letter `s` in one fit and `s` in another are
unrelated, so de novo destinations are reported per letter WITHIN a fit and in aggregate,
never matched across fits.

Writes, under --output-dir:
    fit_summary.csv       named / pinned / earned per fit
    transitions.csv       label_a x status_a x label_b x status_b, every combination with cells
    net_exchanges.csv     named type pairs, cells X->Y minus Y->X, largest first
    focus_outflow.csv     per --focus type: where its fit-A cells went in fit B
    focus_inflow.csv      per --focus type: where its fit-B cells came from in fit A
    focus_regions.csv     per --focus type (needs --h5ad): Region of each group vs the cohort

Usage:
    compare_fits.py --a unanchored.csv --label-a unanchored --b r79b.csv --label-b 79b \\
        --focus Oligodendrocyte --focus OPC --h5ad combined_qc.h5ad --output-dir fit_compare/
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_DENOVO_PATTERN = r"^[a-z]{1,3}$"
DEFAULT_TOP = 12
DENOVO = "de novo"
NAMED = "named"
PINNED = "pinned"
EARNED = "earned"


def load_labels(path: Path, denovo: re.Pattern) -> pd.DataFrame:
    df = pd.read_csv(path, dtype={"cell_id": str, "label": str, "pinned_type": str},
                     keep_default_na=False, na_values={"prob": [""]})
    for col in ("cell_id", "label", "pinned_type"):
        if col not in df.columns:
            sys.exit(f"ERROR: {path} has no {col!r} column -- is it an export_fit_labels.R table?")
    if df.cell_id.duplicated().any():
        sys.exit(f"ERROR: {path} lists {df.cell_id.duplicated().sum()} cell ids twice")
    df["status"] = np.where(df.pinned_type.str.len() > 0, PINNED, EARNED)
    df["kind"] = np.where(df.label.str.match(denovo), DENOVO, NAMED)
    bad = df[(df.status == PINNED) & (df.kind == DENOVO)]
    if len(bad):
        sys.exit(f"ERROR: {len(bad)} pinned cells in {path} carry a label the de novo pattern "
                 f"matches (e.g. {bad.label.iloc[0]!r}); adjust --denovo-pattern")
    return df.set_index("cell_id")


def summarise(df: pd.DataFrame, name: str) -> dict:
    named = df.kind == NAMED
    pinned = df.status == PINNED
    return {"fit": name, "cells": len(df), "named": int(named.sum()), "pinned": int(pinned.sum()),
            "earned": int((named & ~pinned).sum()),
            "earned_pct": round(100 * (named & ~pinned).sum() / len(df), 2)}


def describe_destination(label: str, kind: str) -> str:
    return f"{DENOVO} {label}" if kind == DENOVO else label


def flow_table(sub: pd.DataFrame, side: str, other: str, top: int) -> pd.DataFrame:
    """Counts of `sub` by the OTHER fit's label and status, with a de novo aggregate row."""
    keys = [f"label_{other}", f"status_{other}", f"kind_{other}"]
    t = sub.groupby(keys).size().rename("n").reset_index()
    t["pct"] = (100 * t.n / max(len(sub), 1)).round(1)
    t = t.sort_values("n", ascending=False)
    denovo_total = t.loc[t[f"kind_{other}"] == DENOVO, "n"].sum()
    head = t.head(top).copy()
    if denovo_total:
        agg = pd.DataFrame([{f"label_{other}": f"(all {DENOVO})", f"status_{other}": EARNED,
                             f"kind_{other}": DENOVO, "n": int(denovo_total),
                             "pct": round(100 * denovo_total / max(len(sub), 1), 1)}])
        head = pd.concat([head, agg], ignore_index=True)
    return head


def region_table(cells: pd.Index, regions: pd.Series, baseline: pd.Series) -> pd.DataFrame:
    r = regions.reindex(cells).dropna()
    share = r.value_counts(normalize=True).reindex(baseline.index, fill_value=0.0)
    n = r.value_counts().reindex(baseline.index, fill_value=0)
    # Cohort-normalised concentration, as in anchor_regions.py: 0 = spread like the cohort,
    # 1 = entirely in that region. Raw shares mislead when one region dominates the cohort.
    conc = (share - baseline) / (1 - baseline)
    df = pd.DataFrame({"n": n, "share": share.round(3), "cohort_share": baseline.round(3),
                       "concentration": conc.round(3)})
    df.index.name = "region"
    return df


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--a", type=Path, required=True, help="baseline fit, export_fit_labels.R CSV")
    p.add_argument("--b", type=Path, required=True, help="comparison fit, same format")
    p.add_argument("--label-a", default="A")
    p.add_argument("--label-b", default="B")
    p.add_argument("--focus", action="append", default=[],
                   help="named type to trace in both directions; repeatable")
    p.add_argument("--h5ad", type=Path, help="the QC'd AnnData both fits came from, for Region")
    p.add_argument("--region-col", default="Region")
    p.add_argument("--denovo-pattern", default=DEFAULT_DENOVO_PATTERN)
    p.add_argument("--top", type=int, default=DEFAULT_TOP)
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args(argv)

    denovo = re.compile(args.denovo_pattern)
    A, B = args.label_a, args.label_b
    a = load_labels(args.a, denovo)
    b = load_labels(args.b, denovo)

    shared = a.index.intersection(b.index)
    if len(shared) == 0:
        sys.exit("ERROR: the two fits share no cell ids -- they are not from the same input")
    if len(shared) < max(len(a), len(b)):
        print(f"WARNING: fits share {len(shared):,} cells; {A} has {len(a):,}, {B} has "
              f"{len(b):,}. Comparing the shared cells only -- the fits should be the same input.")
    cells = pd.DataFrame({
        "label_a": a.label.reindex(shared), "status_a": a.status.reindex(shared),
        "kind_a": a.kind.reindex(shared),
        "label_b": b.label.reindex(shared), "status_b": b.status.reindex(shared),
        "kind_b": b.kind.reindex(shared)}, index=shared)

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    # --- per-fit totals --------------------------------------------------------
    summary = pd.DataFrame([summarise(a.loc[shared], A), summarise(b.loc[shared], B)])
    summary.to_csv(out / "fit_summary.csv", index=False)
    print("earned = named and NOT pinned, in BOTH fits (the baseline pins its own anchors too)")
    print(summary.to_string(index=False))
    print(f"\nNOTE: de novo letters are relabelled between fits; `x` in {A} and `x` in {B} are "
          "unrelated. They are compared within a fit only.")

    # --- every transition --------------------------------------------------------
    trans = (cells.groupby(["label_a", "status_a", "label_b", "status_b"]).size()
             .rename("n").reset_index().sort_values("n", ascending=False))
    trans.to_csv(out / "transitions.csv", index=False)

    # --- net exchanges between named types --------------------------------------
    moved = cells[(cells.label_a != cells.label_b) & (cells.kind_a == NAMED)
                  & (cells.kind_b == NAMED)]
    pair = moved.groupby(["label_a", "label_b"]).size()
    rows = []
    for (x, y), n_xy in pair.items():
        if x < y:
            n_yx = int(pair.get((y, x), 0))
            rows.append({"type_x": x, "type_y": y, "x_to_y": int(n_xy), "y_to_x": n_yx,
                         "net_x_to_y": int(n_xy) - n_yx})
    for (y, x), n_yx in pair.items():
        if x < y and (x, y) not in pair.index:
            rows.append({"type_x": x, "type_y": y, "x_to_y": 0, "y_to_x": int(n_yx),
                         "net_x_to_y": -int(n_yx)})
    net = pd.DataFrame(rows)
    if len(net):
        net = net.reindex(net.net_x_to_y.abs().sort_values(ascending=False).index)
        net.to_csv(out / "net_exchanges.csv", index=False)
        print(f"\n================ largest NET exchanges between named types ({A} -> {B}) "
              "================")
        print(net.head(args.top).to_string(index=False))

    # --- regions ------------------------------------------------------------------
    regions = baseline = None
    if args.h5ad:
        import anndata as ad
        adata = ad.read_h5ad(args.h5ad, backed="r")
        if args.region_col not in adata.obs.columns:
            sys.exit(f"ERROR: obs has no {args.region_col!r}")
        regions = pd.Series(adata.obs[args.region_col].astype(str).to_numpy(),
                            index=adata.obs.index.astype(str))
        missing = (~cells.index.isin(regions.index)).sum()
        if missing:
            print(f"WARNING: {missing:,} compared cells are not in {args.h5ad.name}; they are "
                  "left out of the Region tables")
        baseline = regions.reindex(cells.index).dropna().value_counts(normalize=True)

    # --- focus types --------------------------------------------------------------
    outflows, inflows, region_rows = [], [], []
    for focus in args.focus:
        # A de novo letter names a cluster only within its own fit, so it is traced from fit A
        # alone: B's cluster of the same letter is unrelated and must not appear beside it.
        denovo_focus = bool(denovo.match(focus))
        if denovo_focus and focus not in set(cells.label_a):
            sys.exit(f"ERROR: --focus {focus!r} is a de novo letter not used in {A}; a letter "
                     f"is traced from fit A only")
        if focus not in set(cells.label_a) | set(cells.label_b):
            sys.exit(f"ERROR: --focus {focus!r} is not a label in either fit")
        print(f"\n{'=' * 24} {focus} {'=' * 24}")
        if denovo_focus:
            print(f"NOTE: {focus!r} is a de novo letter, traced from {A} only; {B}'s {focus!r} "
                  "is a different cluster and is not shown.")

        for status in (EARNED, PINNED):
            sub = cells[(cells.label_a == focus) & (cells.status_a == status)]
            if not len(sub):
                continue
            kept = (sub.label_b == focus).sum()
            print(f"\nOUTFLOW: {len(sub):,} cells {status.upper()} as {focus} in {A}; "
                  f"{kept:,} ({100 * kept / len(sub):.1f}%) are still {focus} in {B}. "
                  f"Their {B} labels:")
            t = flow_table(sub, "a", "b", args.top)
            print(t.to_string(index=False))
            t.insert(0, f"status_{A}", status); t.insert(0, "focus", focus)
            outflows.append(t)

        for status in (() if denovo_focus else (EARNED, PINNED)):
            sub = cells[(cells.label_b == focus) & (cells.status_b == status)]
            if not len(sub):
                continue
            print(f"\nINFLOW: {len(sub):,} cells {status.upper()} as {focus} in {B}. Their "
                  f"{A} labels:")
            t = flow_table(sub, "b", "a", args.top)
            print(t.to_string(index=False))
            t.insert(0, f"status_{B}", status); t.insert(0, "focus", focus)
            inflows.append(t)

        if regions is not None:
            groups = {
                f"earned {focus} in {A}": cells.index[(cells.label_a == focus)
                                                      & (cells.status_a == EARNED)],
            }
            if not denovo_focus:
                groups[f"earned {focus} in {B}"] = cells.index[(cells.label_b == focus)
                                                               & (cells.status_b == EARNED)]
            left = cells[(cells.label_a == focus) & (cells.status_a == EARNED)
                         & (cells.label_b != focus)]
            for dest, n in left.label_b.value_counts().head(3).items():
                kind = left.loc[left.label_b == dest, "kind_b"].iloc[0]
                groups[f"left for {describe_destination(dest, kind)} ({n:,})"] = (
                    left.index[left.label_b == dest])
            tables = {g: region_table(idx, regions, baseline) for g, idx in groups.items()}
            # One row per group, regions across: group names are long, regions are few.
            width = max(len(g) for g in list(groups) + ["cohort"]) + 2
            cols = list(baseline.index)
            print(f"\nREGIONS -- share of each group's cells, against the cohort:")
            print(f"  {'':<{width}}" + "".join(f"{c[:14]:>15}" for c in cols))
            print(f"  {'cohort':<{width}}" + "".join(f"{baseline[c]:>15.1%}" for c in cols))
            for g, tbl in tables.items():
                print(f"  {g:<{width}}" + "".join(f"{tbl.loc[c, 'share']:>15.1%}" for c in cols))
            for g, tbl in tables.items():
                tbl = tbl.reset_index()
                tbl.insert(0, "group", g); tbl.insert(0, "focus", focus)
                region_rows.append(tbl)

    if outflows:
        pd.concat(outflows, ignore_index=True).to_csv(out / "focus_outflow.csv", index=False)
    if inflows:
        pd.concat(inflows, ignore_index=True).to_csv(out / "focus_inflow.csv", index=False)
    if region_rows:
        pd.concat(region_rows, ignore_index=True).to_csv(out / "focus_regions.csv", index=False)
    print(f"\nWrote {out}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
