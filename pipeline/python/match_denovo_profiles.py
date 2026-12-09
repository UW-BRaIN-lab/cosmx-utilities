#!/usr/bin/env python3
"""Match a test anchor fit's de-novo clusters to the current reference fit's, so the PI's
names carry over and only genuinely new clusters go back to the PI.

The two fits label their de-novo clusters independently (letter `a` in one run means nothing in
the other), so they are matched two independent ways:

  1. Profiles. Each run's log1p profiles are centred gene-wise on that run's own mean over all
     its types (named + de-novo), then compared by Pearson r. Centring removes the expression
     every cell type shares, which otherwise makes every pair look alike (raw cosines between
     expression profiles are high for any pair), and centring each run on itself cancels any
     overall scale difference between the two rescale fits.
  2. Shared cells. Cells drawn into both anchors are labelled by both fits; for each test
     cluster the crosstab says which reference label those same cells got. This needs no
     profile arithmetic at all, so agreement between (1) and (2) is the strong evidence.

Each test de-novo cluster is then called:
  matched      its best reference de-novo cluster (by r) picks it back, and r >= threshold
  merged       r >= threshold to a reference cluster that prefers a different test cluster
               (two test clusters share one reference program: the fits split it differently)
  new          best r < threshold: a program the current reference does not have -> PI
Reference de-novo clusters that no test cluster reaches are listed as `not_recovered`.

The PI's annotation (keep, new_name, pi_annotation) of the matched reference cluster is carried
onto each matched/merged test cluster. The threshold is a starting point: read the full matrix.

Writes <output-dir>/test_denovo_matches.csv, reference_denovo_recovery.csv,
profile_similarity.csv (test x reference de-novo r) and shared_cell_crosstab.csv, and prints the
adjusted Rand index of the two fits' labels over the shared cells.

Usage:
    python pipeline/python/match_denovo_profiles.py \\
        --reference-h5 stage4_anchor_pruned/anchor_typing.h5 \\
        --test-h5 stage4_anchor_geosketch/anchor_typing.h5 \\
        --annotations pipeline/reference/denovo_annotations/fullcohort_pruned_k27.csv \\
        --output-dir match/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from anchor_profiles import read_cell_calls, read_profiles, split_named_denovo

DEFAULT_MATCH_THRESHOLD = 0.7
MATCHED = "matched"
MERGED = "merged"
NEW = "new"
ANNOTATION_COLUMNS = ("keep", "new_name", "pi_annotation")


def centred_log_profiles(profiles: pd.DataFrame) -> pd.DataFrame:
    """log1p, then subtract each gene's mean over all of this run's types."""
    logged = np.log1p(profiles.clip(lower=0))
    return logged.sub(logged.mean(axis=1), axis=0)


def correlation_matrix(test: pd.DataFrame, reference: pd.DataFrame) -> pd.DataFrame:
    """Pearson r between every test column and every reference column (genes in rows)."""
    def standardised(frame: pd.DataFrame) -> pd.DataFrame:
        centred = frame - frame.mean(axis=0)
        return centred / np.sqrt((centred ** 2).sum(axis=0))
    return standardised(test).T @ standardised(reference)


def call_matches(similarity: pd.DataFrame, threshold: float) -> pd.DataFrame:
    """One row per test cluster: best and runner-up reference cluster, margin, and the call."""
    ranked = np.argsort(-similarity.to_numpy(), axis=1)
    reference_best_test = similarity.idxmax(axis=0)
    rows = []
    for i, test_label in enumerate(similarity.index):
        best = similarity.columns[ranked[i, 0]]
        r_best = float(similarity.iat[i, ranked[i, 0]])
        r_second = float(similarity.iat[i, ranked[i, 1]]) if similarity.shape[1] > 1 else np.nan
        if r_best < threshold:
            call = NEW
        elif reference_best_test[best] == test_label:
            call = MATCHED
        else:
            call = MERGED
        rows.append({"test_denovo": test_label, "best_reference": best, "r_best": r_best,
                     "second_reference": similarity.columns[ranked[i, 1]]
                     if similarity.shape[1] > 1 else "",
                     "r_second": r_second, "margin": r_best - r_second, "call": call})
    return pd.DataFrame(rows).set_index("test_denovo")


def adjusted_rand_index(first: pd.Series, second: pd.Series) -> float:
    """ARI of two labelings of the same cells, from their contingency table."""
    table = pd.crosstab(first, second).to_numpy().astype(np.float64)
    def pairs(counts):
        return (counts * (counts - 1) / 2).sum()
    n = table.sum()
    index = pairs(table)
    rows, cols = pairs(table.sum(axis=1)), pairs(table.sum(axis=0))
    expected = rows * cols / (n * (n - 1) / 2)
    maximum = (rows + cols) / 2
    return float((index - expected) / (maximum - expected)) if maximum != expected else 1.0


def shared_cell_agreement(test_calls: pd.DataFrame,
                          reference_calls: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, float]:
    """Crosstab (test label x reference label) over cells in both anchors, the dominant
    reference label per test label, and the ARI."""
    shared = test_calls.merge(reference_calls, on="cell_id", suffixes=("_test", "_reference"))
    if shared.empty:
        return pd.DataFrame(), pd.DataFrame(), float("nan")
    crosstab = pd.crosstab(shared["cell_type_test"], shared["cell_type_reference"])
    dominant = pd.DataFrame({
        "n_shared_cells": crosstab.sum(axis=1),
        "shared_top_reference_label": crosstab.idxmax(axis=1),
        "shared_top_fraction": crosstab.max(axis=1) / crosstab.sum(axis=1),
    })
    ari = adjusted_rand_index(shared["cell_type_test"], shared["cell_type_reference"])
    return crosstab, dominant, ari


def read_annotations(path: Path) -> pd.DataFrame:
    ann = pd.read_csv(path, dtype=str)
    if "denovo_label" not in ann.columns:
        sys.exit(f"ERROR: {path} has no 'denovo_label' column")
    ann["denovo_label"] = ann["denovo_label"].str.strip()
    present = [c for c in ANNOTATION_COLUMNS if c in ann.columns]
    return ann.set_index("denovo_label")[present]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference-h5", type=Path, required=True,
                   help="anchor_typing.h5 of the fit the current reference was built from")
    p.add_argument("--test-h5", type=Path, required=True,
                   help="anchor_typing.h5 of the fit under test")
    p.add_argument("--annotations", type=Path, default=None,
                   help="PI annotation table of the reference fit's de-novo clusters")
    p.add_argument("--match-threshold", type=float, default=DEFAULT_MATCH_THRESHOLD)
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args()

    reference_profiles = read_profiles(args.reference_h5)
    test_profiles = read_profiles(args.test_h5)
    genes = reference_profiles.index.intersection(test_profiles.index)
    print(f"genes: reference {len(reference_profiles)}, test {len(test_profiles)}, "
          f"shared {len(genes)}")
    if len(genes) < min(len(reference_profiles), len(test_profiles)):
        print("NOTE: the fits used different gene panels; comparing on the shared genes only")

    reference_centred = centred_log_profiles(reference_profiles.loc[genes])
    test_centred = centred_log_profiles(test_profiles.loc[genes])
    _, reference_denovo = split_named_denovo(list(reference_profiles.columns))
    _, test_denovo = split_named_denovo(list(test_profiles.columns))
    if not reference_denovo or not test_denovo:
        sys.exit("ERROR: a fit has no de-novo clusters to match")
    print(f"de-novo clusters: reference {len(reference_denovo)}, test {len(test_denovo)}")

    similarity = correlation_matrix(test_centred[test_denovo], reference_centred[reference_denovo])
    matches = call_matches(similarity, args.match_threshold)

    test_calls = read_cell_calls(args.test_h5)[["cell_id", "cell_type"]]
    reference_calls = read_cell_calls(args.reference_h5)[["cell_id", "cell_type"]]
    matches["n_cells_test_fit"] = test_calls["cell_type"].value_counts().reindex(matches.index).fillna(0).astype(int)
    crosstab, dominant, ari = shared_cell_agreement(test_calls, reference_calls)
    if not dominant.empty:
        matches = matches.join(dominant, how="left")
        matches["shared_cells_agree"] = matches["shared_top_reference_label"] == matches["best_reference"]
    if args.annotations:
        annotations = read_annotations(args.annotations)
        carried = annotations.reindex(matches["best_reference"]).set_axis(matches.index)
        carried.loc[matches["call"] == NEW] = np.nan
        matches = matches.join(carried)

    recovered_by = matches[matches["call"] != NEW].groupby("best_reference").groups
    recovery = pd.DataFrame({
        "recovered_by": [",".join(sorted(recovered_by.get(label, []))) for label in reference_denovo],
        "best_r_from_any_test": similarity.max(axis=0).reindex(reference_denovo).to_numpy(),
    }, index=pd.Index(reference_denovo, name="reference_denovo"))
    recovery["not_recovered"] = recovery["recovered_by"] == ""

    args.output_dir.mkdir(parents=True, exist_ok=True)
    matches.sort_values(["call", "r_best"], ascending=[True, False]).to_csv(
        args.output_dir / "test_denovo_matches.csv")
    recovery.to_csv(args.output_dir / "reference_denovo_recovery.csv")
    similarity.rename_axis("test_denovo").to_csv(args.output_dir / "profile_similarity.csv")
    if not crosstab.empty:
        crosstab.to_csv(args.output_dir / "shared_cell_crosstab.csv")

    counts = matches["call"].value_counts()
    print(f"\ntest de-novo clusters: {counts.get(MATCHED, 0)} matched, "
          f"{counts.get(MERGED, 0)} merged, {counts.get(NEW, 0)} new "
          f"(threshold r >= {args.match_threshold})")
    print(f"reference de-novo not recovered: "
          f"{', '.join(recovery.index[recovery['not_recovered']]) or 'none'}")
    if not dominant.empty:
        print(f"shared cells: {int(crosstab.to_numpy().sum()):,}; ARI of the two fits' labels "
              f"over them {ari:.3f}; profile match and shared-cell majority agree for "
              f"{int(matches['shared_cells_agree'].sum())} of {len(matches)} test clusters")
    else:
        print("shared cells: none (the anchors do not overlap); profile matching only")
    shown = [c for c in ("call", "best_reference", "r_best", "margin", "shared_top_reference_label",
                         "shared_top_fraction", "new_name") if c in matches.columns]
    print(matches[shown].sort_values("r_best", ascending=False).to_string(
        float_format=lambda v: f"{v:.3f}"))
    print(f"\nWrote match tables to {args.output_dir}")


if __name__ == "__main__":
    main()
