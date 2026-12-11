#!/usr/bin/env python3
"""Do shallow typed cells express their type's markers? Marker enrichment per cell type and
depth bin, for two typed cohorts, with Low_signal cells as the null.

Typing confidence (typing_confidence_by_depth.py) cannot show a call is right: InSituType
posteriors saturate near 1. This asks the expression directly. For each cell type T with a
reference profile, its markers M_T are the genes most specific to T in that profile. For a
group of cells, the marker fraction is the share of the group's gene counts that fall in M_T
(a pseudobulk ratio, so it does not shrink with depth), and

    enrichment = marker fraction of T-labelled cells in a depth bin
                 / marker fraction of ALL of that cohort's cells in the same bin

so 1 means "no more T-like than an average cell at this depth". The null is the same ratio
for the cohort's Low_signal cells in that bin: what T's markers look like in cells left untyped.

Reading it: within a cohort, real shallow T calls keep their enrichment from deep to shallow
bins and stay well above the Low_signal null; if weak cells were typed anyway, the shallow
enrichment sags toward the null.

Across cohorts, compare the RAW marker share (marker_frac), not the enrichment. Enrichment is
relative to each cohort's own bin, so two cohorts with different bin compositions (e.g. one
with far more Low_signal cells) get different denominators. The printed summary therefore
reports raw_ratio = marker_frac(A) / marker_frac(B) per type and bin, plus baseline_ratio (the
ratio of the two bins' all-cell marker shares) to show how far the denominators differ. A raw
ratio below 1 at every depth means A's cells only partly express the type as defined, i.e. a
reference-fit mismatch; one that sags only in shallow bins points at weak shallow calls.

Selection bias: a cell is called T because its counts fit T's profile, so some enrichment is
built in, and more so for shallow cells, where a few counts decide. That bias is the same for
both cohorts at the same depth (same classifier, same reference), so the comparison that
carries the weight is cohort A vs cohort B within a bin, not either one alone.

Cohort A is taken whole; cohort B is restricted to its tumour regions, as in 85f/85g. X must
hold raw counts with var['probe_type'] (stage-3 AnnData); only gene probes are used, read in
row chunks so X is never loaded whole.

Writes <output> (cohort x cell type x depth bin: n_cells, marker_frac, enrichment,
low_signal_null) and <output stem>_markers.csv (the markers used per type).

Usage:
    python pipeline/python/marker_enrichment_by_depth.py \\
        --typed surgical=surgical_typed.h5ad --typed postmortem=postmortem_typed.h5ad \\
        --pair surgical:postmortem --profiles pipeline/reference/insitutree_profiles_k27.csv \\
        --output marker_enrichment_by_depth.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from lowsignal_by_donor_region import DEPTH_COL, LABEL_COL, LOW_SIGNAL, REGION_COL, TUMOUR_REGIONS
from typing_confidence_by_depth import DEPTH_BIN_COL, add_depth_bin, parse_named

N_MARKERS = 20
# Profile values are mean counts per cell; a marker must be expressed at least this much in
# its own type, and the ratio to the other types is taken with this pseudocount.
MIN_MARKER_EXPR = 0.05
PSEUDOCOUNT = 0.01
MIN_GROUP_CELLS = 200
CHUNK_CELLS = 200_000
GENE_PROBE = "gene"
N_TYPES_PRINTED = 12
PRINTED_BINS = ("0-100", "100-200", "200-300", "300-500", "800-1300", "2000+")


def select_markers(profiles: pd.DataFrame, genes: pd.Index) -> dict[str, list[str]]:
    """Top N_MARKERS genes per type by log2 ratio of its profile to the mean of all others,
    among genes on the panel and expressed >= MIN_MARKER_EXPR in that type."""
    profiles = profiles.loc[profiles.index.intersection(genes)]
    total = profiles.sum(axis=1)
    n_types = profiles.shape[1]
    markers = {}
    for cell_type in profiles.columns:
        own = profiles[cell_type]
        others = (total - own) / (n_types - 1)
        score = np.log2((own + PSEUDOCOUNT) / (others + PSEUDOCOUNT))
        score = score[own >= MIN_MARKER_EXPR].sort_values(ascending=False)
        markers[cell_type] = list(score.index[:N_MARKERS])
    return markers


def membership(markers: dict[str, list[str]], gene_index: pd.Index) -> sp.csr_matrix:
    """Genes x types 0/1 matrix: gene g is a marker of type t."""
    rows, cols = [], []
    for j, cell_type in enumerate(markers):
        idx = gene_index.get_indexer(markers[cell_type])
        rows.extend(idx[idx >= 0])
        cols.extend([j] * int((idx >= 0).sum()))
    return sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(gene_index), len(markers)))


def accumulate(path: Path, keep: np.ndarray, group_codes: np.ndarray, n_groups: int,
               member: sp.csr_matrix, gene_mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per group: total gene counts, and counts in each type's markers (groups x types)."""
    adata = ad.read_h5ad(path, backed="r")
    totals = np.zeros(n_groups)
    marker_counts = np.zeros((n_groups, member.shape[1]))
    for start in range(0, adata.n_obs, CHUNK_CELLS):
        stop = min(start + CHUNK_CELLS, adata.n_obs)
        rows = keep[start:stop]
        if not rows.any():
            continue
        chunk = adata.X[start:stop]
        chunk = sp.csr_matrix(chunk)[rows][:, gene_mask]
        oh = sp.csr_matrix((np.ones(rows.sum()), (np.arange(rows.sum()), group_codes[start:stop][rows])),
                           shape=(int(rows.sum()), n_groups))
        totals += np.asarray(oh.T @ chunk.sum(axis=1)).ravel()
        marker_counts += (oh.T @ (chunk @ member)).toarray()
        print(f"    cells {start:,}-{stop:,}", flush=True)
    adata.file.close()
    return totals, marker_counts


def gene_probes(path: Path) -> pd.Index:
    adata = ad.read_h5ad(path, backed="r")
    if "probe_type" not in adata.var:
        raise SystemExit(f"ERROR: {path} var lacks 'probe_type'; need the stage-3 AnnData")
    genes = adata.var_names[(adata.var["probe_type"] == GENE_PROBE).to_numpy()]
    adata.file.close()
    return genes


def cohort_table(path: Path, cohort: str, tumour_only: bool, markers: dict[str, list[str]]
                 ) -> pd.DataFrame:
    adata = ad.read_h5ad(path, backed="r")
    obs = adata.obs[[LABEL_COL, DEPTH_COL, REGION_COL]].copy()
    gene_mask = (adata.var["probe_type"] == GENE_PROBE).to_numpy()
    genes = adata.var_names[gene_mask]
    adata.file.close()

    obs[LABEL_COL] = obs[LABEL_COL].astype(str)
    keep = obs[REGION_COL].isin(TUMOUR_REGIONS).to_numpy() if tumour_only else np.ones(len(obs), bool)
    obs = add_depth_bin(obs)
    group_labels = (obs[LABEL_COL] + "\t" + obs[DEPTH_BIN_COL].astype(str)).to_numpy()
    groups = pd.unique(group_labels[keep])
    codes = pd.Categorical(group_labels, categories=groups).codes

    member = membership(markers, genes)
    print(f"  {cohort}: {int(keep.sum()):,} cells, {len(groups)} type x depth groups, "
          f"{len(genes)} gene probes", flush=True)
    totals, marker_counts = accumulate(path, keep, codes, len(groups), member, gene_mask)

    group_frame = pd.DataFrame([g.split("\t") for g in groups], columns=[LABEL_COL, DEPTH_BIN_COL])
    group_frame["n_cells"] = np.bincount(codes[keep], minlength=len(groups))
    type_cols = list(markers)
    fractions = pd.DataFrame(marker_counts / totals[:, None], columns=type_cols)
    bin_totals = pd.Series(totals).groupby(group_frame[DEPTH_BIN_COL]).sum()
    bin_markers = pd.DataFrame(marker_counts, columns=type_cols).groupby(group_frame[DEPTH_BIN_COL]).sum()
    bin_fraction = bin_markers.div(bin_totals, axis=0)

    rows = []
    for i, group in group_frame.iterrows():
        cell_type, depth_bin = group[LABEL_COL], group[DEPTH_BIN_COL]
        if cell_type not in type_cols:
            continue
        low = group_frame[(group_frame[LABEL_COL] == LOW_SIGNAL) & (group_frame[DEPTH_BIN_COL] == depth_bin)]
        null = np.nan
        if len(low) and low["n_cells"].iloc[0] >= MIN_GROUP_CELLS:
            null = fractions.loc[low.index[0], cell_type] / bin_fraction.loc[depth_bin, cell_type]
        rows.append({"cohort": cohort, LABEL_COL: cell_type, DEPTH_BIN_COL: depth_bin,
                     "n_cells": int(group["n_cells"]),
                     "marker_frac": fractions.loc[i, cell_type],
                     "enrichment": fractions.loc[i, cell_type] / bin_fraction.loc[depth_bin, cell_type],
                     "low_signal_null": null})
    return pd.DataFrame(rows)


def _bin_floor(depth_bin: str) -> int:
    """Lower bound of a depth-bin label such as '100-200' or '2000+', for numeric ordering."""
    return int(depth_bin.split("-")[0].rstrip("+"))


def compare_cohorts(table: pd.DataFrame, name_a: str, name_b: str) -> pd.DataFrame:
    """Cell type x depth bin rows present in both cohorts with >= MIN_GROUP_CELLS cells each:
    raw marker share ratio A/B, the ratio of the two bin baselines, and both enrichments."""
    big = table[table["n_cells"] >= MIN_GROUP_CELLS].assign(
        baseline=lambda t: t["marker_frac"] / t["enrichment"])
    wide = big.pivot_table(index=[LABEL_COL, DEPTH_BIN_COL], columns="cohort",
                           values=["marker_frac", "baseline", "enrichment", "low_signal_null", "n_cells"],
                           observed=True)
    wide.columns = [f"{stat}:{cohort}" for stat, cohort in wide.columns]
    needed = [f"marker_frac:{name_a}", f"marker_frac:{name_b}"]
    if any(c not in wide for c in needed):
        return pd.DataFrame()
    wide = wide.dropna(subset=needed)
    wide["raw_ratio"] = wide[f"marker_frac:{name_a}"] / wide[f"marker_frac:{name_b}"]
    wide["baseline_ratio"] = wide[f"baseline:{name_a}"] / wide[f"baseline:{name_b}"]
    return wide


def _per_bin(wide: pd.DataFrame, weight_col: str) -> pd.DataFrame:
    rows = {}
    for depth_bin, sub in wide.groupby(level=DEPTH_BIN_COL, observed=True):
        rows[depth_bin] = {"n_types": len(sub),
                           "median_raw_ratio": sub["raw_ratio"].median(),
                           "cell_weighted_raw_ratio": np.average(sub["raw_ratio"], weights=sub[weight_col]),
                           "median_baseline_ratio": sub["baseline_ratio"].median()}
    summary = pd.DataFrame.from_dict(rows, orient="index")
    return summary.loc[sorted(summary.index, key=_bin_floor)]


def _print_summary(table: pd.DataFrame, name_a: str, name_b: str, split_suffix: str) -> None:
    wide = compare_cohorts(table, name_a, name_b)
    if wide.empty:
        print("\nToo few cells to compare the two cohorts.")
        return
    weight_col = f"n_cells:{name_a}"
    print(f"\n{name_a} / {name_b} RAW marker share of each type's own markers, per depth bin "
          f"(types with >= {MIN_GROUP_CELLS} cells in both; 1 = same marker support; cell-weighted by "
          f"{name_a} cells). baseline_ratio = ratio of the two bins' all-cell marker shares: far from 1 "
          f"means the enrichment columns are skewed by the bins' composition, so trust the raw ratio.")
    groups = {"all types": wide}
    if split_suffix:
        is_suffixed = wide.index.get_level_values(LABEL_COL).str.endswith(split_suffix)
        groups = {"all types": wide, f"*{split_suffix}": wide[is_suffixed],
                  f"not *{split_suffix}": wide[~is_suffixed]}
    for label, sub in groups.items():
        if sub.empty:
            continue
        total = np.average(sub["raw_ratio"], weights=sub[weight_col])
        print(f"\n{label}: {int(sub[weight_col].sum()):,} {name_a} cells, overall cell-weighted raw ratio "
              f"{total:.3f}")
        with pd.option_context("display.float_format", "{:.3f}".format):
            print(_per_bin(sub, weight_col).to_string())

    counts = table[table["cohort"] == name_a].groupby(LABEL_COL)["n_cells"].sum()
    top = counts.sort_values(ascending=False).index[:N_TYPES_PRINTED]
    print(f"\nPer cell type ({N_TYPES_PRINTED} largest in {name_a}): raw ratio, and each cohort's "
          f"enrichment vs its Low_signal null")
    cols = ["raw_ratio", f"enrichment:{name_a}", f"low_signal_null:{name_a}",
            f"enrichment:{name_b}", f"low_signal_null:{name_b}"]
    for cell_type in top:
        if cell_type not in wide.index.get_level_values(LABEL_COL):
            continue
        sub = wide.loc[cell_type].reindex([b for b in PRINTED_BINS if b in wide.loc[cell_type].index])
        print(f"\n{cell_type}")
        with pd.option_context("display.width", 200, "display.float_format", "{:.2f}".format):
            print(sub.reindex(columns=[c for c in cols if c in sub.columns]).to_string())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--typed", action="append", required=True, metavar="COHORT=H5AD")
    p.add_argument("--pair", required=True, metavar="A:B", help="cohort A whole vs cohort B's tumour regions")
    p.add_argument("--profiles", type=Path, required=True, help="reference profile CSV (genes x types)")
    p.add_argument("--split-suffix", default="",
                   help="also summarise types whose name ends with this suffix (e.g. _denovo) "
                        "separately from the rest")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()

    typed = parse_named(args.typed, "--typed")
    pair = tuple(args.pair.split(":", 1))
    unknown = [n for n in pair if n not in typed]
    if len(pair) != 2 or unknown:
        raise SystemExit(f"ERROR: --pair {args.pair!r} must name two --typed cohorts; missing: {unknown}")
    profiles = pd.read_csv(args.profiles, index_col=0)
    shared_genes = gene_probes(typed[pair[0]]).intersection(gene_probes(typed[pair[1]]))
    markers = select_markers(profiles, shared_genes)
    print(f"Markers: {N_MARKERS} per type for {len(markers)} types, from {len(shared_genes)} "
          f"gene probes both cohorts carry", flush=True)

    tables = []
    for name in pair:
        print(f"Reading {name}: {typed[name]}", flush=True)
        tables.append(cohort_table(typed[name], name, tumour_only=(name == pair[1]), markers=markers))
    table = pd.concat(tables, ignore_index=True)
    table.to_csv(args.output, index=False)
    marker_path = args.output.with_name(f"{args.output.stem}_markers.csv")
    pd.DataFrame([(t, g) for t, genes in markers.items() for g in genes],
                 columns=[LABEL_COL, "gene"]).to_csv(marker_path, index=False)
    _print_summary(table, *pair, args.split_suffix)
    print(f"\nWrote {args.output} and {marker_path}")


if __name__ == "__main__":
    main()
