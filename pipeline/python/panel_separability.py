#!/usr/bin/env python3
"""Can the 6k panel distinguish two reference types at all? Count the genes, don't score the profiles.

WHY THIS IS NOT reference_collinearity.py. That tool measures cosine between profiles on the
genes the fit sees, and a pair near 1.0 is proposed for merging. But a high cosine has two
completely different causes and the number cannot tell them apart:

  (a) the two types differ in genes the panel does not carry -- the distinction is real
      biology we cannot measure, and merging is the honest call; or
  (b) the two types differ in genes the panel DOES carry, but those genes are swamped by the
      thousands of genes the pair shares -- cosine is a whole-profile average, so a handful
      of genuinely discriminating genes barely moves it.

Merging a pair of kind (b) destroys a distinction the data could support. Midget and parasol
ganglion cells have different dendritic fields, different projections and different physiology;
"their profiles correlate at 0.996" is not evidence we cannot tell them apart, it is evidence
that most of the transcriptome is shared, which is true of any two neurons.

So this asks the question in gene space instead. For a pair of types it finds the genes that
separate them in the FULL source transcriptome, then asks how many of those survive onto the
CosMx panel, how many survive gene pruning, and -- with --tissue-stats -- how many are
actually above background in our own cells. A marker that is on the panel but sits at
background in this tissue separates nothing, so that last gate is the one that decides when
it is available.

THE ASYMMETRY THAT MAKES THIS DECISIVE -- and its limit:

  * If NO discriminating gene is on the panel, the types are unresolvable BY CONSTRUCTION.
    No fit, no anchor scheme and no amount of depth can recover a distinction the assay never
    measured. Merging is justified, and the methods sentence writes itself.

  * If discriminating genes ARE on the panel, this does NOT prove the fit can separate them.
    The genes may be too lowly expressed to clear background at CosMx depth, or too few to
    outweigh the shared signal in a likelihood. It proves only that merging cannot be
    justified on "the panel cannot see it" -- the argument has to become an empirical one
    about counts, which is a different and weaker claim.

Profiles are normalised to CPM per type before thresholding, so --min-expr and --min-log2fc
mean the same thing whatever scaling the source used.

Merged types are the UNWEIGHTED mean of their sources, matching merge_reference_types.py. That
is a choice, not a fact: a weighted mean would let an abundant subtype dominate the merged
profile. Unweighted is what the shipped panel does, so this measures the panel we have.

Writes, under --output-dir:
    panel_separability_pairs.csv    one row per evaluated pair, with the verdict
    panel_separability_genes.csv    the discriminating genes themselves, per pair, flagged
                                    on_panel / after_pruning -- so a merge argument can be
                                    checked gene by gene rather than taken on a count

Usage:
    panel_separability.py --source HRCA-Monavarfeshani-Allen-combined-profile.csv \\
        --panel-genes cosmx_6k_panel_genes.txt --merges retina_type_merges_refit.csv \\
        --output-dir panel_separability/ [--keep-genes kept_genes.txt] \\
        [--pair "Midget ganglion cell" "Parasol ganglion cell"] [--all-pairs]
"""

from __future__ import annotations

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CPM = 1e6
# A gene must be meaningfully expressed in at least one of the pair before a ratio means
# anything: a 10x difference between 0.1 and 0.01 CPM is noise in the source data.
DEFAULT_MIN_EXPR = 10.0
DEFAULT_MIN_LOG2FC = 1.0
DEFAULT_PSEUDOCOUNT = 1.0
# Below this many on-panel discriminating genes, call the pair unresolvable. Not a
# significance threshold -- a floor on "could a likelihood ever notice".
DEFAULT_MIN_GENES = 10


def to_cpm(profiles: pd.DataFrame) -> pd.DataFrame:
    totals = profiles.sum(axis=0)
    if (totals <= 0).any():
        dead = list(totals.index[totals <= 0])
        raise SystemExit(f"ERROR: these profile columns sum to zero: {dead}")
    return profiles.divide(totals, axis=1) * CPM


def collapse(profiles: pd.DataFrame, merges: pd.DataFrame | None) -> pd.DataFrame:
    """Roll source types up into the names the shipped panel uses."""
    if merges is None:
        return profiles
    mapping: dict[str, str] = {}
    for _, row in merges.iterrows():
        src = str(row["source_type"])
        if str(row.get("action", "")).strip() == "merge" and str(row.get("merged_name", "")).strip():
            mapping[src] = str(row["merged_name"]).strip()
        else:
            mapping[src] = src
    unknown = [c for c in profiles.columns if c not in mapping]
    if unknown:
        print(f"note: {len(unknown)} source types are not in the merges table and are kept "
              f"under their own names, e.g. {unknown[:3]}", file=sys.stderr)
    target = [mapping.get(c, c) for c in profiles.columns]
    # Unweighted mean over the sources of each merged name; matches merge_reference_types.py.
    # Transpose-groupby-transpose rather than groupby(axis=1), which pandas 2.x removed.
    out = profiles.T.groupby(target).mean().T
    out.columns.name = "type"
    return out


def discriminating(a: pd.Series, b: pd.Series, min_expr: float, min_log2fc: float,
                   pseudocount: float) -> pd.DataFrame:
    expressed = (a >= min_expr) | (b >= min_expr)
    log2fc = np.log2((a + pseudocount) / (b + pseudocount))
    keep = expressed & (log2fc.abs() >= min_log2fc)
    out = pd.DataFrame({"gene": a.index[keep], "cpm_a": a[keep].values,
                        "cpm_b": b[keep].values, "log2fc": log2fc[keep].values})
    return out.reindex(out.log2fc.abs().sort_values(ascending=False).index).reset_index(drop=True)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--source", required=True, help="full-transcriptome profiles, genes x types")
    p.add_argument("--panel-genes", required=True, help="one CosMx panel gene per line")
    p.add_argument("--keep-genes", help="73's pruned gene list, to add an after-pruning column")
    p.add_argument("--tissue-stats", help="73's gene_selection.csv, to add a detected-in-our-"
                                          "tissue column (needs gene and above_bg)")
    p.add_argument("--merges", help="collapse map (action, source_type, merged_name)")
    p.add_argument("--output-dir", default="panel_separability")
    p.add_argument("--pair", nargs=2, action="append", metavar=("TYPE_A", "TYPE_B"),
                   help="evaluate this pair; repeatable")
    p.add_argument("--all-pairs", action="store_true",
                   help="evaluate every pair of collapsed types (quadratic; fine at n<100)")
    p.add_argument("--min-expr", type=float, default=DEFAULT_MIN_EXPR)
    p.add_argument("--min-log2fc", type=float, default=DEFAULT_MIN_LOG2FC)
    p.add_argument("--pseudocount", type=float, default=DEFAULT_PSEUDOCOUNT)
    p.add_argument("--min-genes", type=int, default=DEFAULT_MIN_GENES)
    args = p.parse_args()

    if not args.pair and not args.all_pairs:
        p.error("give --pair at least once, or --all-pairs")

    src = pd.read_csv(args.source, index_col=0)
    src.index = src.index.astype(str)
    src = src[~src.index.duplicated(keep="first")]
    print(f"source: {src.shape[0]} genes x {src.shape[1]} types")

    merges = pd.read_csv(args.merges) if args.merges else None
    profiles = to_cpm(collapse(src, merges))
    print(f"after collapse: {profiles.shape[1]} types")

    panel = {g.strip() for g in Path(args.panel_genes).read_text().split() if g.strip()}
    print(f"panel: {len(panel)} genes; {len(panel & set(profiles.index))} of them in the source")
    detected_genes = None
    if args.tissue_stats:
        ts = pd.read_csv(args.tissue_stats)
        for col in ("gene", "above_bg"):
            if col not in ts.columns:
                raise SystemExit(f"ERROR: --tissue-stats needs a {col} column")
        flag = ts.above_bg.astype(str).str.upper().isin({"TRUE", "1"})
        detected_genes = set(ts.loc[flag, "gene"].astype(str))
        print(f"tissue stats: {len(detected_genes)} of {len(ts)} panel genes are above "
              f"background in our cells")
    pruned = None
    if args.keep_genes:
        pruned = {g.strip() for g in Path(args.keep_genes).read_text().split() if g.strip()}
        print(f"pruned set: {len(pruned)} genes")

    pairs = [tuple(x) for x in (args.pair or [])]
    if args.all_pairs:
        pairs += list(itertools.combinations(sorted(profiles.columns), 2))
    missing = {t for pr in pairs for t in pr if t not in profiles.columns}
    if missing:
        raise SystemExit(f"ERROR: not in the collapsed reference: {sorted(missing)}\n"
                         f"available: {sorted(profiles.columns)[:8]} ...")

    rows, gene_rows = [], []
    for a_name, b_name in pairs:
        a, b = profiles[a_name], profiles[b_name]
        genes = discriminating(a, b, args.min_expr, args.min_log2fc, args.pseudocount)
        genes["on_panel"] = genes.gene.isin(panel)
        genes["after_pruning"] = genes.gene.isin(pruned) if pruned else genes.on_panel
        genes["detected_here"] = (genes.gene.isin(detected_genes) if detected_genes is not None
                                  else pd.Series(True, index=genes.index))
        n_full, n_panel = len(genes), int(genes.on_panel.sum())
        n_pruned = int(genes.after_pruning.sum())
        # The gene has to clear all three gates to be usable: discriminating in the source,
        # carried by the panel, and actually seen in this tissue. A marker that is on the
        # panel but sits at background here separates nothing.
        n_detected = int((genes.on_panel & genes.detected_here).sum())
        shared = profiles.index
        cos_full = float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))
        on = shared.isin(panel)
        cos_panel = float(a[on] @ b[on] / (np.linalg.norm(a[on]) * np.linalg.norm(b[on])))
        # When tissue stats are supplied the usable count is what decides, not the panel
        # count: a distinction carried by genes none of our cells express is no distinction.
        usable = n_detected if detected_genes is not None else n_panel
        verdict = ("UNRESOLVABLE ON PANEL" if usable < args.min_genes
                   else "PANEL CARRIES DISCRIMINATING GENES")
        rows.append({"type_a": a_name, "type_b": b_name,
                     "n_discriminating_full": n_full, "n_on_panel": n_panel,
                     "n_after_pruning": n_pruned,
                     "n_detected_here": n_detected if detected_genes is not None else "",
                     "pct_retained_on_panel": round(100 * n_panel / n_full, 1) if n_full else 0.0,
                     "cosine_full": round(cos_full, 4), "cosine_panel": round(cos_panel, 4),
                     "top_on_panel": ", ".join(genes.loc[genes.on_panel, "gene"].head(8)),
                     "verdict": verdict})
        g = genes.copy(); g.insert(0, "type_b", b_name); g.insert(0, "type_a", a_name)
        gene_rows.append(g)

    out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)
    pairs_df = pd.DataFrame(rows).sort_values("n_on_panel")
    pairs_df.to_csv(out / "panel_separability_pairs.csv", index=False)
    pd.concat(gene_rows).to_csv(out / "panel_separability_genes.csv", index=False)

    print(f"\ndiscriminating = |log2FC| >= {args.min_log2fc} with >= {args.min_expr} CPM in one "
          f"of the pair\n")
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        cols = ["type_a", "type_b", "n_discriminating_full", "n_on_panel", "n_after_pruning"]
        if detected_genes is not None:
            cols.append("n_detected_here")
        print(pairs_df[cols + ["cosine_panel", "verdict"]].to_string(index=False))

    unres = pairs_df[pairs_df.verdict.str.startswith("UNRESOLVABLE")]
    print(f"\n{'=' * 78}")
    if len(unres):
        print(f"UNRESOLVABLE ON PANEL ({len(unres)}): fewer than {args.min_genes} discriminating\n"
              "genes reached the panel. The assay never measured the difference, so no fit can\n"
              "recover it and merging is justified on construction, not on a correlation.")
        print(unres[["type_a", "type_b", "n_discriminating_full", "n_on_panel"]].to_string(index=False))
    else:
        print(f"No pair is unresolvable at --min-genes {args.min_genes}.")
    res = pairs_df[~pairs_df.verdict.str.startswith("UNRESOLVABLE")]
    if len(res):
        print(f"\nPANEL CARRIES DISCRIMINATING GENES ({len(res)}): merging these cannot be\n"
              "justified by 'the panel cannot see it'. Whether the FIT separates them is a\n"
              "different question -- the genes may be too lowly expressed at CosMx depth --\n"
              "and needs a counts argument, not this one.")
        print(res[["type_a", "type_b", "n_on_panel", "top_on_panel"]].to_string(index=False))
    print(f"\nWrote {out / 'panel_separability_pairs.csv'} and "
          f"{out / 'panel_separability_genes.csv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
