#!/usr/bin/env python3
"""Cell type abundance histograms per donor, from celltype_by_donor_region.py's CSV.

Two figures, each a multi-page PDF plus one PNG per page:
  by_donor         one panel per donor, regions pooled
  by_donor_region  one page per donor, one panel per region

A bar is a leaf type's share of the panel's TYPED cells (Low_signal left out of the denominator,
because its share follows tissue quality and would otherwise rescale every other bar). Each
title gives the panel's Low_signal share of all its cells. By default only cells deep enough for
a reliable leaf call are counted; --all-depths counts every typed cell.

Every panel of a figure has the same bars, in hierarchy order and coloured by compartment. A
type below --min-share of typed cells in every panel is pooled into "other types".

Usage:
    python pipeline/python/plot_celltype_by_donor.py --counts celltype_by_donor_region.csv \\
        --cohort postmortem --output-dir celltype_by_donor
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch

from celltype_by_donor_region import MIN_LEAF_DEPTH
from lowsignal_by_donor_region import DONOR_COL, LABEL_COL, LOW_SIGNAL, REGION_COL

REFERENCE_DIR = Path(__file__).resolve().parents[1] / "reference"
HIERARCHY = REFERENCE_DIR / "insitutree_hierarchy_k27.json"
LABEL_COLORS = REFERENCE_DIR / "insitutree_k27_label_colors.csv"
REGION_ORDER = ["Contralateral uninvolved", "Infiltrating edge", "Tumor bulk"]
OTHER, OTHER_COLOR = "other types", "#9a9a9a"
DONORS_PER_PAGE = 5
PAGE_WIDTH_IN, PANEL_HEIGHT_IN, LABEL_MARGIN_IN, TOP_MARGIN_IN = 14.0, 2.1, 2.6, 0.7
PNG_DPI = 150
Y_HEADROOM = 1.05


def leaf_compartments(hierarchy: dict) -> dict[str, str]:
    """Leaf -> top-level compartment, in hierarchy order."""
    def leaves(node):
        if isinstance(node, dict):
            return [leaf for child in node.values() for leaf in leaves(child)]
        return node if isinstance(node, list) else [node]
    return {leaf: top for top, node in hierarchy.items() for leaf in leaves(node)
            if leaf != LOW_SIGNAL}


def panel_table(counts: pd.DataFrame, keys: list[str], count_col: str,
                leaf_order: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(share of typed cells per panel x leaf, per-panel totals). Panels with no typed cells are
    kept in the totals and dropped from the shares."""
    unknown = sorted(set(counts[LABEL_COL]) - set(leaf_order) - {LOW_SIGNAL})
    if unknown:
        raise SystemExit(f"ERROR: labels not in the hierarchy: {unknown}")
    typed = counts[counts[LABEL_COL] != LOW_SIGNAL]
    cells = typed.pivot_table(index=keys, columns=LABEL_COL, values=count_col,
                              aggfunc="sum", fill_value=0)
    cells = cells.reindex(columns=[leaf for leaf in leaf_order if leaf in cells])
    n_all = counts.groupby(keys)["n_cells"].sum()
    n_low = counts[counts[LABEL_COL] == LOW_SIGNAL].groupby(keys)["n_cells"].sum()
    totals = pd.DataFrame({"n_all": n_all, "n_shown": cells.sum(axis=1).reindex(n_all.index, fill_value=0),
                           "low_signal": n_low.reindex(n_all.index, fill_value=0) / n_all})
    shown = cells[cells.sum(axis=1) > 0]
    return shown.div(shown.sum(axis=1), axis=0), totals


def pool_rare(shares: pd.DataFrame, min_share: float) -> pd.DataFrame:
    keep = shares.columns[shares.max() >= min_share]
    pooled = shares[keep].copy()
    if len(keep) < shares.shape[1]:
        pooled[OTHER] = shares.drop(columns=keep).sum(axis=1)
    return pooled


def draw_page(panels, shares, totals, titles, compartments, colors, y_max, depth_note):
    height = len(panels) * PANEL_HEIGHT_IN + LABEL_MARGIN_IN + TOP_MARGIN_IN
    fig, axes = plt.subplots(len(panels), 1, figsize=(PAGE_WIDTH_IN, height), sharex=True,
                             sharey=True, squeeze=False)
    bar_groups = [compartments.get(leaf, OTHER) for leaf in shares.columns]
    bar_colors = [colors[group] for group in bar_groups]
    x = range(shares.shape[1])
    for ax, panel, title in zip(axes[:, 0], panels, titles):
        info = totals.loc[panel]
        if panel in shares.index:
            ax.bar(x, shares.loc[panel], color=bar_colors, width=0.8)
        else:
            ax.text(0.5, 0.5, "no typed cells", transform=ax.transAxes, ha="center")
        ax.set_title(f"{title}   n = {int(info.n_shown):,} typed cells; "
                     f"Low_signal {info.low_signal:.0%} of all cells", fontsize=10, loc="left")
        ax.set_ylim(0, y_max)
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
        ax.set_axisbelow(True)
        for i in range(1, len(bar_groups)):
            if bar_groups[i] != bar_groups[i - 1]:
                ax.axvline(i - 0.5, color="#cccccc", linewidth=0.6)
    axes[-1, 0].set_xlim(-0.6, len(shares.columns) - 0.4)
    axes[-1, 0].set_xticks(list(x), shares.columns, rotation=90, fontsize=8)
    fig.supylabel(f"share of typed cells{depth_note}", fontsize=10)
    present = list(dict.fromkeys(bar_groups))
    fig.legend(handles=[Patch(color=colors[g], label=g) for g in present], loc="upper center",
               ncol=len(present), frameon=False, fontsize=9)
    fig.tight_layout(rect=(0.01, 0, 1, 1 - 0.35 / height))
    return fig


def save_pages(pages, stem: Path) -> None:
    """pages: iterable of (name, figure); a generator keeps one figure in memory at a time."""
    with PdfPages(stem.with_suffix(".pdf")) as pdf:
        for name, fig in pages:
            pdf.savefig(fig)
            fig.savefig(stem.with_name(f"{stem.name}_{name}.png"), dpi=PNG_DPI)
            plt.close(fig)


def region_rank(region: str) -> tuple[int, str]:
    return (REGION_ORDER.index(region) if region in REGION_ORDER else len(REGION_ORDER), region)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--counts", type=Path, required=True)
    p.add_argument("--cohort", required=True, help="cohort name in the counts CSV")
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--hierarchy", type=Path, default=HIERARCHY)
    p.add_argument("--label-colors", type=Path, default=LABEL_COLORS)
    p.add_argument("--min-share", type=float, default=0.02,
                   help="pool types that never reach this share of a panel's typed cells")
    p.add_argument("--all-depths", action="store_true",
                   help=f"count typed cells below {MIN_LEAF_DEPTH} counts too")
    args = p.parse_args()

    counts = pd.read_csv(args.counts, dtype={DONOR_COL: str}, keep_default_na=False)
    counts = counts[counts["cohort"] == args.cohort]
    if counts.empty:
        raise SystemExit(f"ERROR: no rows for cohort {args.cohort!r} in {args.counts}")
    compartments = leaf_compartments(json.loads(args.hierarchy.read_text()))
    colors = pd.read_csv(args.label_colors).set_index("label")["hex_color"].to_dict()
    colors[OTHER] = OTHER_COLOR
    count_col = "n_cells" if args.all_depths else "n_cells_leaf_depth"
    depth_note = "" if args.all_depths else f" with at least {MIN_LEAF_DEPTH} counts"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    style = {"compartments": compartments, "colors": colors, "depth_note": depth_note}

    full, totals = panel_table(counts, [DONOR_COL], count_col, list(compartments))
    full.join(totals, how="outer").to_csv(args.output_dir / "by_donor_shares.csv")
    shares = pool_rare(full, args.min_share)
    donors = list(totals.index)
    y_max = shares.to_numpy().max() * Y_HEADROOM
    chunks = [donors[i:i + DONORS_PER_PAGE] for i in range(0, len(donors), DONORS_PER_PAGE)]
    save_pages(((f"p{number:02d}",
                 draw_page(chunk, shares, totals, [f"Donor {d}" for d in chunk], y_max=y_max, **style))
                for number, chunk in enumerate(chunks, start=1)),
               args.output_dir / "by_donor")

    full, totals = panel_table(counts, [DONOR_COL, REGION_COL], count_col, list(compartments))
    full.join(totals, how="outer").to_csv(args.output_dir / "by_donor_region_shares.csv")
    shares = pool_rare(full, args.min_share)

    def donor_page(donor):
        panels = sorted((k for k in totals.index if k[0] == donor), key=lambda k: region_rank(k[1]))
        rows = [k for k in panels if k in shares.index]
        y_max = shares.loc[rows].to_numpy().max() * Y_HEADROOM if rows else 1.0
        return draw_page(panels, shares, totals, [f"Donor {donor}, {region}" for _, region in panels],
                         y_max=y_max, **style)

    save_pages(((donor, donor_page(donor)) for donor in donors), args.output_dir / "by_donor_region")
    print(f"{len(donors)} donors, {len(compartments)} leaf types in the hierarchy; "
          f"wrote by_donor and by_donor_region (PDF, PNG, CSV) to {args.output_dir}")


if __name__ == "__main__":
    main()
