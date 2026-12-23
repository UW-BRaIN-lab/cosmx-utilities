#!/usr/bin/env python3
"""Test for panel_separability.py.

The fixture encodes the distinction the tool exists to draw, because a cosine cannot:

  TWIN_A / TWIN_B differ in 40 genes, NONE of which the panel carries -> unresolvable, merge.
  SPLIT_A / SPLIT_B differ in 40 genes, ALL of which the panel carries -> do NOT merge on a
      correlation; the assay measured the difference.

Both pairs are built to have nearly the same whole-profile cosine, so a tool that ranked by
cosine would treat them identically and get one of them wrong. That is the point.

A third pair pins the tissue gate: PANEL_A / PANEL_B differ only in genes that are on the
panel but sit at background in our cells, which separates nothing.

    uv run --no-project --python 3.12 --with pandas --with numpy python \
        pipeline/python/tests/test_panel_separability.py
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT = Path(__file__).resolve().parent.parent / "panel_separability.py"
assert SCRIPT.exists(), f"cannot locate the script under test: {SCRIPT}"

N_SHARED = 400
ON_PANEL = [f"PANELGENE{i:03d}" for i in range(200)]
OFF_PANEL = [f"OFFPANEL{i:03d}" for i in range(200)]
SHARED = [f"SHARED{i:03d}" for i in range(N_SHARED)]
GENES = SHARED + ON_PANEL + OFF_PANEL

rng = np.random.default_rng(3)
base = pd.Series(rng.uniform(50, 150, len(GENES)), index=GENES)

prof = pd.DataFrame({name: base.copy() for name in
                     ["TWIN_A", "TWIN_B", "SPLIT_A", "SPLIT_B", "PANEL_A", "PANEL_B"]})

# TWIN pair: 40 off-panel genes separate them. The panel never sees it.
for g in OFF_PANEL[:40]:
    prof.loc[g, "TWIN_A"] = 400.0
    prof.loc[g, "TWIN_B"] = 20.0
# SPLIT pair: 40 on-panel genes separate them, same magnitude.
for g in ON_PANEL[:40]:
    prof.loc[g, "SPLIT_A"] = 400.0
    prof.loc[g, "SPLIT_B"] = 20.0
# PANEL pair: 40 on-panel genes separate them, but they are background in our tissue.
for g in ON_PANEL[100:140]:
    prof.loc[g, "PANEL_A"] = 400.0
    prof.loc[g, "PANEL_B"] = 20.0

tmp = Path(tempfile.mkdtemp(prefix="psep"))
src = tmp / "source.csv"
prof.to_csv(src)
panel_txt = tmp / "panel.txt"
panel_txt.write_text("\n".join(SHARED + ON_PANEL) + "\n")

# Tissue stats: every panel gene is above background EXCEPT the PANEL pair's separators.
background = set(ON_PANEL[100:140])
pd.DataFrame({"gene": SHARED + ON_PANEL,
              "above_bg": [g not in background for g in SHARED + ON_PANEL]}
             ).to_csv(tmp / "gene_selection.csv", index=False)


def run(*extra: str) -> tuple[str, pd.DataFrame]:
    out = tmp / ("out" + str(len(extra)))
    cmd = [sys.executable, str(SCRIPT), "--source", str(src), "--panel-genes", str(panel_txt),
           "--output-dir", str(out), "--pair", "TWIN_A", "TWIN_B",
           "--pair", "SPLIT_A", "SPLIT_B", "--pair", "PANEL_A", "PANEL_B", *extra]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr
    return res.stdout, pd.read_csv(out / "panel_separability_pairs.csv")


def row(df: pd.DataFrame, a: str) -> pd.Series:
    return df[df.type_a == a].iloc[0]


# --- 1. the two pairs are near-indistinguishable by cosine --------------------
log, df = run()
twin, split = row(df, "TWIN_A"), row(df, "SPLIT_A")
assert abs(twin.cosine_full - split.cosine_full) < 0.01, (
    f"fixture broken: the pairs must look alike by whole-profile cosine, "
    f"got {twin.cosine_full} vs {split.cosine_full}")
print(f"cosine cannot tell them apart: TWIN {twin.cosine_full}, SPLIT {split.cosine_full}")

# --- 2. gene counts DO tell them apart ----------------------------------------
assert twin.n_discriminating_full == 40, twin.n_discriminating_full
assert twin.n_on_panel == 0, f"TWIN separators must be off-panel, got {twin.n_on_panel}"
assert twin.verdict.startswith("UNRESOLVABLE"), twin.verdict
assert split.n_discriminating_full == 40, split.n_discriminating_full
assert split.n_on_panel == 40, f"SPLIT separators must be on-panel, got {split.n_on_panel}"
assert not split.verdict.startswith("UNRESOLVABLE"), split.verdict
print("gene counts separate them: TWIN 0 on panel (merge), SPLIT 40 on panel (do not merge)")

# --- 3. without tissue stats, the background pair looks resolvable ------------
assert not row(df, "PANEL_A").verdict.startswith("UNRESOLVABLE")
print("without --tissue-stats the background-only pair reads as resolvable")

# --- 4. with tissue stats it flips, and the others do not --------------------
log2, df2 = run("--tissue-stats", str(tmp / "gene_selection.csv"))
assert row(df2, "PANEL_A").verdict.startswith("UNRESOLVABLE"), (
    "genes on the panel but at background here must not count as separating")
assert row(df2, "PANEL_A").n_detected_here == 0
assert row(df2, "SPLIT_A").n_detected_here == 40, "a detectable pair must be unaffected"
assert row(df2, "TWIN_A").verdict.startswith("UNRESOLVABLE")
print("with --tissue-stats the background-only pair flips to UNRESOLVABLE")

# --- 5. the per-gene file lets the claim be checked gene by gene -------------
genes = pd.read_csv(sorted(tmp.glob("out*/panel_separability_genes.csv"))[0])
sub = genes[(genes.type_a == "SPLIT_A") & genes.on_panel]
assert len(sub) == 40 and set(sub.gene) == set(ON_PANEL[:40])
assert (sub.log2fc.abs() > 1).all()
print("per-gene output names exactly the separating genes")

# --- 6. an unknown type is refused by name -----------------------------------
bad = subprocess.run([sys.executable, str(SCRIPT), "--source", str(src),
                      "--panel-genes", str(panel_txt), "--output-dir", str(tmp / "bad"),
                      "--pair", "TWIN_A", "NOPE"], capture_output=True, text=True)
assert bad.returncode != 0 and "NOPE" in (bad.stdout + bad.stderr)
print("an unknown type name is refused")

print("all tests passed")
