#!/usr/bin/env python3
"""Test for compare_fits.py.

The fixture is the retina Oligodendrocyte story in miniature, with the numbers chosen so the
two ways of getting it wrong give different answers:

  * Fit A (unanchored) PINS 30 Oligodendrocyte cells and EARNS 40 more. Counting A's named
    calls without subtracting its pins -- the mistake made once on this project -- inflates A's
    earned total and makes fit B look like a loss when it is not.
  * In fit B, 25 of A's earned Oligodendrocytes go to OPC and 10 to a de novo cluster `q`;
    A's 30 pinned ones split 10 still-Oligodendrocyte (pinned in B) and 20 OPC.
  * Every Oligodendrocyte cell sits in White matter, so the Region table must show the cells
    that "left" for OPC are white-matter cells -- the signature of a calibration error.

    uv run --no-project --python 3.12 --with pandas --with numpy --with anndata --with scipy \\
        python pipeline/python/tests/test_compare_fits.py
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SCRIPT = Path(__file__).resolve().parent.parent / "compare_fits.py"
assert SCRIPT.exists(), f"cannot locate the script under test: {SCRIPT}"

rows_a, rows_b, region = [], [], {}


def add(prefix, n, a_label, a_pin, b_label, b_pin, reg):
    for i in range(n):
        cid = f"{prefix}_{i:03d}"
        rows_a.append({"cell_id": cid, "label": a_label, "pinned_type": a_label if a_pin else "",
                       "prob": 0.9})
        rows_b.append({"cell_id": cid, "label": b_label, "pinned_type": b_label if b_pin else "",
                       "prob": 0.9})
        region[cid] = reg


add("OLIG_EARN_TO_OPC", 25, "Oligodendrocyte", False, "OPC", False, "White matter")
add("OLIG_EARN_TO_Q", 10, "Oligodendrocyte", False, "q", False, "White matter")
add("OLIG_EARN_KEPT", 5, "Oligodendrocyte", False, "Oligodendrocyte", False, "White matter")
add("OLIG_PIN_KEPT", 10, "Oligodendrocyte", True, "Oligodendrocyte", True, "White matter")
add("OLIG_PIN_TO_OPC", 20, "Oligodendrocyte", True, "OPC", False, "White matter")
add("OPC_STAYS", 15, "OPC", False, "OPC", False, "Gray matter")
add("ASTRO", 60, "Astrocyte", False, "Astrocyte", False, "Gray matter")
# A de novo letter shared by name across fits but meaning nothing: must not read as "stayed".
add("DENOVO_Q", 100, "q", False, "s", False, "Gray matter")
add("RETINA", 115, "r", False, "q", False, "Retina")

tmp = Path(tempfile.mkdtemp(prefix="cmpfits"))
pd.DataFrame(rows_a).to_csv(tmp / "a.csv", index=False)
pd.DataFrame(rows_b).to_csv(tmp / "b.csv", index=False)
ids = list(region)
obs = pd.DataFrame({"Region": [region[c] for c in ids]}, index=ids)
ad.AnnData(X=sp.csr_matrix((len(ids), 2)), obs=obs).write_h5ad(tmp / "qc.h5ad")


def run(*extra, expect_ok=True):
    out = tmp / f"out{len(extra)}"
    cmd = [sys.executable, str(SCRIPT), "--a", str(tmp / "a.csv"), "--label-a", "unanchored",
           "--b", str(tmp / "b.csv"), "--label-b", "anchored", "--output-dir", str(out), *extra]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if expect_ok:
        assert res.returncode == 0, res.stdout + res.stderr
    return res, out


res, out = run("--focus", "Oligodendrocyte", "--focus", "OPC", "--h5ad", str(tmp / "qc.h5ad"))
log = res.stdout

# --- 1. earned subtracts pins in BOTH fits -----------------------------------
s = pd.read_csv(out / "fit_summary.csv").set_index("fit")
# A: named = 70 Oligo + 15 OPC + 60 Astro = 145; pinned 30 -> earned 115.
assert s.loc["unanchored", "named"] == 145, s
assert s.loc["unanchored", "pinned"] == 30, s
assert s.loc["unanchored", "earned"] == 115, "the baseline's own pins must be subtracted"
# B: named = 15 Oligo + 60 OPC + 60 Astro = 135; pinned 10 -> earned 125.
assert s.loc["anchored", "earned"] == 125, s
print("earned subtracts each fit's own pins, baseline included (115 vs 125, not 145 vs 125)")

# --- 2. outflow of A's EARNED oligodendrocytes -------------------------------
o = pd.read_csv(out / "focus_outflow.csv")
earned = o[(o.focus == "Oligodendrocyte") & (o.status_unanchored == "earned")]
by = earned.set_index("label_b").n
assert by["OPC"] == 25 and by["q"] == 10 and by["Oligodendrocyte"] == 5, by
assert by["(all de novo)"] == 10, "the de novo aggregate must be reported"
assert "40 cells EARNED as Oligodendrocyte" in log and "5 (12.5%)" in log
print("earned outflow: 25 -> OPC, 10 -> de novo q, 5 kept (12.5%)")

pinned = o[(o.focus == "Oligodendrocyte") & (o.status_unanchored == "pinned")]
pb = pinned.set_index("label_b")
assert pb.loc["OPC", "n"] == 20 and pb.loc["Oligodendrocyte", "n"] == 10
assert pb.loc["Oligodendrocyte", "status_b"] == "pinned", "kept-by-pinning must be visible"
print("pinned outflow reported separately; cells kept only by pinning are marked pinned")

# --- 3. inflow into OPC ------------------------------------------------------
i = pd.read_csv(out / "focus_inflow.csv")
opc = i[(i.focus == "OPC") & (i.status_anchored == "earned")].set_index("label_a")
assert opc.loc["Oligodendrocyte"].n.sum() == 45 and opc.loc["OPC", "n"] == 15, opc
print("OPC inflow: 45 from Oligodendrocyte, 15 already OPC")

# --- 4. net exchanges are named-to-named only --------------------------------
net = pd.read_csv(out / "net_exchanges.csv")
row = net[(net.type_x == "OPC") & (net.type_y == "Oligodendrocyte")]
if row.empty:
    row = net[(net.type_x == "Oligodendrocyte") & (net.type_y == "OPC")]
    assert row.net_x_to_y.iloc[0] == 45, row
else:
    assert row.net_x_to_y.iloc[0] == -45, row
assert not net.type_x.isin(["q", "r", "s"]).any() and not net.type_y.isin(["q", "r", "s"]).any(), (
    "de novo letters must never appear in a cross-fit exchange")
print("net exchange Oligodendrocyte -> OPC = 45; no de novo letter is matched across fits")

# --- 5. regions say the departing cells are white matter ----------------------
r = pd.read_csv(out / "focus_regions.csv")
left = r[(r.focus == "Oligodendrocyte") & r.group.str.startswith("left for OPC")]
wm = left[left.region == "White matter"].iloc[0]
assert wm.share == 1.0 and wm.concentration == 1.0, wm
gm_baseline = r[(r.region == "Gray matter")].cohort_share.iloc[0]
assert 0 < gm_baseline < 1
print("cells that left for OPC are 100% white matter, concentration 1.0")

# --- 6. a de novo letter is traced from fit A only ----------------------------
# A's `q` (100 cells) became B's `s`; B's own `q` is A's `r` (115 cells) and must not appear.
out_q = tmp / "denovo_focus"
res_q = subprocess.run([sys.executable, str(SCRIPT), "--a", str(tmp / "a.csv"), "--label-a",
                        "unanchored", "--b", str(tmp / "b.csv"), "--label-b", "anchored",
                        "--focus", "q", "--h5ad", str(tmp / "qc.h5ad"),
                        "--output-dir", str(out_q)], capture_output=True, text=True)
assert res_q.returncode == 0, res_q.stdout + res_q.stderr
oq = pd.read_csv(out_q / "focus_outflow.csv")
assert oq[oq.label_b == "s"].n.iloc[0] == 100, oq
assert not (out_q / "focus_inflow.csv").exists() or pd.read_csv(out_q / "focus_inflow.csv").empty, (
    "B's unrelated `q` must not be traced")
rq = pd.read_csv(out_q / "focus_regions.csv")
assert not rq.group.str.contains("in anchored").any(), "no B-side Region row for a letter"
assert "is a de novo letter, traced from unanchored only" in res_q.stdout
bad_q = subprocess.run([sys.executable, str(SCRIPT), "--a", str(tmp / "a.csv"),
                        "--b", str(tmp / "b.csv"), "--focus", "zz",
                        "--output-dir", str(tmp / "zz")], capture_output=True, text=True)
assert bad_q.returncode != 0 and "traced from fit A only" in bad_q.stderr + bad_q.stdout
print("a de novo letter is traced from fit A only; B's same-letter cluster never appears")

# --- 7. refusals -------------------------------------------------------------
bad, _ = run("--focus", "Microglia", expect_ok=False)
assert bad.returncode != 0 and "Microglia" in bad.stderr + bad.stdout
pd.DataFrame([{"cell_id": "X", "label": "q", "pinned_type": "q", "prob": 0.5}]).to_csv(
    tmp / "badpin.csv", index=False)
bad2 = subprocess.run([sys.executable, str(SCRIPT), "--a", str(tmp / "badpin.csv"),
                       "--b", str(tmp / "badpin.csv"), "--output-dir", str(tmp / "bp")],
                      capture_output=True, text=True)
assert bad2.returncode != 0 and "denovo-pattern" in bad2.stderr + bad2.stdout
print("unknown focus refused; a pinned de novo label refused")

print("all tests passed")
