#!/usr/bin/env python3
"""Tests for anchor_regions.py.

The fixture is built so the naive reading is wrong, because in this cohort it would be.
Retina holds 80% of the cells, so raw percentages put almost every type's modal region there
-- including the type that is genuinely an optic-nerve population. Only the cohort-normalised
statistic recovers that, and in a region that large a type confined to the other 20% can
never have retina as its modal region by raw count either, so both failure directions are
present.

The decision this supports is whether to delete a type from the reference, so the two cases
that must not be confused are pinned by name:

    Schwann    all 60 anchors in optic nerve, incoherent -> LOCALISED BUT INCOHERENT, keep
    Junk       anchors spread exactly like the cohort, incoherent -> SCATTERING, drop

    uv run --no-project --python 3.12 --with anndata --with pandas --with scipy \
        python pipeline/python/tests/test_anchor_regions.py
"""
import importlib.util
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

_PY_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_PY_DIR))
_spec = importlib.util.spec_from_file_location("anchor_regions", _PY_DIR / "anchor_regions.py")
mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mod)

N_RETINA, N_NERVE = 800, 200          # retina is 80% of the cohort
REGIONS = ["Retina"] * N_RETINA + ["OpticNerve"] * N_NERVE
CELLS = [f"c_{i:04d}" for i in range(len(REGIONS))]


def build(tmp: Path) -> tuple[Path, Path, Path]:
    obs = pd.DataFrame({"Region": REGIONS,
                        "slide_id": ["s1"] * 500 + ["s2"] * 500}, index=CELLS)
    adata = ad.AnnData(X=np.zeros((len(CELLS), 2), dtype="float32"), obs=obs)
    h5ad = tmp / "cohort.h5ad"
    adata.write_h5ad(h5ad)

    nerve_cells = [c for c, r in zip(CELLS, REGIONS) if r == "OpticNerve"]
    retina_cells = [c for c, r in zip(CELLS, REGIONS) if r == "Retina"]
    rows = []
    # Confined to optic nerve.
    rows += [{"cell_id": c, "anchor_type": "Schwann"} for c in nerve_cells[:60]]
    # Spread exactly like the cohort: 80 retina / 20 nerve.
    rows += [{"cell_id": c, "anchor_type": "Junk"} for c in retina_cells[:80]]
    rows += [{"cell_id": c, "anchor_type": "Junk"} for c in nerve_cells[60:80]]
    # A healthy retinal type, also mostly retina but more concentrated than the cohort.
    rows += [{"cell_id": c, "anchor_type": "Rod"} for c in retina_cells[80:180]]
    anchors = tmp / "anchors.csv"
    pd.DataFrame(rows).to_csv(anchors, index=False)

    report = tmp / "report.csv"
    pd.DataFrame([{"type": "Schwann", "median_cosine": 0.14, "coherence": 0.32},
                  {"type": "Junk", "median_cosine": 0.15, "coherence": 0.30},
                  {"type": "Rod", "median_cosine": 0.31, "coherence": 0.79}]).to_csv(
        report, index=False)
    return h5ad, anchors, report


def main() -> int:
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        h5ad, anchors, report = build(tmp)
        out = tmp / "out"
        rc = mod.main(["--anchors", str(anchors), "--h5ad", str(h5ad),
                       "--anchor-report", str(report), "--output-dir", str(out)])
        assert rc == 0, f"exit {rc}"

        summary = pd.read_csv(out / "anchor_region_summary.csv").set_index("type")
        print("\n--- summary ---")
        print(summary.to_string())

        # Raw percentages would call Retina the modal region for Junk AND Rod, and would make
        # Junk look retinal. Concentration must separate them.
        assert summary.loc["Junk", "home_pct_of_type"] == 80.0, "fixture: Junk is 80% retina"
        assert abs(summary.loc["Junk", "home_concentration"]) < 1e-9, \
            "a type spread exactly like the cohort must have concentration 0"
        assert summary.loc["Rod", "home_region"] == "Retina"
        assert summary.loc["Rod", "home_concentration"] > mod.SPREAD_CONCENTRATION, \
            "a genuinely retinal type must clear the spread bar"
        print("concentration separates 'spread like the cohort' from 'enriched'")

        # The optic-nerve type: 100% of its anchors in a region holding 20% of the cohort.
        assert summary.loc["Schwann", "home_region"] == "OpticNerve"
        assert abs(summary.loc["Schwann", "home_concentration"] - 1.0) < 1e-9, \
            "a type entirely inside one region must have concentration 1"
        assert summary.loc["Schwann", "n_regions"] == 1
        print("a type confined to a small region reaches concentration 1.0")

        assert summary.loc["Schwann", "coherence"] == 0.32, "79b's columns are carried across"

        # The verdict is the whole point: both are incoherent, only one should be dropped.
        text = (out / "anchor_region_summary.csv").read_text()
        assert "Schwann" in text and "Junk" in text

    # Re-run capturing stdout, to assert the two verdicts name the right types.
    import io
    import contextlib
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        h5ad, anchors, report = build(tmp)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            mod.main(["--anchors", str(anchors), "--h5ad", str(h5ad),
                      "--anchor-report", str(report), "--output-dir", str(tmp / "o2")])
        printed = buf.getvalue()
    scattering = printed.split("SCATTERING")[1].split("LOCALISED")[0]
    localised = printed.split("LOCALISED BUT INCOHERENT")[1]
    assert "Junk" in scattering, "the spread, incoherent type is the one to drop"
    assert "Schwann" not in scattering, "an optic-nerve type must not be called a scattering"
    assert "Schwann" in localised, "the localised, incoherent type must be flagged to keep"
    assert "Rod" not in scattering and "Rod" not in localised, \
        "a coherent type belongs in neither bucket"
    print("verdicts: Junk -> SCATTERING, Schwann -> LOCALISED BUT INCOHERENT, Rod -> neither")

    print("\nall tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
