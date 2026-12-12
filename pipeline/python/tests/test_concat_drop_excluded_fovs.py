#!/usr/bin/env python3
"""The SME's per-FOV exclusions must be dropped BEFORE the QC thresholds and the PCA.

A region name cannot express these. On the retina cohort 126 of the 184 excluded FOVs are
White matter, Gray matter or Adjacent soft tissue on ONE donor, and those regions have to
stay for the other eleven -- so `--exclude-regions` is the wrong instrument and the
`Region_excluded` flag is the right one. Stage 20 read only the first until 2026-12-11,
which would have put uwa7761eyes' excluded brain into the QC, the HVGs and the PCA.

Reads the source rather than importing it: the module needs anndata, and what is under test
is which cells are dropped and in what order, not numerics.

    uv run python pipeline/python/tests/test_concat_drop_excluded_fovs.py
"""
import sys
from pathlib import Path

import pandas as pd

_PY_DIR = Path(__file__).resolve().parents[1]
SOURCE = (_PY_DIR / "concat_qc_anndata.py").read_text()
STAGE = (_PY_DIR.parent / "slurm" / "20_concat_qc.sh").read_text()


def test_the_flag_exists_is_off_by_default_and_is_wired_in():
    assert '"--drop-excluded-fovs", action="store_true"' in SOURCE, "flag missing"
    # store_true defaults to False: turning this on silently would change every other
    # study's QC thresholds and PCA without anyone asking for it.
    assert "default=True" not in SOURCE.split("--drop-excluded-fovs")[1][:200]
    assert "${DROP_EXCLUDED_FOVS:+--drop-excluded-fovs}" in STAGE, "stage 20 does not pass it"
    print("  flag defined, defaults off, passed by stage 20 from DROP_EXCLUDED_FOVS")


def test_region_names_cannot_express_the_exclusions():
    """One donor's White matter is excluded; another's must stay."""
    obs = pd.DataFrame({
        "slide_id": ["donorA"] * 4 + ["donorB"] * 4,
        "Region": ["White matter", "White matter", "Retina", "EXCLUDE_not_in_atlas",
                   "White matter", "White matter", "Retina", "Retina"],
        "Region_excluded": [1, 1, 0, 0, 0, 0, 0, 0],
    })
    dropped_by_name = obs["Region"].isin(["White matter"]).to_numpy()
    dropped_by_flag = obs["Region_excluded"].to_numpy() == 1

    collateral = int((dropped_by_name & (obs["Region_excluded"] == 0)).sum())
    assert collateral == 2, collateral
    assert int(dropped_by_flag.sum()) == 2
    assert set(obs.loc[dropped_by_flag, "slide_id"]) == {"donorA"}
    missed = int(((~dropped_by_name) & dropped_by_flag).sum())
    assert missed == 0
    print(f"  by region name: {collateral} cells wrongly lost; by flag: 0 wrong either way")


def test_it_drops_early_and_says_so_when_it_does_not():
    assert "being KEPT" in SOURCE, "no warning when excluded cells are kept"
    assert "--drop-excluded-fovs given but obs has no 'Region_excluded'" in SOURCE, \
        "asking to drop with no such column must fail, not pass silently"
    flag_at = SOURCE.index('if "Region_excluded" in adata.obs')
    region_at = SOURCE.index("Drop out-of-scope tissue FIRST")
    # Adjacency is the assertion, not "somewhere earlier": the region drop already carries
    # the comment explaining it must precede the QC thresholds, the HVGs and the PCA, so a
    # flag drop immediately above it inherits that guarantee. (Comparing against the HVG
    # call itself would be wrong -- that lives in a helper DEFINED earlier and CALLED later,
    # and source order is not execution order.)
    assert flag_at < region_at, "the flag drop must come before the region drop"
    assert region_at - flag_at < 1400, (
        f"the two drops have drifted {region_at - flag_at} chars apart; keep them together "
        "so one cannot be moved after the QC without the other")
    print("  drops immediately before the region drop; warns when it does not drop")


def test_the_two_exclusion_mechanisms_do_not_fight():
    """The per-FOV drop removes whole regions legitimately; the region guard must allow it.

    Every ciliary/cornea FOV is also exclude=1, so --drop-excluded-fovs empties the
    EXCLUDE_not_in_atlas region before --exclude-regions looks for it. Validating against
    the post-drop data made the documented configuration fail (job 44057171).
    """
    assert "regions_present = (set(adata.obs" in SOURCE, "no pre-drop snapshot"
    snapshot_at = SOURCE.index("regions_present = (set(adata.obs")
    flag_at = SOURCE.index('if "Region_excluded" in adata.obs')
    assert snapshot_at < flag_at, "the snapshot must be taken before anything is dropped"
    assert "absent = [r for r in drop_regions if r not in regions_present]" in SOURCE, \
        "the guard still validates against the post-drop regions"
    # A typo must still fail: it was never in the arriving data either.
    arriving = {"Retina", "White matter", "EXCLUDE_not_in_atlas"}
    assert [r for r in ["EXCLUDE_not_in_atlus"] if r not in arriving] == \
        ["EXCLUDE_not_in_atlus"], "typo guard broken"
    assert [r for r in ["EXCLUDE_not_in_atlas"] if r not in arriving] == [], \
        "a real region must pass the guard"
    print("  guard uses the pre-drop snapshot; typos still fail, correct config passes")


if __name__ == "__main__":
    for test in (test_the_flag_exists_is_off_by_default_and_is_wired_in,
                 test_the_two_exclusion_mechanisms_do_not_fight,
                 test_region_names_cannot_express_the_exclusions,
                 test_it_drops_early_and_says_so_when_it_does_not):
        print(test.__name__)
        test()
    print("\nall drop-excluded-fovs tests passed")
