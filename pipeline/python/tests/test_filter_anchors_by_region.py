#!/usr/bin/env python3
"""Tests for filter_anchors_by_region.py (no S3 / network).

The fixture is the retina case in miniature. "Schwann" has pinned cells in adjacent soft
tissue, white matter and retina, and only the soft-tissue ones may stay. "Oligo" has pinned
cells in white matter, the very Region Schwann loses, and must pass through untouched: the
filter restricts the types it is given and nothing else, so a fit on its output differs from
one on its input only in those types' pinned cells.

Run:  uv run --no-project --python 3.12 --with anndata --with pandas --with pytest \\
          --with assertpy python -m pytest pipeline/python/tests/test_filter_anchors_by_region.py -v
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from assertpy import assert_that

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import filter_anchors_by_region as far  # noqa: E402

SOFT, WHITE, RETINA = "Adjacent soft tissue", "White matter", "Retina"
N_CELLS = {SOFT: 40, WHITE: 30, RETINA: 20}
SCHWANN_PINNED = {SOFT: 25, WHITE: 10, RETINA: 5}
SCHWANN, OLIGO = "Schwann", "Oligo"
SHUFFLE_SEED = 7


def _regions() -> pd.Series:
    region_list = [region for region, n in N_CELLS.items() for _ in range(n)]
    # Zero-padded ids: a filter that let them become integers would lose the leading zeros.
    cell_ids = [f"{i:04d}" for i in range(len(region_list))]
    return pd.Series(region_list, index=cell_ids, name="region")


def _anchors(regions: pd.Series) -> pd.DataFrame:
    cells_in = {region: regions.index[regions == region].tolist() for region in N_CELLS}
    rows = [{"cell_id": cell, "anchor_type": SCHWANN, "source": "fallback"}
            for region, n in SCHWANN_PINNED.items() for cell in cells_in[region][:n]]
    rows += [{"cell_id": cell, "anchor_type": OLIGO, "source": "native"}
             for cell in cells_in[WHITE][SCHWANN_PINNED[WHITE]:]]
    # Interleave the types so a filter that re-sorted rows would be caught.
    order = np.random.default_rng(SHUFFLE_SEED).permutation(len(rows))
    return pd.DataFrame(rows).iloc[order].reset_index(drop=True)


@pytest.fixture
def regions() -> pd.Series:
    return _regions()


@pytest.fixture
def anchors(regions) -> pd.DataFrame:
    return _anchors(regions)


def _run(anchors, regions, **kwargs):
    kept, report = far.filter_anchors(anchors, regions, [SCHWANN], [SOFT], **kwargs)
    print("\n--- report ---")
    print(report.to_string(index=False))
    print(f"kept {len(kept)} of {len(anchors)} rows")
    return kept, report


def test_restricted_type_keeps_only_allowed_regions(anchors, regions):
    kept, _ = _run(anchors, regions)
    schwann = kept.loc[kept["anchor_type"] == SCHWANN]
    assert_that(len(schwann)).is_equal_to(SCHWANN_PINNED[SOFT])
    assert_that(set(regions[schwann["cell_id"]])).is_equal_to({SOFT})


def test_other_types_pass_through_unchanged(anchors, regions):
    kept, _ = _run(anchors, regions)
    oligo_before = anchors.loc[anchors["anchor_type"] == OLIGO]
    oligo_after = kept.loc[kept["anchor_type"] == OLIGO]
    assert_that(len(oligo_before)).is_greater_than(0)
    assert_that(set(regions[oligo_after["cell_id"]])).is_equal_to({WHITE})
    assert_that(oligo_after.equals(oligo_before)).described_as(
        "Oligo sits in white matter, which Schwann loses, and must still be untouched").is_true()


def test_rows_columns_and_order_are_preserved(anchors, regions):
    kept, _ = _run(anchors, regions)
    expected = anchors.loc[~((anchors["anchor_type"] == SCHWANN)
                             & (anchors["cell_id"].map(regions) != SOFT))]
    assert_that(list(kept.columns)).is_equal_to(["cell_id", "anchor_type", "source"])
    assert_that(kept.equals(expected)).is_true()
    assert_that(len(anchors) - len(kept)).is_equal_to(
        SCHWANN_PINNED[WHITE] + SCHWANN_PINNED[RETINA])


def test_report_counts_every_region_of_a_restricted_type(anchors, regions):
    _, report = _run(anchors, regions)
    by_region = report.set_index("region")
    assert_that(set(report["anchor_type"])).is_equal_to({SCHWANN})
    for region, n in SCHWANN_PINNED.items():
        assert_that(int(by_region.loc[region, "n_pinned"])).is_equal_to(n)
        assert_that(bool(by_region.loc[region, "kept"])).is_equal_to(region == SOFT)


def test_misspelled_type_is_refused(anchors, regions):
    with pytest.raises(ValueError, match="no pinned cells of type"):
        far.filter_anchors(anchors, regions, ["Schwan"], [SOFT])


def test_misspelled_region_is_refused(anchors, regions):
    with pytest.raises(ValueError, match="no cell has Region"):
        far.filter_anchors(anchors, regions, [SCHWANN], ["Adjacent soft"])


def test_restricted_cell_missing_from_anndata_is_refused(anchors, regions):
    ghost = pd.DataFrame([{"cell_id": "ghost", "anchor_type": SCHWANN, "source": "fallback"}])
    with pytest.raises(ValueError, match="not in the AnnData"):
        far.filter_anchors(pd.concat([anchors, ghost], ignore_index=True), regions,
                           [SCHWANN], [SOFT])


def test_unrestricted_cell_missing_from_anndata_passes_through(anchors, regions):
    ghost = pd.DataFrame([{"cell_id": "ghost", "anchor_type": OLIGO, "source": "native"}])
    kept, _ = _run(pd.concat([anchors, ghost], ignore_index=True), regions)
    assert_that(kept["cell_id"].tolist()).contains("ghost")


def test_too_few_kept_matches_insitutype_threshold(anchors, regions):
    # InSituType drops a type with `insufficient_anchors_thresh` or fewer, so keeping exactly
    # the threshold must fail and keeping one more must pass.
    with pytest.raises(ValueError, match="keep 25 or fewer"):
        far.filter_anchors(anchors, regions, [SCHWANN], [SOFT], min_kept=SCHWANN_PINNED[SOFT])
    kept, _ = _run(anchors, regions, min_kept=SCHWANN_PINNED[SOFT] - 1)
    assert_that(len(kept)).is_greater_than(0)
    assert_that(far.INSUFFICIENT_ANCHORS_THRESH).is_equal_to(20)


def _write_inputs(tmp_path: Path) -> tuple[Path, Path, pd.DataFrame]:
    regions = _regions()
    obs = pd.DataFrame({"Region": pd.Categorical(regions.to_numpy())}, index=regions.index)
    h5ad = tmp_path / "combined_qc.h5ad"
    ad.AnnData(X=np.zeros((len(obs), 2), dtype="float32"), obs=obs).write_h5ad(h5ad)
    anchors = _anchors(regions)
    anchors_csv = tmp_path / "union_anchors.csv"
    anchors.to_csv(anchors_csv, index=False)
    return h5ad, anchors_csv, anchors


def test_cli_writes_the_filtered_list_and_report(tmp_path):
    h5ad, anchors_csv, anchors = _write_inputs(tmp_path)
    output = tmp_path / "out" / "union_anchors_by_region.csv"
    exit_code = far.main(["--anchors", str(anchors_csv), "--h5ad", str(h5ad),
                          "--type", SCHWANN, "--allowed-region", SOFT,
                          "--output", str(output)])
    assert_that(exit_code).is_equal_to(0)

    written = pd.read_csv(output, dtype={"cell_id": str})
    print(written.head().to_string(index=False))
    expected, _ = far.filter_anchors(anchors, _regions(), [SCHWANN], [SOFT])
    assert_that(written.equals(expected.reset_index(drop=True))).described_as(
        "the CSV round-trips, zero-padded cell ids included").is_true()

    report = pd.read_csv(output.with_name("union_anchors_by_region_report.csv"))
    assert_that(int(report["n_pinned"].sum())).is_equal_to(sum(SCHWANN_PINNED.values()))


def test_cli_turns_a_bad_region_into_an_error_exit(tmp_path):
    h5ad, anchors_csv, _ = _write_inputs(tmp_path)
    with pytest.raises(SystemExit, match="ERROR: no cell has Region"):
        far.main(["--anchors", str(anchors_csv), "--h5ad", str(h5ad), "--type", SCHWANN,
                  "--allowed-region", "Adjacent soft", "--output", str(tmp_path / "x.csv")])
    assert_that((tmp_path / "x.csv").exists()).is_false()


def test_cli_refuses_a_missing_region_column(tmp_path):
    h5ad, anchors_csv, _ = _write_inputs(tmp_path)
    with pytest.raises(SystemExit, match="obs has no 'Area'"):
        far.main(["--anchors", str(anchors_csv), "--h5ad", str(h5ad), "--type", SCHWANN,
                  "--allowed-region", SOFT, "--region-col", "Area",
                  "--output", str(tmp_path / "x.csv")])
