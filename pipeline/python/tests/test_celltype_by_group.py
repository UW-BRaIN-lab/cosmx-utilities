#!/usr/bin/env python3
"""Tests for celltype_by_group.py (no S3 / network).

Plants a known structure: type X is 10% of cells in Control donors and 30% in SORL1 donors, type Y is the reverse, type Z is
flat. Pins: row percentages sum to 100, enrichment is observed/expected (a type that mirrors group size is ~1), the donor level
uses the donor as the unit (a donor with 10x the cells must not dominate), Kruskal-Wallis finds X and Y but not Z, BH q is
monotone and correct on a known vector, and the crosswalk follows cells to the other labeling.

Run:  uv run --with pandas --with numpy --with scipy python pipeline/python/tests/test_celltype_by_group.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from assertpy import assert_that

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import celltype_by_group as cg  # noqa: E402


def _table(seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for g, n_donors, px, py in (("Control", 6, .10, .30), ("AD Pure", 6, .15, .25), ("AD+LATE", 6, .20, .20),
                                ("AD+LATE SORL1", 6, .30, .10)):
        for d in range(n_donors):
            n = 3000 if d else 30000                      # the first donor of every group has 10x the cells
            z = 0.2
            probs = [px, py, z, 1 - px - py - z]
            labels = rng.choice(["X", "Y", "Z", "W"], size=n, p=probs)
            rows += [(f"{g}_{d}_{i}", f"{g}_{d}", g, lab, "coarse_" + ("A" if lab in ("X", "Y") else "B"))
                     for i, lab in enumerate(labels)]
    return pd.DataFrame(rows, columns=["cell_id", "donor", "case_group", "fine", "coarse"])


def test_bh_matches_a_hand_computed_case():
    q = cg.benjamini_hochberg(np.array([0.01, 0.04, 0.03, 0.20]))
    print(q)
    assert_that(np.allclose(q, [0.04, 0.0533333, 0.0533333, 0.20], atol=1e-6)).is_true()


def test_percentages_enrichment_and_donor_unit():
    t = _table()
    counts, pct, enr = cg.pct_and_enrichment(t, "fine", cg.GROUPS)
    assert_that(np.allclose(pct[cg.GROUPS].sum(axis=1), 100, atol=0.05)).is_true()
    # the big donor makes cell-level and donor-level answers differ: cell level is pulled to each group's first donor
    dl = cg.donor_level(t, "fine", cg.GROUPS)
    print(dl[[f"mean_pct_{g}" for g in cg.GROUPS] + ["q"]].round(3))
    assert_that(dl.loc["X", "mean_pct_Control"]).is_less_than(15)                                 # planted 10% -> 30%
    assert_that(dl.loc["X", "mean_pct_AD+LATE SORL1"]).is_greater_than(25)
    assert_that(dl.loc["Y", "mean_pct_Control"]).is_greater_than(25)                              # planted 30% -> 10%
    assert_that(dl.loc["Y", "mean_pct_AD+LATE SORL1"]).is_less_than(15)
    assert_that(dl.loc["X", "q"]).is_less_than(0.1)
    assert_that(dl.loc["Y", "q"]).is_less_than(0.1)
    assert_that(dl.loc["Z", "q"]).is_greater_than(0.1)                                            # Z is flat
    # trend across the ordered Control < AD Pure < AD+LATE axis (planted X 10->15->20%, Y 30->25->20%, Z flat)
    assert_that(dl.loc["X", "trend_rho"]).described_as(str(dl[["trend_rho", "trend_q"]])).is_greater_than(0.5)
    assert_that(dl.loc["Y", "trend_rho"]).described_as(str(dl[["trend_rho", "trend_q"]])).is_less_than(-0.5)
    assert_that(dl.loc["X", "trend_q"]).is_less_than(0.05)
    assert_that(dl.loc["Z", "trend_q"]).is_greater_than(0.1)


def test_crosswalk_follows_cells_and_reports_the_destination_result():
    t = _table()
    f_dl = cg.donor_level(t, "fine", cg.GROUPS); c_dl = cg.donor_level(t, "coarse", cg.GROUPS)
    cw = cg.crosswalk(t, "fine", "coarse", f_dl, c_dl, cg.GROUPS)
    print(cw[["cells", "top_destination", "top_destination_share", "first_q", "dest_q"]])
    assert_that(cw.loc["X", "top_destination"]).is_equal_to("coarse_A")
    assert_that(cw.loc["Z", "top_destination"]).is_equal_to("coarse_B")
    assert_that(cw.loc["X", "top_destination_share"]).is_equal_to(1.0)
    # merging X (rises with disease) with Y (falls) cancels: the coarse leaf shows no group difference
    assert_that(cw.loc["X", "first_q"]).is_less_than(0.1)
    assert_that(cw.loc["X", "dest_q"]).is_greater_than(0.1)


def test_tables_and_figure_are_written_and_readable():
    import tempfile
    t = _table(); results = {}
    for lab in ("fine", "coarse"):
        counts, pct, enr = cg.pct_and_enrichment(t, lab, cg.GROUPS)
        results[lab] = (t, counts, pct, enr, cg.donor_level(t, lab, cg.GROUPS))
    cw = cg.crosswalk(t, "fine", "coarse", results["fine"][4], results["coarse"][4], cg.GROUPS)
    with tempfile.TemporaryDirectory() as d:
        out, png = Path(d) / "tables", Path(d) / "o.png"
        out.mkdir()
        cg.write_tables(out, results, ["F", "C"], cw, ["note"])
        cg.plot_enrichment(results, ["fine", "coarse"], png, {"W"})
        files = sorted(f.name for f in out.iterdir())
        print(files)
        assert_that(files).is_equal_to(sorted([
            "README.csv", "F_pct_of_type.csv", "F_enrichment.csv", "F_donor_level.csv", "C_pct_of_type.csv",
            "C_enrichment.csv", "C_donor_level.csv", "crosswalk.csv"]))
        assert_that(pd.read_csv(out / "README.csv")["README"].tolist()).is_equal_to(["note"])
        expected = {"F_pct_of_type": results["fine"][2], "F_enrichment": results["fine"][3],
                    "F_donor_level": results["fine"][4], "C_pct_of_type": results["coarse"][2],
                    "C_enrichment": results["coarse"][3], "C_donor_level": results["coarse"][4], "crosswalk": cw}
        for name, frame in expected.items():
            back = pd.read_csv(out / f"{name}.csv", index_col=0)
            assert_that(list(back.index)).is_equal_to(list(frame.index))
            assert_that(list(back.columns)).is_equal_to(list(frame.columns))
            frame_num, back_num = frame.select_dtypes("number"), back.select_dtypes("number")
            assert_that(list(back_num.columns)).is_equal_to(list(frame_num.columns))
            assert_that(np.allclose(back_num.to_numpy(), frame_num.to_numpy(), equal_nan=True)).is_true()
            for col in frame.columns.difference(frame_num.columns):
                assert_that(back[col].tolist()).is_equal_to(frame[col].tolist())
        assert_that(png.stat().st_size).is_greater_than(5000)


def test_a_group_with_no_donors_left_is_blank_not_an_error():
    """Leaving out the slides that hold a group's donors (the September-only comparison) must not crash."""
    t = _table(); t = t[t.case_group != "AD+LATE SORL1"]
    dl = cg.donor_level(t, "fine", cg.GROUPS)
    print(dl[["mean_pct_AD+LATE SORL1", "p", "trend_rho"]])
    assert_that(dl["mean_pct_AD+LATE SORL1"].isna().all()).is_true()
    assert_that(dl.loc["X", "q"]).is_less_than(0.1)
    assert_that(dl.loc["X", "trend_rho"]).is_greater_than(0.5)       # the other three groups still compare


def test_collapse_merges_sink_leaves_and_leaves_others_alone(tmp_path=None):
    import tempfile
    mapping = Path(tempfile.mkdtemp()) / "collapse.csv"
    pd.DataFrame({"leaf": ["X", "Y"], "collapsed_label": ["XY", "XY"]}).to_csv(mapping, index=False)
    t = _table()
    out = cg.collapse_labels(t["fine"], mapping)
    print(out.value_counts())
    assert_that(set(out.unique())).is_equal_to({"XY", "Z", "W"})
    assert_that(int((out == "XY").sum())).is_equal_to(int(t["fine"].isin(["X", "Y"]).sum()))
    assert_that(cg.collapse_labels(t["fine"], None).equals(t["fine"])).is_true()


V5_REFERENCE_DIR = Path(__file__).resolve().parents[2] / "reference"
V5_RENAMED_LABEL = "Excitatory_L2_3_mixed"


def test_v5_maps_rename_excitatory_upper_at_both_levels():
    for map_name in ["sorl1_hierarchy_v5_collapse.csv", "sorl1_hierarchy_v5_parent.csv"]:
        labels = pd.Series(["Excitatory_upper", "L2/3 neuron", "Endothelial"])
        out = cg.collapse_labels(labels, V5_REFERENCE_DIR / map_name)
        print(map_name, out.tolist())
        assert_that(out[0]).is_equal_to(V5_RENAMED_LABEL)
        assert_that(out.tolist()).does_not_contain("Excitatory_upper")
    parent = cg.collapse_labels(pd.Series(["L2/3 neuron"]), V5_REFERENCE_DIR / "sorl1_hierarchy_v5_parent.csv")
    assert_that(parent.tolist()).is_equal_to([V5_RENAMED_LABEL])
    unchanged = cg.collapse_labels(pd.Series(["L2/3 neuron"]), V5_REFERENCE_DIR / "sorl1_hierarchy_v5_collapse.csv")
    assert_that(unchanged.tolist()).is_equal_to(["L2/3 neuron"])


def test_named_letters_and_unknown_groups():
    names = Path("/tmp/_names_test.csv"); pd.DataFrame({"denovo_label": ["o"], "annotation": ["o - Oligodendrocyte"]}).to_csv(names, index=False)
    t = pd.DataFrame({"x": ["o", "Endothelial"]})
    assert_that(cg.apply_names(t, "x", names).tolist()).is_equal_to(["o - Oligodendrocyte", "Endothelial"])
    assert_that(cg.apply_names(t, "x", None).tolist()).is_equal_to(["o", "Endothelial"])


@pytest.mark.parametrize("sheet_names, message", [
    (["K21"], "--sheet-name was given 1 times but --label 2 times"),                  # B's tables would be dropped
    (["K21", "K21", "K22"], "--sheet-name was given 3 times but --label 2 times"),
    (["K21", "K21"], "--sheet-name values must be unique"),                           # B's tables would overwrite A's
])
def test_main_rejects_sheet_names_that_do_not_match_the_labels(sheet_names, message, tmp_path, monkeypatch, capsys):
    """main() writes every table through zip(labels, prefixes), so a mismatched --sheet-name list must stop the run."""
    labels = tmp_path / "cell_labels.csv"
    _table().to_csv(labels, index=False)
    out = tmp_path / "out"
    argv = ["celltype_by_group.py", "--labels", str(labels), "--label", "fine", "--label", "coarse", "--out-dir", str(out)]
    for name in sheet_names:
        argv += ["--sheet-name", name]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit) as exit_info:
        cg.main()
    assert_that(exit_info.value.code).is_equal_to(2)
    assert_that(capsys.readouterr().err).contains(message)
    assert_that(out.exists()).is_false()


def test_main_writes_one_table_set_per_label_and_sheet_name(tmp_path, monkeypatch):
    labels = tmp_path / "cell_labels.csv"
    _table().to_csv(labels, index=False)
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["celltype_by_group.py", "--labels", str(labels), "--label", "fine", "--label", "coarse",
                                      "--out-dir", str(out), "--sheet-name", "F", "--sheet-name", "C"])
    cg.main()
    assert_that(sorted(f.name for f in out.iterdir())).is_equal_to(sorted([
        "README.csv", "F_pct_of_type.csv", "F_enrichment.csv", "F_donor_level.csv", "C_pct_of_type.csv",
        "C_enrichment.csv", "C_donor_level.csv", "crosswalk.csv"]))


if __name__ == "__main__":
    test_bh_matches_a_hand_computed_case()
    test_percentages_enrichment_and_donor_unit()
    test_crosswalk_follows_cells_and_reports_the_destination_result()
    test_tables_and_figure_are_written_and_readable()
    test_a_group_with_no_donors_left_is_blank_not_an_error()
    test_collapse_merges_sink_leaves_and_leaves_others_alone()
    test_v5_maps_rename_excitatory_upper_at_both_levels()
    test_named_letters_and_unknown_groups()
    print("OK")
