"""Test the edge-case plates and analyses added to the example give the expected answers."""

import pandas as pd
from checks import check_pools, check_single_well
from runs import overlay

OVERLAYS = [overlay("edge_cases")]


def test_single_well(edge_cases_run):
    """Every single-well analysis finds what was planted in its plates."""
    check_single_well(
        edge_cases_run,
        ["single_well_strains", "single_well_barcodes", "single_well_stocks"],
        OVERLAYS,
    )


def test_single_well_labels(edge_cases_run):
    """The charts tell a strain's wells apart by what each was infected from."""
    results = edge_cases_run / "results/single_well_infections"
    # The wells of one strain on the plate recording stocks hold different tubes of it, so
    # they are told apart by tube, and two of them hold the same tube, so by well too.
    stocks_html = (
        results / "single_well_stocks_analyze_single_well_infections.html"
    ).read_text()
    for label in [
        "[stock 1] (single_well_plate_4:A1)",
        "[stock 1] (single_well_plate_4:B2)",
        "[stock 2]",
    ]:
        assert label in stocks_html, f"{label} is not a label of the stocks report"
    # Analyzing by barcode, a strain's wells are told apart by which of its barcodes each
    # holds, whatever tube the library puts that barcode in.
    barcodes_html = (
        results / "single_well_barcodes_analyze_single_well_infections.html"
    ).read_text()
    for label in ["[bc 1]", "[bc 2]"]:
        assert label in barcodes_html, f"{label} is not a label of the barcodes report"


def test_pools(edge_cases_run):
    """Every pool analysis with a plan measures what was planted in its plate."""
    check_pools(
        edge_cases_run,
        ["pool_whole_library", "pool_subgroup_by_stock", "pool_no_linear_range"],
        OVERLAYS,
    )


def test_pool_not_measured(edge_cases_run):
    """A pool with no dilution to read it at reports nothing rather than guessing.

    `pool_not_measured` reads the same flat plate as `pool_no_linear_range` but is not told
    which wells to read, so it is the one analysis that writes its CSVs empty rather than
    reproducing a plan.

    """
    results = edge_cases_run / "results/pool_composition"
    composition = pd.read_csv(results / "pool_not_measured_barcode_composition.csv")
    assert composition.empty, "a composition is reported although it was never read"
    assert "stock_measured_share" in composition.columns, (
        "the pool is analyzed by stock, so its empty composition must still carry the "
        "stock columns a reader of the CSV expects"
    )

    summary = pd.read_csv(results / "pool_not_measured_pool_summary.csv")
    assert len(summary) == 1, "the summary is not one row"
    summary = summary.iloc[0]
    for column in [
        "analysis_dilution",
        "analysis_wells",
        "linear_range_dilutions",
        "titer_vs_neut_standard",
        "gini_coefficient",
        "simpson_evenness",
    ]:
        assert pd.isna(
            summary[column]
        ), f"{column} is {summary[column]!r}, but no dilution was ever read"
    # the pool is still described, so the row says what was measured even though nothing was
    for column in [
        "date",
        "miscellaneous_plates",
        "neut_standard_set",
        "n_member_barcodes",
    ]:
        assert not pd.isna(
            summary[column]
        ), f"{column} is empty, but it describes the experiment rather than its result"
