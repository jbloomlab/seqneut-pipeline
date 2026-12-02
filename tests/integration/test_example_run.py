"""Test a run of the example alone gives the expected answers."""

from checks import check_pools, check_single_well, check_titers


def test_titers(base_run):
    """The titers are those expected of the example."""
    check_titers(base_run, "expected_titers_for_test.csv")


def test_single_well(base_run):
    """The example's single-well analysis finds what was planted in its plates."""
    check_single_well(base_run, ["single_well_strains"])


def test_pools(base_run):
    """The example's pool analysis measures what was planted in its plate."""
    check_pools(base_run, ["pool_whole_library"])


def test_viral_libraries_validated(base_run):
    """The libraries are validated, with a summary of each written."""
    results = base_run / "results/validate_viral_library"
    assert (results / "H3N2_lib2023_Kikawa_validation.txt").is_file()
    summary = (results / "pdmH1N1_lib2023_loes_validation.txt").read_text()
    assert "110 barcodes for 36 strains" in summary
