"""Test a run collapsing the barcodes of each strain gives the expected answers."""

from checks import check_pools, check_titers
from runs import assert_succeeded, copy_example, overlay, run_snakemake


def test_titers_and_pools():
    """The titers are those expected with each strain's barcodes collapsed.

    The pool is checked too, as collapsing is meant to leave the analyses of the
    miscellaneous plates unchanged.

    """
    run_dir = copy_example("collapse_strain_barcodes")
    assert_succeeded(
        run_snakemake(run_dir, "--configfile", overlay("collapse_strain_barcodes"))
    )
    check_titers(run_dir, "expected_titers_for_test_collapse_strain_barcodes.csv")
    check_pools(run_dir, ["pool_whole_library"])
