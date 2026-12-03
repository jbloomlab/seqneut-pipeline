"""The runs of the example that several integration tests check."""

import pathlib

import pytest
from runs import assert_succeeded, copy_example, overlay, run_snakemake

INTEGRATION_DIR = pathlib.Path(__file__).parent


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    """Mark every test here `integration`, before the marker deselects them by default."""
    for item in items:
        if INTEGRATION_DIR in item.path.parents:
            item.add_marker(pytest.mark.integration)


@pytest.fixture(scope="session")
def base_run():
    """A run of the example alone, as a project using the pipeline would run it."""
    run_dir = copy_example("base")
    assert_succeeded(run_snakemake(run_dir))
    return run_dir


@pytest.fixture(scope="session")
def edge_cases_run(base_run):
    """A run with the edge-case plates and analyses added to the example.

    It starts from the finished run of the example alone, so only the jobs the overlay adds
    or changes are run and the barcodes the two share are not counted again.

    """
    run_dir = copy_example("edge_cases", source=base_run)
    assert_succeeded(run_snakemake(run_dir, "--configfile", overlay("edge_cases")))
    return run_dir
