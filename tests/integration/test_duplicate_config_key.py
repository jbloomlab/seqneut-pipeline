"""Test a top-level key repeated across configuration files is an error."""

from runs import copy_example, failure_message, run_snakemake


def test_key_in_config_and_addtl_file():
    """A key in both `config.yml` and one of its `addtl_config_files` stops a dry run."""
    run_dir = copy_example("duplicate_config_key")
    with open(run_dir / "data/config/miscellaneous_plates.yml", "a") as f:
        f.write("curve_display_method: svg\n")
    process = run_snakemake(run_dir, "-n")
    assert process.returncode != 0, failure_message("the dry run succeeded", process)
    assert "key 'curve_display_method' is in both config.yml and" in (
        process.stdout + process.stderr
    ), failure_message("the dry run failed for another reason", process)
