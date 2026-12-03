"""Test a viral library that fails its configured validation stops the run.

`viral_library_validations` exists to stop a run on a library that does not meet it, so
the failure is tested as well as the success. Just the one validation is requested, with
one job, so that which log the run leaves behind does not depend on the order `snakemake`
schedules jobs in. The assertion is on the log, as `snakemake` deletes a failed job's
output but keeps its log.

"""

import re

from runs import copy_example, failure_message, overlay, run_snakemake

LIBRARY = "pdmH1N1_lib2023_loes"


def test_validation_fails():
    """The validation fails on the barcodes and passes on the strains, stopping the run."""
    run_dir = copy_example("bad_viral_library")
    output = f"results/validate_viral_library/{LIBRARY}_validation.txt"
    process = run_snakemake(
        run_dir, "--configfile", overlay("bad_viral_library"), "--", output, jobs=1
    )
    assert process.returncode != 0, failure_message(
        "the run succeeded on a library failing validation", process
    )
    assert not (run_dir / output).exists()
    log_path = run_dir / f"results/logs/validate_viral_library_{LIBRARY}.txt"
    assert log_path.is_file(), failure_message("the validation wrote no log", process)
    log = log_path.read_text()
    assert re.search(
        "FAIL  .barcode. matches", log
    ), f"no barcode failure in {log_path}"
    assert re.search("OK   .strain. matches", log), f"no strain success in {log_path}"
