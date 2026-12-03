"""Run the example with ``snakemake`` for the integration tests.

Each run is made in a copy of ``example`` named ``_example_<scenario>`` at the root of the
repository, which ``.gitignore`` excludes via ``_*``. A copy rather than ``example`` itself,
so that a run never rewrites the example's tracked results; at the root, so that the
example's ``seqneut-pipeline: ../`` and the overlays' ``../tests/integration/...`` paths
resolve from it as they do from ``example``.

Every run shares one ``--conda-prefix``: ``snakemake`` hashes the path of a run's directory
into the name of each environment it builds, so without it each copy would build both
environments again.

"""

import os
import pathlib
import shutil
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parents[2]
EXAMPLE = REPO / "example"
CONDA_PREFIX = REPO / "_conda_envs"

# where a run's `snakemake` output is written, in its directory
OUTPUT_FILE = "snakemake_output.txt"

# how long one run may take before it is stopped and reported, well above the longest a
# run of the example takes, so that a hung run fails on its own rather than the CI job
TIMEOUT_SECONDS = 30 * 60

# how many jobs `snakemake` runs at once, which the CI runners have the cores for
JOBS = os.environ.get("SEQNEUT_TEST_JOBS", "2")


def overlay(name):
    """The `--configfile` path of overlay `name`, relative to a run's directory."""
    return f"../tests/integration/overlays/{name}.yml"


def copy_example(scenario, source=EXAMPLE):
    """A fresh copy of `source` to run `scenario` in.

    The example is copied without its results, so that a run makes them all itself. A
    finished run is copied whole, so that a run building on it reuses what it made.

    """
    run_dir = REPO / f"_example_{scenario}"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    ignore = (
        shutil.ignore_patterns("results", ".snakemake") if source == EXAMPLE else None
    )
    shutil.copytree(source, run_dir, symlinks=True, ignore=ignore)
    return run_dir


def run_snakemake(run_dir, *args, jobs=JOBS):
    """Run `snakemake` with `args` in `run_dir`, returning the completed process.

    Its output is also written to `OUTPUT_FILE` in `run_dir`, so that it is kept with the
    run for a failure to be diagnosed from.

    """
    try:
        process = subprocess.run(
            [
                sys.executable,
                "-m",
                "snakemake",
                "--software-deployment-method",
                "conda",
                "--conda-prefix",
                str(CONDA_PREFIX),
                "-j",
                str(jobs),
                *args,
            ],
            cwd=run_dir,
            capture_output=True,
            # a failed run is returned rather than raised, as some tests expect one to fail
            check=False,
            text=True,
            timeout=TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired as timeout:
        # the output a timed-out process leaves is bytes, whatever `text` was
        output = b"".join(o for o in [timeout.stdout, timeout.stderr] if o).decode()
        (run_dir / OUTPUT_FILE).write_text(output)
        raise AssertionError(
            f"snakemake did not finish within {TIMEOUT_SECONDS} s; its output ends:\n"
            f"{output[-5000:]}"
        ) from timeout
    (run_dir / OUTPUT_FILE).write_text(process.stdout + process.stderr)
    return process


def assert_succeeded(process):
    """Fail with the end of `snakemake`'s output if it did not succeed."""
    assert process.returncode == 0, failure_message("snakemake failed", process)


def failure_message(message, process):
    """`message`, followed by the end of the output of `snakemake` `process`."""
    return f"{message}; its output ends:\n{(process.stdout + process.stderr)[-5000:]}"
