# Integration tests

These tests run the whole pipeline on the [example](../../example) with `snakemake` and compare what it gives with the answers expected of it.
They are marked `integration`, which a plain `pytest` leaves out as they take a while; run them from the root of the repository, in the `seqneut-pipeline` `conda` environment, with:

    pytest -m integration

The `-m integration` is needed even when naming a test file, as the marker is otherwise deselected.
`SEQNEUT_TEST_JOBS` sets how many jobs `snakemake` runs at once (default 2).

## Scenarios

Each scenario is run in its own copy of the example, `_example_<scenario>` at the root of the repository, so the example's tracked results are never rewritten; see [runs.py](runs.py).
A scenario that changes the configuration adds an overlay from [./overlays/](overlays) with `--configfile`.

| Test | Overlay | Checks |
|------|---------|--------|
| [test_example_run.py](test_example_run.py) | none | titers, the example's single-well and pool analyses, the viral library validations |
| [test_edge_cases.py](test_edge_cases.py) | [edge_cases.yml](overlays/edge_cases.yml) | every single-well and pool analysis, with the plates and analyses the overlay adds |
| [test_collapse.py](test_collapse.py) | [collapse_strain_barcodes.yml](overlays/collapse_strain_barcodes.yml) | titers with each strain's barcodes collapsed |
| [test_no_plates.py](test_no_plates.py) | [no_plates.yml](overlays/no_plates.yml) | a project with no `plates` builds docs of only its added HTMLs |
| [test_bad_viral_library.py](test_bad_viral_library.py) | [bad_viral_library.yml](overlays/bad_viral_library.yml) | a library failing its validation stops the run |
| [test_duplicate_config_key.py](test_duplicate_config_key.py) | none | a key in both `config.yml` and an `addtl_config_files` file is an error |

The edge-case run starts from the finished run of the example alone, so it runs only the jobs its overlay adds or changes.
Every run shares one `--conda-prefix`, `_conda_envs` at the root of the repository, so each environment is built once.

## Expected answers

The expected answers are in [./expected/](expected): the titers are kept by hand, and the single-well and pool answers are written by the generators below, so they are changed by changing a generator and rerunning it, never by editing them.
The synthetic single-well and pool plates are written by [fastqs/single_well/make_single_well_fastqs.py](fastqs/single_well/make_single_well_fastqs.py) and [fastqs/pool/make_pool_fastqs.py](fastqs/pool/make_pool_fastqs.py), each of which writes its plates and the answers expected of them from one plan, so the two cannot drift apart.
The plates the example's own analyses read are written into the example -- their samples CSVs and FASTQs, `pool_library.csv`, and `pdmH1N1_lib2023_loes_final.csv` -- and the rest here.
A rerun that changes any tracked file is a change to the synthetic data, and so to what the example shows.
Both generators are deterministic, so rerunning one regenerates its files byte for byte:

    python tests/integration/fastqs/single_well/make_single_well_fastqs.py
    python tests/integration/fastqs/pool/make_pool_fastqs.py

The pool plates plant one thing each: the whole library, saturating at its concentrated end and then responding to dilution, with every threshold at its default; a subpool measured per stock, holding a strain whose two tubes differ severalfold; and a pool that never responds to dilution, analyzed twice -- once with `linear_range_wells` naming the wells to read it from anyway, which reports a composition but no titer, and once without, which reports the error and stops.
The single-well plates hold one strain, barcode, or tube per well, each well planting one situation the analysis has to get right.
