# Example project for `seqneut-pipeline`

This subdirectory is a small project that uses `seqneut-pipeline`. It is laid out as a standard project repository would be to demonstrate how to configure the pipeline and what the pipeline produces.
The rendered docs are available at [https://jbloomlab.github.io/seqneut-pipeline](https://jbloomlab.github.io/seqneut-pipeline).

Note that this is a small example designed to run quickly, so its datasets are smaller than real ones and some QC thresholds are set more leniently than they should be for real experiments (see comments in the YAML configuration files).

Also, note that the FASTQ files are located in [./fastqs/](fastqs) so that it is self-contained; a real project would **not** track FASTQ files in its repository.

## Project layout

- [config.yml](config.yml) is the main configuration file. Plate-level configuration is located in the files under [./data/config/](data/config), referenced from the main configuration file under `addtl_config_files`.
- [Snakefile](Snakefile) includes the standard pipeline and adds one example rule showing how to add an additional project-specific analysis via `add_htmls_to_docs`.
- [./data/](data) holds the input data: the viral libraries, the neutralization standards, and the samples of each plate.
- [.gitignore](.gitignore) is the reference for which results a project tracks; copy it to be your project's `.gitignore`.
- [profiles/slurm/config.yaml](profiles/slurm/config.yaml) is a reference profile for running on a SLURM cluster. Additional profiles for other snakemake execution environments can be added here as well. 
- [./results/](results) holds the results that are tracked.

## Example data

The example data used here come from a couple of sources. The neutralization plates are subsets of a real experiments, downsampled to make running the example here quicker. The single-virus per well and library pool composition plates are synthetic and deliberately imperfect to showcase common experimental errors and warnings that the report may generate. 

## Running it

Build the `seqneut-pipeline` `conda` environment in [../environment.yml](../environment.yml), activate it, and run:

    snakemake -j <n_jobs> --software-deployment-method conda

This writes the results to [./results/](results).
Running

    ../publish_docs_gh-pages.sh

then pushes the HTML docs in `./results/docs` to a *gh-pages* branch, which GitHub Pages serves if set to serve from *gh-pages* and `/root`.

## Adapting it

In a real project, the pipeline should be included as a submodule, so `seqneut-pipeline` in [config.yml](config.yml) should be set to its directory (usually `seqneut-pipeline`) rather than `../`.

Replace the description, libraries, neutralization standards, plates, and sera with your own, and set the QC thresholds the comments fag as lenient to values suited to real experiments.
