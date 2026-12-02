"""Test a project with no `plates` just counts barcodes and builds docs of its own HTMLs."""

from runs import assert_succeeded, copy_example, overlay, run_snakemake


def test_docs_hold_only_added_htmls():
    """The docs hold the HTML added with `add_htmls_to_docs` and nothing about plates."""
    run_dir = copy_example("no_plates")
    assert_succeeded(run_snakemake(run_dir, "--configfile", overlay("no_plates")))
    docs = run_dir / "results/docs"
    assert (docs / "example_html.html").is_file()
    index = (docs / "index.html").read_text()
    assert "Example HTML file" in index
    for section in [
        "Titers for all sera",
        "Per-plate counts and curve fits",
        "quality control",
    ]:
        assert section not in index, f"the docs describe plates: {section!r}"
