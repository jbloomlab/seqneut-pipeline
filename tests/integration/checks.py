"""Checks of a run of the example against the answers expected of it.

Each check takes the directory a run was made in and the analyses to check, so that the
run of the example alone and the run with the edge-case overlay check the analyses each
has. The expected answers of the synthetic plates are keyed by plate, so each check reads
only the rows of the plates its analyses read, which it takes from the run's configuration.

"""

import pathlib

import numpy
import pandas as pd
import yaml

EXPECTED = pathlib.Path(__file__).parent / "expected"

# titers are fit, so they are compared within a tolerance rather than exactly
TITER_RTOL = 0.02
TITER_ATOL = 0.1

# the single-well composition columns that are counts or flags, and so must match exactly
SINGLE_WELL_EXACT_COLUMNS = [
    "n_expected_barcodes",
    "expected_reads",
    "neut_standard_reads",
    "other_library_reads",
    "unmatched_near_expected_reads",
    "unmatched_far_expected_reads",
    "discarded_reads",
    "flagged_other_library",
    "flagged_unmatched",
    "too_shallow",
    "titer_imprecise",
    "top_other_unit_origin",
    # absent from the CSV, and so null, for an analysis with no final library
    "n_expected_barcodes_final",
    "kept_in_final_library",
]

# the pool shares are written to four significant digits, so they agree to about that
SHARE_TOLERANCE = 1e-3


def plates_of(run_dir, section, analyses, overlays=()):
    """The plates read by each of `analyses` of `section` in a run's configuration."""
    config = {}
    for path in ["config.yml", *overlays]:
        with open(run_dir / path) as f:
            config.update(yaml.safe_load(f)[section] or {})
    return {analysis: config[analysis]["miscellaneous_plates"] for analysis in analyses}


def check_titers(run_dir, expected_csv):
    """The run's titers match `expected_csv`, and concentration titers mirror dilution ones."""
    columns = ["group", "serum", "virus", "log10_titer", "n_replicates", "titer_bound"]

    def tidy(df):
        return (
            df.assign(log10_titer=lambda x: numpy.log10(x["titer"]))[columns]
            .sort_values(["group", "serum", "virus"])
            .reset_index(drop=True)
        )

    expected = tidy(pd.read_csv(EXPECTED / expected_csv))
    actual = tidy(
        pd.concat(
            pd.read_csv(f)
            for f in (run_dir / "results/aggregated_titers").glob("titers_*.csv")
        )
    )
    pd.testing.assert_frame_equal(
        expected, actual, check_exact=False, atol=TITER_ATOL, rtol=TITER_RTOL
    )

    # The `abconc` group holds the same data as the `pilot` group but titrated as a
    # `concentration` of 1 / dilution_factor, so its fits are identical and each of its
    # titers (an IC50 with no reciprocal) is the reciprocal of the `pilot` one. That holds
    # exactly per replicate, not for medians, as the median of reciprocals is not the
    # reciprocal of the median.
    def per_replicate(group):
        files = list(
            (run_dir / "results/sera").glob(f"{group}_*/titers_per_replicate.csv")
        )
        assert files, f"no per-replicate titers found for group {group!r}"
        return pd.concat(map(pd.read_csv, files), ignore_index=True).assign(
            barcode=lambda x: x["replicate"].str.rsplit("-", n=1).str[-1]
        )

    pilot, abconc = per_replicate("pilot"), per_replicate("abconc")
    assert (pilot["titer_units"] == "reciprocal_dilution").all()
    assert (abconc["titer_units"] == "ug/ml").all()
    paired = pilot.merge(
        abconc,
        on=["serum", "virus", "barcode"],
        suffixes=("_pilot", "_abconc"),
        validate="one_to_one",
    )
    assert (
        len(paired) == len(pilot) == len(abconc)
    ), f"barcode mismatch: {len(pilot)=}, {len(abconc)=}, {len(paired)=}"
    numpy.testing.assert_allclose(
        paired["titer_pilot"] * paired["titer_abconc"], 1.0, rtol=TITER_RTOL
    )


def check_single_well(run_dir, analyses, overlays=()):
    """Each of the single-well `analyses` finds what was planted in its plates."""
    plates = plates_of(run_dir, "analyze_single_well_infections", analyses, overlays)
    results = run_dir / "results/single_well_infections"
    expected = pd.read_csv(EXPECTED / "expected_single_well_composition.csv")
    expected = expected[
        expected["plate"].isin({p for ps in plates.values() for p in ps})
    ]
    assert len(expected), f"nothing planted for the plates of {analyses}"
    actual = pd.concat(
        [pd.read_csv(results / f"{a}_well_composition.csv") for a in analyses],
        ignore_index=True,
    )

    merged = expected.merge(
        actual,
        on=["plate", "well"],
        how="outer",
        suffixes=("_expected", "_actual"),
        validate="one_to_one",
        indicator=True,
    )
    missing = merged[merged["_merge"] != "both"]
    assert not len(
        missing
    ), f"wells in only one of the two:\n{missing[['plate', 'well']]}"

    for column in SINGLE_WELL_EXACT_COLUMNS:
        e, a = merged[f"{column}_expected"], merged[f"{column}_actual"]
        differ = ~((e == a) | (e.isna() & a.isna()))
        assert not differ.any(), (
            f"{column} differs:\n"
            + merged.loc[
                differ, ["plate", "well", f"{column}_expected", f"{column}_actual"]
            ].to_string()
        )
    numpy.testing.assert_allclose(
        merged["titer_actual"], merged["titer_expected"], rtol=1e-3, equal_nan=True
    )

    # the expected barcodes given no reads, which the analysis must list and warn about
    barcode_reads = pd.concat(
        [pd.read_csv(results / f"{a}_expected_barcode_reads.csv") for a in analyses],
        ignore_index=True,
    )
    absent_found = set(
        map(
            tuple,
            barcode_reads.query("reads == 0")[["plate", "well", "barcode"]].values,
        )
    )
    absent_planted = {
        (row.plate, row.well, barcode)
        for row in expected.dropna(subset=["absent_barcodes"]).itertuples()
        for barcode in row.absent_barcodes.split(";")
    }
    assert absent_found == absent_planted, f"{absent_found=} but {absent_planted=}"


def check_pools(run_dir, analyses, overlays=()):
    """Each of the pool `analyses` measures the composition and range planted in its plate."""
    plates = plates_of(run_dir, "analyze_pools", analyses, overlays)
    results = run_dir / "results/pool_composition"
    expected_composition = pd.read_csv(EXPECTED / "expected_pool_composition.csv")
    expected_summary = pd.read_csv(EXPECTED / "expected_pool_summary.csv")

    for analysis, analysis_plates in plates.items():
        assert (
            len(analysis_plates) == 1
        ), f"{analysis} reads {analysis_plates}, but a pool's answers are planted per plate"
        (plate,) = analysis_plates
        actual = pd.read_csv(results / f"{analysis}_barcode_composition.csv")
        planted = expected_composition[expected_composition["pool"] == plate]
        assert len(planted), f"nothing planted for {plate}"

        # every member barcode is reported, including any that got no reads
        assert set(actual["barcode"]) == set(planted["barcode"]), (
            f"{analysis} reports barcodes "
            f"{sorted(set(actual['barcode']) ^ set(planted['barcode']))} that were not "
            "planted, or the other way round"
        )

        merged = actual.merge(planted, on="barcode", suffixes=("_found", "_planted"))
        for column in ["mean_fraction", "stock_measured_share"]:
            if f"{column}_planted" not in merged.columns:
                continue
            diff = (merged[f"{column}_found"] - merged[f"{column}_planted"]).abs()
            assert (
                diff < SHARE_TOLERANCE
            ).all(), f"{analysis} {column} differs from what was planted by up to " f"{diff.max():.3g}:\n" + merged.loc[
                diff >= SHARE_TOLERANCE,
                ["barcode", f"{column}_found", f"{column}_planted"],
            ].to_string(
                index=False
            )

        summary = pd.read_csv(results / f"{analysis}_pool_summary.csv")
        assert len(summary) == 1, f"{analysis} summary is not one row"
        summary = summary.iloc[0]
        planted_summary = expected_summary[expected_summary["pool"] == plate].iloc[0]
        for column in [
            "analysis_dilution",
            "linear_range_dilutions",
            "linear_range_strict",
            "analysis_wells_given",
            "n_strains",
        ]:
            found, want = summary[column], planted_summary[column]
            if pd.isna(want):
                assert pd.isna(
                    found
                ), f"{analysis} {column} is {found!r}, but nothing should be reported"
            else:
                assert str(found) == str(
                    want
                ), f"{analysis} {column} is {found!r} but {want!r} was planted"
        n_units = summary[f"n_{summary['analyze_by']}s"]
        assert 0 <= summary["gini_coefficient"] <= 1 and (
            1 / n_units <= summary["simpson_evenness"] <= 1
        ), (
            f"{analysis} evenness is out of range: Gini {summary['gini_coefficient']}, "
            f"Simpson evenness {summary['simpson_evenness']} of {n_units}"
        )
        # a pool with no linear range has no fit to take a titer from
        if pd.isna(planted_summary["linear_range_dilutions"]):
            assert pd.isna(summary["titer_vs_neut_standard"]), (
                f"{analysis} reports a titer of {summary['titer_vs_neut_standard']} "
                "although no run of dilutions qualified"
            )
        else:
            assert summary["titer_vs_neut_standard"] > 0, (
                f"{analysis} reports no titer although the run "
                f"{planted_summary['linear_range_dilutions']} qualified"
            )
