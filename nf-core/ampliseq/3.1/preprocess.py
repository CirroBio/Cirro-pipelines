#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

# Form options only, which nf-core/ampliseq does not declare
HELPER_PARAMS = ["use_custom_taxonomy"]


def read_samplesheet(path) -> pd.DataFrame:
    """Read the tab-separated samplesheet filled out in the form, keeping every value as text."""

    # The form field is marked required, but an empty table can still be submitted,
    # in which case Cirro either omits the param or writes an empty file
    if not path:
        raise ValueError("No samplesheet was provided: add one row per sample")
    try:
        samplesheet = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add one row per sample")
    return samplesheet


def check_unique_samples(samplesheet: pd.DataFrame):
    repeated = samplesheet.loc[samplesheet["sample"].duplicated(), "sample"].unique()
    if len(repeated) > 0:
        raise ValueError(f"Each sample can be listed only once, but these are repeated: {', '.join(repeated)}")


def sequencing_type(samplesheet: pd.DataFrame, chosen: str) -> str:
    """The sequencing type to run with.

    nf-core/ampliseq runs either all samples paired-end or all single-end, and stops on a
    paired-end row without reverse reads, so Illumina data with any such row is analyzed
    as single-end, as in nf-core/ampliseq 2 on Cirro. Single-end types read only fastq_1.
    """
    chosen = chosen or "illumina_pe"
    if chosen == "illumina_pe" and (samplesheet["fastq_2"] == "").any():
        return "illumina_se"
    return chosen


def check_decontam(samplesheet: pd.DataFrame, decontam: str):
    """decontam needs negative controls (prevalence) or DNA quantities (frequency)."""

    if not decontam or decontam == "none":
        return
    controls = "control" in samplesheet.columns and (samplesheet["control"] == "control").any()
    quantities = "quant_reading" in samplesheet.columns and (samplesheet["quant_reading"] != "").any()
    if not (controls or quantities):
        raise ValueError(
            "Decontam needs negative controls or DNA quantities: mark the controls in the Control "
            "column, or fill in the Quantification column"
        )


def read_metadata(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def check_metadata_ids(samplesheet: pd.DataFrame, metadata: pd.DataFrame):
    """nf-core/ampliseq checks only that the metadata file exists, and QIIME2 fails late in
    the run when it lacks a sample, so check that every sample has a row in its first
    (ID) column."""

    missing = sorted(set(samplesheet["sample"]) - set(metadata.iloc[:, 0].str.strip()))
    if missing:
        raise ValueError(
            "The sample metadata file needs a row for every sample in the samplesheet, "
            f"with the ID in its first column. Missing: {', '.join(missing)}"
        )


def taxonomy_params(params: dict) -> dict:
    """Reference taxonomy params for the run. None means remove the param."""

    # The custom pickers are filled with the project's first reference as soon as they
    # are shown, and a run copied from before the box was ticked carries that value, so
    # they count only when the box is ticked
    if not params.get("use_custom_taxonomy"):
        return {"dada_ref_tax_custom": None, "dada_ref_tax_custom_sp": None}

    if not params.get("dada_ref_tax_custom"):
        raise ValueError("Use a Custom DADA2 Taxonomy is ticked, but no DADA2 Custom Taxonomy file was picked")

    # The custom reference replaces dada_ref_taxonomy; leaving that in overstates what ran
    taxonomy = {"dada_ref_taxonomy": None}
    if not params.get("dada_ref_tax_custom_sp"):
        # The pipeline refuses a custom taxonomy without a species file unless species assignment is off
        taxonomy["skip_dada_addspecies"] = True
    return taxonomy


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    samplesheet = read_samplesheet(ds.params.get("input"))
    check_unique_samples(samplesheet)
    check_decontam(samplesheet, ds.params.get("decontam"))

    run_type = sequencing_type(samplesheet, ds.params.get("sequencing_type"))
    if run_type != ds.params.get("sequencing_type"):
        ds.logger.info(f"Analyzing every sample as {run_type}: at least one row has no reverse reads")
    ds.add_param("sequencing_type", run_type, overwrite=True)

    if ds.params.get("metadata"):
        check_metadata_ids(samplesheet, read_metadata(ds.params["metadata"]))

    # Samples with too few reads are dropped at every stage, not just at input
    if ds.params.get("ignore_empty_input_files", False):
        ds.add_param("ignore_failed_filtering", True, overwrite=True)
        ds.add_param("ignore_failed_trimming", True, overwrite=True)

    set_params(ds, taxonomy_params(ds.params))
    for helper in HELPER_PARAMS:
        ds.remove_param(helper, force=True)
