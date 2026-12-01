#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

# Upstream metadata columns that must hold a value; blanks become NA
NA_COLUMNS = ["tissue", "sex", "age", "biomaterial_provider",
              "intervention", "collection_time_point_relative", "cell_subset"]
REQUIRED_COLUMNS = ["sample_id", "filename", "subject_id", "species", "pcr_target_locus"]
COLUMN_ORDER = REQUIRED_COLUMNS + ["single_cell"] + NA_COLUMNS

GERMLINE_BUNDLE = {
    "reference_fasta": "germlines/imgtdb_base.zip",
    "reference_igblast": "germlines/igblast_base.zip",
}


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def read_table(path) -> pd.DataFrame:
    """Read the TSV Cirro wrote from the form, keeping every value as text."""
    if not path:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def prepare_samplesheet(samplesheet: pd.DataFrame) -> pd.DataFrame:
    """Fill what the form leaves blank: Single Cell defaults to TRUE, metadata to NA."""

    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one file of sequences")
    for column in COLUMN_ORDER:
        if column not in samplesheet.columns:
            samplesheet = samplesheet.assign(**{column: ""})

    repeated = samplesheet.loc[samplesheet["sample_id"].duplicated(), "sample_id"]
    if not repeated.empty:
        raise ValueError(f"Each sample needs its own row; repeated: {sorted(set(repeated))}")
    for column in REQUIRED_COLUMNS:
        missing = samplesheet.loc[samplesheet[column] == "", "sample_id"]
        if not missing.empty:
            raise ValueError(f"{column} is blank for: {sorted(missing)}")

    filled = {column: samplesheet[column].replace("", "NA") for column in NA_COLUMNS}
    samplesheet = samplesheet.assign(single_cell=samplesheet["single_cell"].replace("", "TRUE"), **filled)
    return samplesheet[COLUMN_ORDER]


def clonal_threshold(form_value: str):
    if form_value in (None, "", "auto"):
        return "auto"
    return float(form_value)


def germline_params(choice: str, references_base: str) -> dict:
    """None means remove the param."""
    if choice in (None, "", "cirro"):
        return {"fetch_germlines": "none",
                **{key: join_uri(references_base, path) for key, path in GERMLINE_BUNDLE.items()}}
    return {"fetch_germlines": choice, "reference_fasta": None, "reference_igblast": None}


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    samplesheet = prepare_samplesheet(read_table(ds.params.get("input")))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], sep="\t", index=None)

    params = germline_params(ds.params.get("germline_reference"), ds.params["airrflow_references_base"])
    params["clonal_threshold"] = clonal_threshold(ds.params.get("clonal_threshold"))
    set_params(ds, params)

    for helper in ["germline_reference", "airrflow_references_base"]:
        ds.remove_param(helper, force=True)
