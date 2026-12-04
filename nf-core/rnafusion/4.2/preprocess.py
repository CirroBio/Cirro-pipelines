#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

DETECTORS = ["arriba", "starfusion", "fusioncatcher", "ctatsplicing", "stringtie"]


def read_samplesheet(path) -> pd.DataFrame:
    """Read the samplesheet filled out in the form, keeping every value as text."""

    # The form field is marked required, but an empty table can still be submitted,
    # in which case Cirro either omits the param or writes an empty file
    if not path:
        raise ValueError("No samplesheet was provided: add at least one row of FASTQ files")
    try:
        # Read every value as text, so that sample names like "01" are kept as-is
        samplesheet = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one row of FASTQ files")
    return samplesheet


def fill_strandedness(samplesheet: pd.DataFrame) -> pd.DataFrame:
    """Mark every row that leaves strandedness blank as unknown; the pipeline requires a value."""

    if "strandedness" not in samplesheet.columns:
        samplesheet = samplesheet.assign(strandedness="")
    return samplesheet.assign(strandedness=samplesheet["strandedness"].replace("", "unknown"))


def tool_params(detectors, reports: bool, trim: bool, qc: bool) -> dict:
    """rnafusion 4 takes one comma-separated `tools` list for detectors, reports, trimming and QC.

    None means remove the param.
    """

    picked = [tool for tool in DETECTORS if tool in (detectors or [])]
    unknown = sorted(set(detectors or []) - set(DETECTORS))
    if unknown:
        raise ValueError(f"Unknown fusion detection tools: {', '.join(unknown)}")
    if not picked:
        raise ValueError("Pick at least one fusion detection tool")

    tools = list(picked)
    if reports:
        tools += ["fusionreport", "fusioninspector"]
    if trim:
        tools.append("fastp")
    if qc:
        tools.append("salmon")
    return {
        "tools": ",".join(tools),
        "skip_vis": None if reports else True,
        "skip_qc": None if qc else True,
    }


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    samplesheet = fill_strandedness(read_samplesheet(ds.params.get("input")))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    set_params(ds, tool_params(
        ds.params.get("tools"),
        ds.params.get("reports"),
        ds.params.get("trim"),
        ds.params.get("qc"),
    ))
    for helper in ["reports", "trim", "qc"]:
        ds.remove_param(helper, force=True)
