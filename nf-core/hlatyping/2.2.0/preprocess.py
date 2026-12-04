#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

COLUMNS = ["sample", "fastq_1", "fastq_2", "bam", "seq_type"]


def read_samplesheet(path) -> pd.DataFrame:
    """Read the samplesheet filled out in the form, keeping every value as text."""

    # An empty table can still be submitted, in which case Cirro either omits the param
    # or writes an empty file
    if not path:
        raise ValueError("No samplesheet was provided: add at least one row of reads")
    try:
        samplesheet = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one row of reads")
    return samplesheet


def validate_samplesheet(samplesheet: pd.DataFrame) -> pd.DataFrame:
    """Check each row names its reads one way, which the pipeline does not check itself."""

    samplesheet = samplesheet.reindex(columns=COLUMNS, fill_value="")
    for _, row in samplesheet.iterrows():
        if (row["fastq_1"] == "") == (row["bam"] == ""):
            raise ValueError(f"Sample {row['sample']}: give either FASTQ (R1) or a BAM, not both or neither")
        if row["bam"] and row["fastq_2"]:
            raise ValueError(f"Sample {row['sample']}: a BAM row cannot also have FASTQ (R2)")
        if row["seq_type"] not in ("dna", "rna"):
            raise ValueError(f"Sample {row['sample']}: set Sequencing Type to DNA or RNA")
    return samplesheet


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds: PreprocessDataset = PreprocessDataset.from_running()

    samplesheet = validate_samplesheet(read_samplesheet(ds.params.get("input")))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)
