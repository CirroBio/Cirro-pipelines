#!/usr/bin/env python3
"""Tidy the parameters passed to epi2me-labs/wf-clone-validation."""
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset


def drop_empty_params(ds: "PreprocessDataset"):
    """Unset optional form fields arrive as empty strings; remove them so the
    workflow does not receive e.g. --primers ''."""
    for key, value in list(ds.params.items()):
        if value == "":
            ds.logger.info(f"Removing empty parameter: {key}")
            ds.remove_param(key, force=True)


def end_fastq_with_slash(ds: "PreprocessDataset"):
    """HealthOmics reads an S3 value with no trailing slash as an object key, and fails
    the run before any task when no such object exists. The workflow opens the folder
    with file() and joins nothing onto it as text, so one slash is safe on Batch too."""
    ds.add_param("fastq", ds.params["fastq"].rstrip("/") + "/", overwrite=True)


def check_sample_options(ds: "PreprocessDataset"):
    if ds.params.get("sample") and ds.params.get("sample_sheet"):
        raise ValueError(
            "Set either a sample name (for non-multiplexed reads) or a sample sheet "
            "(for multiplexed reads), not both"
        )


if __name__ == "__main__":

    # Imported here so that test_preprocess.py runs without the SDK
    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    drop_empty_params(ds)
    end_fastq_with_slash(ds)
    check_sample_options(ds)

    # The HealthOmics pre-process Lambda reads params.json from the working directory and
    # fails the run when that file is absent. The SDK writes the file only when a parameter
    # changes, so a run that removes nothing must write it explicitly.
    ds.keep_params(list(ds.params.keys()))

    ds.logger.info("Final parameters:")
    for k, v in ds.params.items():
        ds.logger.info(f"{k}: {v}")
