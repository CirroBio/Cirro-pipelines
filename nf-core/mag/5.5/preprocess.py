#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

# Databases staged for this version, relative to mag_references_base (process-input.json)
GTDB_DB = "gtdbtk/gtdbtk_r232_data.tar.gz"
CHECKM2_DB = "checkm2/checkm2_db_v3.dmnd"
GENOMAD_DB = "genomad/genomad_db_v1.9/"

DEFAULT_SHORT_READS_PLATFORM = "ILLUMINA"
DEFAULT_LONG_READS_PLATFORM = "OXFORD_NANOPORE"

# Form-only switches, consumed here
HELPER_PARAMS = ["mag_references_base", "run_gtdb", "run_cat", "skip_metaeuk"]


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def absolute_reference(value, references_base: str):
    """Form values name a path under the references bucket rather than a full URI."""

    if not isinstance(value, str) or not value or value.startswith("s3://"):
        return value
    return join_uri(references_base, value)


def read_samplesheet(path) -> pd.DataFrame:
    """Read the samplesheet filled out in the form, keeping every value as text."""

    # The form field is marked required, but an empty table can still be submitted,
    # in which case Cirro either omits the param or writes an empty file
    if not path:
        raise ValueError("No samplesheet was provided: add at least one row of reads")
    try:
        # Read every value as text, so that sample names like "01" are kept as-is
        samplesheet = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one row of reads")
    return samplesheet


def fill_defaults(samplesheet: pd.DataFrame) -> pd.DataFrame:
    """Fill the cells the pipeline requires but the form lets users leave blank.

    A blank group is group 0; a blank platform is Illumina for short reads and
    Oxford Nanopore for long reads, which is what nf-core/mag 3 assumed.
    """

    samplesheet = samplesheet.copy()
    for column in ["run", "group", "short_reads_1", "short_reads_2", "short_reads_platform",
                   "long_reads", "long_reads_platform"]:
        if column not in samplesheet.columns:
            samplesheet[column] = ""

    has_short = samplesheet["short_reads_1"] != ""
    has_long = samplesheet["long_reads"] != ""
    samplesheet["group"] = samplesheet["group"].replace("", "0")
    samplesheet.loc[has_short & (samplesheet["short_reads_platform"] == ""), "short_reads_platform"] = DEFAULT_SHORT_READS_PLATFORM
    samplesheet.loc[has_long & (samplesheet["long_reads_platform"] == ""), "long_reads_platform"] = DEFAULT_LONG_READS_PLATFORM
    return samplesheet


def check_rows(samplesheet: pd.DataFrame):
    """Fail on rows the pipeline rejects, with a message that names them."""

    no_reads = samplesheet.loc[(samplesheet["short_reads_1"] == "") & (samplesheet["long_reads"] == ""), "sample"]
    if len(no_reads) > 0:
        raise ValueError(f"Each row needs short reads, long reads or both; check sample(s) {', '.join(no_reads.unique())}")

    r2_only = samplesheet.loc[(samplesheet["short_reads_1"] == "") & (samplesheet["short_reads_2"] != ""), "sample"]
    if len(r2_only) > 0:
        raise ValueError(f"Short reads (R2) needs Short reads (R1); check sample(s) {', '.join(r2_only.unique())}")

    # The pipeline reads a blank run as run 0, so a blank and a 0 also collide
    keys = samplesheet[["sample", "run"]].replace({"run": {"": "0"}})
    duplicated = keys.loc[keys.duplicated(keep=False), "sample"].unique()
    if len(duplicated) > 0:
        raise ValueError(
            f"Each row of a sample needs a different run ID; check sample(s) {', '.join(duplicated)}"
        )


def is_single_end(samplesheet: pd.DataFrame) -> bool:
    """Whether the short reads are single-end, which the pipeline cannot mix with paired-end."""

    short = samplesheet.loc[samplesheet["short_reads_1"] != ""]
    paired = short["short_reads_2"] != ""
    if paired.all():
        return False
    if not paired.any():
        return True
    raise ValueError(
        "Short reads must be all single-end or all paired-end: "
        "fill in Short reads (R2) for every row with short reads, or for none"
    )


def busco_lineage(busco_db: str) -> str:
    """The lineage a BUSCO dataset archive holds, e.g. bacteria_odb10 for bacteria_odb10.2024-01-08.tar.gz."""

    return busco_db.rstrip("/").rsplit("/", 1)[-1].split(".", 1)[0]


def database_params(params: dict, mag_references_base: str, references_base: str) -> dict:
    """Database and tool switches for the run. None means remove the param.

    Databases are only passed for the steps that run, so a run never stages one it
    does not use (the pipeline checks that every database it is given exists).
    """

    skip_binqc = bool(params.get("skip_binqc"))
    run_busco = bool(params.get("run_busco")) and not skip_binqc
    run_checkm = bool(params.get("run_checkm")) and not skip_binqc
    run_checkm2 = bool(params.get("run_checkm2")) and not skip_binqc
    run_gtdb = bool(params.get("run_gtdb"))
    busco_db = absolute_reference(params.get("busco_db"), references_base)

    return {
        # The pipeline refuses --skip_binqc together with any --run_<tool>
        "run_busco": run_busco,
        "run_checkm": run_checkm,
        "run_checkm2": run_checkm2,
        "busco_db": busco_db if run_busco and busco_db else None,
        "busco_db_lineage": busco_lineage(busco_db) if run_busco and busco_db else None,
        "checkm_db": params.get("checkm_db") if run_checkm else None,
        "checkm2_db": join_uri(mag_references_base, CHECKM2_DB) if run_checkm2 else None,
        "skip_gtdbtk": not run_gtdb,
        "gtdb_db": join_uri(mag_references_base, GTDB_DB) if run_gtdb else None,
        "cat_db": params.get("cat_db") if params.get("run_cat") else None,
        "genomad_db": join_uri(mag_references_base, GENOMAD_DB) if params.get("run_virus_identification") else None,
        # MetaEuk runs whenever it has a database, so skipping it means passing none
        "metaeuk_db": None if params.get("skip_metaeuk") else absolute_reference(params.get("metaeuk_db"), references_base),
    }


def host_params(host_genome) -> dict:
    """The pipeline removes host reads whenever host_genome is set, so "none" removes the param."""

    return {"host_genome": None if host_genome in (None, "", "none") else host_genome}


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    set_params(ds, database_params(ds.params, ds.params["mag_references_base"], ds.references_base))
    set_params(ds, host_params(ds.params.get("host_genome")))
    for helper in HELPER_PARAMS:
        ds.remove_param(helper, force=True)

    samplesheet = fill_defaults(read_samplesheet(ds.params.get("input")))
    check_rows(samplesheet)

    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    if is_single_end(samplesheet):
        ds.add_param("single_end", True)
