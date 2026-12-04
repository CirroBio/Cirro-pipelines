#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

SAMPLESHEET_COLUMNS = ["sample", "fasta", "protein", "gbk", "gff", "gff_type"]
SCREENING_PARAMS = ["run_arg_screening", "run_amp_screening", "run_bgc_screening", "run_cazyme_screening"]

# Shared databases, relative to the funcscan_databases_base mapped in process-input.json.
# Each is the form the pipeline's own download step produces, so it is used as-is.
SHARED_DATABASES = {
    "arg_amrfinderplus_db": "amrfinderplus/amrfinderdb.tar.gz",
    # Raw CARD data. funcscan 4.0.0 means to skip its annotation step for a folder named
    # card_database_processed, but its check never matches a path, so the step always runs
    # (about a minute) and fails if the input folder already has that name.
    "arg_rgi_db": "card/card_db",
    "arg_deeparg_db": "deeparg/db",
    "bgc_antismash_db": "antismash/antismash_db",
    "bgc_deepbgc_db": "deepbgc/deepbgc_db",
    "cazyme_dbcan_db": "dbcan/dbcan_db",
    "amp_ampcombi_db": "ampcombi/amp_APD_database",
    "taxa_classification_mmseqs_db": "mmseqs/mmseqs_database",
}
SHARED_BAKTA_DB = "bakta/db-light"


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def read_samplesheet(path) -> pd.DataFrame:
    """Read the table Cirro wrote from the form, keeping every value as text."""

    if not path:
        raise ValueError("No genomes were provided: add at least one row with a contigs FASTA")
    try:
        samplesheet = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The genome table is empty: add at least one row with a contigs FASTA")
    return samplesheet


def check_samplesheet(samplesheet: pd.DataFrame) -> pd.DataFrame:
    """Enforce the column pairings the pipeline's schema needs but the form cannot express."""

    samplesheet = samplesheet.reindex(columns=SAMPLESHEET_COLUMNS, fill_value="")
    for _, row in samplesheet.iterrows():
        sample = row["sample"]
        if not row["fasta"]:
            raise ValueError(f"Sample {sample}: a contigs FASTA is required")
        if bool(row["protein"]) != bool(row["gbk"]):
            raise ValueError(f"Sample {sample}: give the protein FASTA and the GenBank file together, or neither")
        if row["gff"] and not row["protein"]:
            raise ValueError(f"Sample {sample}: a GFF needs the protein FASTA and GenBank file from the same annotation")
        if row["gff"] and not row["gff_type"]:
            raise ValueError(f"Sample {sample}: pick the GFF Type for its GFF")
    if samplesheet["sample"].duplicated().any():
        repeated = sorted(set(samplesheet.loc[samplesheet["sample"].duplicated(), "sample"]))
        raise ValueError(f"Each row needs its own sample name; repeated: {repeated}")
    return samplesheet


def check_screening(params: dict):
    if not any(params.get(key) for key in SCREENING_PARAMS):
        raise ValueError("Pick at least one screening type")


def database_params(base: str, annotation_tool: str, own_bakta_db: str) -> dict:
    """Point every database param at the shared set; a param the run doesn't use is ignored."""

    params = {key: join_uri(base, path) for key, path in SHARED_DATABASES.items()}
    if annotation_tool == "bakta":
        params["annotation_bakta_db"] = own_bakta_db.rstrip("/") if own_bakta_db else join_uri(base, SHARED_BAKTA_DB)
    else:
        params["annotation_bakta_db"] = None
    return params


def hmmsearch_params(models: str) -> dict:
    """Search the user's HMM only when one was picked."""

    if models:
        return {"amp_run_hmmsearch": True, "amp_hmmsearch_models": models}
    return {"amp_run_hmmsearch": False, "amp_hmmsearch_models": None}


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    samplesheet = check_samplesheet(read_samplesheet(ds.params.get("input")))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    check_screening(ds.params)
    set_params(ds, database_params(
        ds.params["funcscan_databases_base"],
        ds.params.get("annotation_tool"),
        ds.params.get("annotation_bakta_db"),
    ))
    set_params(ds, hmmsearch_params(ds.params.get("amp_hmmsearch_models")))
    ds.remove_param("funcscan_databases_base", force=True)
