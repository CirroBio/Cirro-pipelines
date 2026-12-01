#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

DATABASE_COLUMNS = ["tool", "db_name", "db_params", "db_type", "db_path"]

# Shared databases, relative to the shared_databases_base mapped in process-input.json.
# A Bracken row also runs Kraken2 on the same database; its db_params must hold a ';'.
SHARED_DATABASES = {
    "kraken2_standard_8": {
        "tool": "bracken",
        "db_name": "k2_standard_8",
        "db_params": ";",
        "db_type": "short;long",
        "db_path": "kraken2/k2_standard_08gb/",
    },
    "metaphlan_vjun23": {
        "tool": "metaphlan",
        "db_name": "mpa_vJun23",
        "db_params": "",
        "db_type": "short;long",
        "db_path": "metaphlan/mpa_vJun23_CHOCOPhlAnSGB_202403/",
    },
    "sylph_gtdb_r220": {
        "tool": "sylph",
        "db_name": "gtdb_r220",
        "db_params": "",
        "db_type": "short;long",
        "db_path": "sylph/gtdb-r220-c200-dbv1.syldb",
    },
}
SHARED_SYLPH_TAXONOMY = "sylph/gtdb_r220_metadata.tsv.gz"
SHARED_TAXDUMP = "taxdump/"

HUMAN_HOST_REFERENCE = "igenomes/Homo_sapiens/NCBI/GRCh38/Sequence/WholeGenomeFasta/genome.fa"
HUMAN_HOST_BOWTIE2_INDEX = "igenomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/"


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def read_table(path) -> pd.DataFrame:
    """Read a table Cirro wrote from the form, keeping every value as text.

    A table the user never touched has no param, and one left empty is written as an
    empty file; both come back as an empty frame.
    """
    if not path:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def prepare_samplesheet(samplesheet: pd.DataFrame) -> pd.DataFrame:
    """Fill the blanks the form allows: platform defaults to Illumina, runs are numbered."""

    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one row of reads")
    for column in ["run_accession", "instrument_platform", "fastq_1", "fastq_2", "fasta"]:
        if column not in samplesheet.columns:
            samplesheet = samplesheet.assign(**{column: ""})

    has_fastq = samplesheet["fastq_1"] != ""
    has_fasta = samplesheet["fasta"] != ""
    for sample in samplesheet.loc[has_fastq == has_fasta, "sample"]:
        raise ValueError(f"Sample {sample}: give either FASTQ (R1) or FASTA, not both or neither")
    for sample in samplesheet.loc[has_fasta & (samplesheet["fastq_2"] != ""), "sample"]:
        raise ValueError(f"Sample {sample}: a FASTA row cannot also have FASTQ (R2)")

    samplesheet = samplesheet.assign(
        instrument_platform=samplesheet["instrument_platform"].replace("", "ILLUMINA")
    )

    # Number blank runs within each sample, skipping names already taken
    run_accession = samplesheet["run_accession"].copy()
    for sample, rows in samplesheet.groupby("sample", sort=False):
        taken = set(rows["run_accession"]) - {""}
        n = 0
        for i in rows.index[rows["run_accession"] == ""]:
            n += 1
            while f"{sample}_{n}" in taken:
                n += 1
            run_accession[i] = f"{sample}_{n}"
            taken.add(run_accession[i])
    samplesheet = samplesheet.assign(run_accession=run_accession)

    duplicated = samplesheet.duplicated(["sample", "run_accession"], keep=False)
    if duplicated.any():
        pairs = sorted(set(zip(samplesheet.loc[duplicated, "sample"], samplesheet.loc[duplicated, "run_accession"])))
        raise ValueError(f"Each run of a sample needs its own Run name; repeated: {pairs}")

    return samplesheet[["sample", "run_accession", "instrument_platform", "fastq_1", "fastq_2", "fasta"]]


def build_databases(user_databases: pd.DataFrame, shared: list, shared_base: str) -> pd.DataFrame:
    """Combine the user's database rows with the shared databases picked in the form."""

    shared_rows = [
        {**SHARED_DATABASES[key], "db_path": join_uri(shared_base, SHARED_DATABASES[key]["db_path"])}
        for key in shared
    ]
    databases = pd.concat(
        [user_databases.reindex(columns=DATABASE_COLUMNS, fill_value=""), pd.DataFrame(shared_rows, columns=DATABASE_COLUMNS)],
        ignore_index=True,
    ).fillna("")

    if databases.empty:
        raise ValueError("No databases: select a shared database or add one under Your Databases")
    duplicated = databases.duplicated(["tool", "db_name"], keep=False)
    if duplicated.any():
        pairs = sorted(set(zip(databases.loc[duplicated, "tool"], databases.loc[duplicated, "db_name"])))
        raise ValueError(f"Database names must be unique per profiler; repeated: {pairs}")
    # Kraken2 and Bracken share one namespace, since a Bracken row also runs Kraken2
    kraken = databases[databases["tool"].isin(["kraken2", "bracken"])]
    if kraken["db_name"].duplicated().any():
        raise ValueError("A Kraken2 and a Bracken database cannot share a name")
    for i in databases.index[(databases["tool"] == "bracken") & ~databases["db_params"].str.contains(";")]:
        # taxprofiler needs the ';' to tell Kraken2 arguments from Bracken ones
        databases.loc[i, "db_params"] = databases.loc[i, "db_params"] + ";"
    return databases


def profiler_params(databases: pd.DataFrame) -> dict:
    """Turn on every profiler that has a database."""

    params = {f"run_{tool}": True for tool in sorted(set(databases["tool"]))}
    if "run_bracken" in params:
        # taxprofiler refuses run_bracken without run_kraken2, even with no Kraken2-only rows
        params["run_kraken2"] = True
        params["bracken_save_intermediatekraken2"] = True
    return params


def taxonomy_params(annotate: bool, shared_base: str) -> dict:
    """Give taxpasta the NCBI taxonomy only when the tables get names, ranks or lineages.

    taxpasta loads the whole taxdump (names.dmp alone is over 300 MB) whenever it is set.
    """
    return {"taxpasta_taxonomy_dir": join_uri(shared_base, SHARED_TAXDUMP) if annotate else None}


def host_params(host: str, references_base: str, reference: str, index: str) -> dict:
    """Host removal params for the form's choice; None means remove the param."""

    if host == "none" or not host:
        return {
            "perform_shortread_hostremoval": False,
            "perform_longread_hostremoval": False,
            "hostremoval_reference": None,
            "shortread_hostremoval_index": None,
        }
    if host == "human":
        reference = join_uri(references_base, HUMAN_HOST_REFERENCE)
        index = join_uri(references_base, HUMAN_HOST_BOWTIE2_INDEX)
    elif not reference:
        raise ValueError("Removing reads from your own genome needs its FASTA")
    return {
        "perform_shortread_hostremoval": True,
        "perform_longread_hostremoval": True,
        "hostremoval_reference": reference,
        # The pipeline builds the Bowtie2 index from the FASTA when none is given
        "shortread_hostremoval_index": index.rstrip("/") if index else None,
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

    samplesheet = prepare_samplesheet(read_table(ds.params.get("input")))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    shared = ds.params.get("shared_databases") or []
    shared_base = ds.params["shared_databases_base"]
    databases = build_databases(read_table(ds.params.get("user_databases")), shared, shared_base)
    databases.to_csv(ds.params["databases"], index=None)
    set_params(ds, profiler_params(databases))

    if "sylph_gtdb_r220" in shared and not ds.params.get("sylph_taxonomy"):
        ds.add_param("sylph_taxonomy", join_uri(shared_base, SHARED_SYLPH_TAXONOMY), overwrite=True)
    set_params(ds, taxonomy_params(
        any(ds.params.get(f"taxpasta_add_{part}") for part in ["name", "rank", "lineage"]),
        shared_base,
    ))

    set_params(ds, host_params(
        ds.params.get("host"),
        ds.references_base,
        ds.params.get("hostremoval_reference"),
        ds.params.get("shortread_hostremoval_index"),
    ))

    for helper in ["user_databases", "shared_databases", "shared_databases_base", "host"]:
        ds.remove_param(helper, force=True)
