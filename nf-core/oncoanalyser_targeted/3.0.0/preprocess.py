#!/usr/bin/env python3

from __future__ import annotations

import re
from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

SAMPLESHEET_COLUMNS = [
    "group_id", "subject_id", "sample_id", "sample_type", "sequence_type", "filetype", "info", "filepath",
]

# Shared reference set, relative to oncoanalyser_references_base (laid out by stage_shared_references.sh)
GENOME_FASTA = {
    "GRCh37_hmf": "Homo_sapiens.GRCh37.GATK.illumina.fasta",
    "GRCh38_hmf": "GRCh38_masked_exclusions_alts_hlas.fasta",
}
GENOME_VERSION = {"GRCh37_hmf": "37", "GRCh38_hmf": "38"}
# oncoanalyser 3.0.0 ships TSO500 resources for GRCh37 only (Constants.TSO500_PANEL_37_PATH)
TSO500_GENOME = "GRCh37_hmf"
CUSTOM_PANEL = "custom"

ALIGNMENT_KEYS = {("tumor", "dna"), ("normal", "dna"), ("donor", "dna"), ("tumor", "rna")}
DNA_KEYS = {("tumor", "dna"), ("normal", "dna"), ("donor", "dna")}


def _keys(sample_types, sequence_types):
    return {(sample_type, sequence_type) for sample_type in sample_types for sequence_type in sequence_types}


# The sample and sequence types each file type is read for: Constants.INPUT, plus the FASTQ,
# BAM/CRAM and index handling in Utils.parseInput. oncoanalyser ignores a row outside these.
ALLOWED_KEYS = {
    "fastq": ALIGNMENT_KEYS,
    "bam": ALIGNMENT_KEYS,
    "cram": ALIGNMENT_KEYS,
    "bai": ALIGNMENT_KEYS,
    "crai": ALIGNMENT_KEYS,
    "bam_redux": DNA_KEYS,
    "cram_redux": DNA_KEYS,
    "redux_dir": DNA_KEYS,
    "isofox_dir": {("tumor", "rna")},
    "amber_dir": _keys(["tumor", "tumor_normal"], ["dna"]),
    "cobalt_dir": _keys(["tumor", "tumor_normal"], ["dna"]),
    "esvee_dir": _keys(["tumor", "tumor_normal"], ["dna"]),
    "purple_dir": _keys(["tumor", "tumor_normal"], ["dna"]),
    "qsee_dir": _keys(["tumor", "tumor_normal"], ["dna"]),
    "sage_plot_dir": _keys(["tumor", "tumor_normal"], ["dna"]),
    "bamtools_dir": _keys(["tumor", "normal"], ["dna"]),
    "sage_dir": _keys(["tumor", "normal"], ["dna"]),
    "pave_dir": _keys(["tumor", "normal"], ["dna"]),
    "linx_anno_dir": _keys(["tumor", "normal"], ["dna"]),
    "sage_append_dir": _keys(["tumor", "normal"], ["dna_rna"]),
    "linx_plot_dir": {("tumor", "dna")},
    "chord_dir": {("tumor", "dna")},
    "sigs_dir": {("tumor", "dna")},
    "virusinterpreter_dir": {("tumor", "dna")},
    "lilac_dir": _keys(["tumor", "normal", "tumor_normal"], ["dna", "dna_rna"]),
    "cuppa_dir": _keys(["tumor"], ["dna", "rna", "dna_rna"]),
    "peach_dir": {("normal", "dna")},
}
# workflows/targeted.nf runs none of these tools
NOT_TARGETED = {"chord_dir", "cuppa_dir", "sigs_dir", "virusinterpreter_dir"}
# Utils.validateInput: each tumor DNA, tumor RNA and normal DNA sample needs one of these
READS_FILETYPES = {"fastq", "bam", "cram", "bam_redux", "cram_redux", "redux_dir"}
INFO_FIELDS = {"cancer_type", "flowcell", "lane", "library_id", "generate_redux_tsvs_only", "read_group_overrides"}

# Custom panel resources, matched by file name in the folder the user picks (form description).
# Required entries and optional ones as WorkflowMain.validateParams checks them.
PANEL_FILE_PATTERNS = {
    "driver_gene_panel": r"(driver_genes|drivergenepanel).*\.tsv$",
    "pon_artefacts": r"(pon_artefacts|somatic_artefacts).*\.tsv(\.gz)?$",
    "target_regions_bed": r"\.bed(\.gz)?$",
    "target_regions_normalisation": r"(cobalt_normalisation|region_normalisation).*\.tsv$",
    "msi_model_error_rates": r"ms_model_error_rates.*\.tsv$",
    "isofox_tpm_norm": r"(tpm_normalisation|gene_normalisation).*\.csv$",
    "isofox_counts": r"exp_counts.*\.csv$",
    "isofox_gc_ratios": r"exp_gc_ratios.*\.csv$",
    "known_umis": r"known_umis.*\.(tsv|txt|csv)$",
}
PANEL_REQUIRED = ["driver_gene_panel", "pon_artefacts", "target_regions_bed", "target_regions_normalisation"]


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


def parse_info(info: str, where: str) -> dict:
    """Split oncoanalyser's info cell (key:value pairs joined by ';') as Utils.parseInput does."""

    fields = {}
    for entry in info.split(";"):
        if not entry:
            continue
        key, _, value = entry.partition(":")
        key = key.lower()
        if key == "longitudinal_sample":
            raise ValueError(f"{where}: longitudinal_sample is for oncoanalyser's purity estimate mode, which this pipeline does not run")
        if key not in INFO_FIELDS:
            raise ValueError(f"{where}: unknown info field '{key}'; use {', '.join(sorted(INFO_FIELDS))}")
        if key in fields:
            raise ValueError(f"{where}: info field '{key}' is given twice")
        if not value and key != "generate_redux_tsvs_only":
            raise ValueError(f"{where}: info field '{key}' needs a value ('{key}:<value>')")
        fields[key] = value
    return fields


def format_info(fields: dict) -> str:
    return ";".join(f"{key}:{value}" if value else key for key, value in fields.items())


def prepare_samplesheet(table: pd.DataFrame, mode: str) -> pd.DataFrame:
    """Check the form's table against oncoanalyser's input rules and write its samplesheet.

    FASTQ R2 has a column of its own in the form; oncoanalyser takes 'R1;R2' in filepath.
    """

    if table.empty:
        raise ValueError("The samplesheet is empty: add at least one row")
    for column in ["subject_id", "info", "filepath_2"]:
        if column not in table.columns:
            table = table.assign(**{column: ""})
    table = table.reset_index(drop=True)

    allowed = {
        filetype: keys - ({("donor", "dna")} if mode == "targeted" else set())
        for filetype, keys in ALLOWED_KEYS.items()
        if not (mode == "targeted" and filetype in NOT_TARGETED)
    }

    rows = []
    for i, row in table.iterrows():
        where = f"Row {i + 1} ({row['sample_id']})"
        sample_type = row["sample_type"].lower()
        sequence_type = row["sequence_type"].lower()
        filetype = row["filetype"].lower()
        if filetype not in allowed:
            raise ValueError(f"{where}: {mode} mode does not read file type '{row['filetype']}'")
        if (sample_type, sequence_type) not in allowed[filetype]:
            raise ValueError(
                f"{where}: a {filetype} row is not read for {sample_type} {sequence_type}; it can be "
                + ", ".join(f"{a} {b}" for a, b in sorted(allowed[filetype]))
            )

        r1 = row["filepath"].rstrip("/")
        r2 = row["filepath_2"].rstrip("/")
        if filetype == "fastq" and not r2 and r1.count(";") == 1:
            r1, r2 = r1.split(";")
        if not r1:
            raise ValueError(f"{where}: pick a file or folder")
        if filetype == "fastq" and not r2:
            raise ValueError(f"{where}: a FASTQ row needs both R1 and R2")
        if filetype != "fastq" and r2:
            raise ValueError(f"{where}: FASTQ R2 is only for fastq rows")

        info = parse_info(row["info"], where)
        if "read_group_overrides" in info and filetype != "fastq":
            raise ValueError(f"{where}: read_group_overrides is only for fastq rows")
        if filetype == "fastq":
            info.setdefault("library_id", row["sample_id"])

        rows.append({
            "group_id": row["group_id"],
            "subject_id": row["subject_id"] or row["group_id"],
            "sample_id": row["sample_id"],
            "sample_type": sample_type,
            "sequence_type": sequence_type,
            "filetype": filetype,
            "info": info,
            "filepath": f"{r1};{r2}" if filetype == "fastq" else r1,
        })

    _number_lanes(rows)
    _check_groups(rows, mode)
    for row in rows:
        row["info"] = format_info(row["info"])
    return pd.DataFrame(rows, columns=SAMPLESHEET_COLUMNS)


def _number_lanes(rows: list):
    """Give FASTQ rows without a lane 001, 002, ... within their sample, skipping lanes in use."""

    taken = {}
    for row in rows:
        if row["filetype"] == "fastq" and "lane" in row["info"]:
            key = (row["group_id"], row["sample_type"], row["sequence_type"])
            taken.setdefault(key, set()).add((row["info"]["library_id"], row["info"]["lane"], row["info"].get("flowcell")))
    for row in rows:
        if row["filetype"] != "fastq" or "lane" in row["info"]:
            continue
        key = (row["group_id"], row["sample_type"], row["sequence_type"])
        used = taken.setdefault(key, set())
        n = 1
        while (row["info"]["library_id"], f"{n:03d}", row["info"].get("flowcell")) in used:
            n += 1
        row["info"]["lane"] = f"{n:03d}"
        used.add((row["info"]["library_id"], row["info"]["lane"], row["info"].get("flowcell")))


def _check_groups(rows: list, mode: str):
    """The per-group rules of Utils.parseInput and Utils.validateInput, checked before launch."""

    for group_id in dict.fromkeys(row["group_id"] for row in rows):
        group = [row for row in rows if row["group_id"] == group_id]

        subjects = sorted({row["subject_id"] for row in group})
        if len(subjects) > 1:
            raise ValueError(f"Group {group_id}: every row needs the same subject, got {', '.join(subjects)}")

        samples = {}
        files = {}
        for row in group:
            key = (row["sample_type"], row["sequence_type"])
            samples.setdefault(key, set()).add(row["sample_id"])
            files.setdefault(key, []).append(row)
        for (sample_type, sequence_type), names in samples.items():
            if len(names) > 1:
                raise ValueError(
                    f"Group {group_id}: one {sample_type} {sequence_type} sample per group, got {', '.join(sorted(names))}"
                )

        for (sample_type, sequence_type), key_rows in files.items():
            filetypes = [row["filetype"] for row in key_rows if row["filetype"] != "fastq"]
            repeated = sorted({filetype for filetype in filetypes if filetypes.count(filetype) > 1})
            if repeated:
                raise ValueError(f"Group {group_id}: {sample_type} {sequence_type} has more than one {', '.join(repeated)} row")
            if "redux_dir" in filetypes and {"bam_redux", "cram_redux"} & set(filetypes):
                raise ValueError(f"Group {group_id}: give {sample_type} {sequence_type} a REDUX folder or a REDUX alignment, not both")
            lanes = [
                (row["info"]["library_id"], row["info"]["lane"], row["info"].get("flowcell"))
                for row in key_rows if row["filetype"] == "fastq"
            ]
            if len(lanes) != len(set(lanes)):
                raise ValueError(f"Group {group_id}: {sample_type} {sequence_type} FASTQ rows repeat a library and lane")
            if (sample_type, sequence_type) in {("tumor", "dna"), ("tumor", "rna"), ("normal", "dna")} \
                    and not READS_FILETYPES & {row["filetype"] for row in key_rows}:
                raise ValueError(
                    f"Group {group_id}: {sample_type} {sequence_type} needs reads: a FASTQ, BAM, CRAM, REDUX alignment or REDUX folder row"
                )

        has = set(samples)
        if ("donor", "dna") in has and ("normal", "dna") not in has:
            raise ValueError(f"Group {group_id}: a donor sample needs a normal sample")
        if ("normal", "dna") in has and ("tumor", "dna") not in has:
            raise ValueError(f"Group {group_id}: a normal sample needs a tumor DNA sample (germline-only analysis is not supported)")
        if mode == "targeted" and ("tumor", "rna") in has and ("tumor", "dna") not in has:
            raise ValueError(f"Group {group_id}: panel analysis needs tumor DNA; RNA alone is not supported")

        names = [next(iter(samples[key])) for key in [("tumor", "dna"), ("tumor", "rna"), ("normal", "dna")] if key in samples]
        if len(names) != len(set(names)):
            raise ValueError(f"Group {group_id}: tumor DNA, tumor RNA and normal samples need different names")


def reference_params(references_base: str, genome: str) -> dict:
    """Point oncoanalyser at the pre-extracted shared set, as tests/cached_refs.config does upstream."""

    genome_base = join_uri(references_base, genome)
    fasta = join_uri(genome_base, GENOME_FASTA[genome])
    return {
        "genome": genome,
        "ref_data_genome_fasta": fasta,
        "ref_data_genome_fai": f"{fasta}.fai",
        "ref_data_genome_dict": f"{fasta}.dict",
        "ref_data_genome_img": f"{fasta}.img",
        "ref_data_genome_bwamem2_index": join_uri(genome_base, "bwa-mem2_index/"),
        "ref_data_genome_gridss_index": join_uri(genome_base, "gridss_index/"),
        "ref_data_genome_star_index": join_uri(genome_base, "star_index/"),
        "ref_data_hmf_data_path": join_uri(genome_base, "hmf_pipeline_resources/"),
    }


def panel_genome(panel: str, genome: str) -> str:
    if panel == "tso500":
        return TSO500_GENOME
    if genome not in GENOME_FASTA:
        raise ValueError("Choose the genome your custom panel resources were made for")
    return genome


def match_panel_files(names: list, genome: str) -> dict:
    """Assign the files in a custom panel folder to oncoanalyser's panel_data_paths entries."""

    other_version = {"37": "38", "38": "37"}[GENOME_VERSION[genome]]
    wrong_genome = sorted(name for name in names if f".{other_version}." in name)
    if wrong_genome:
        raise ValueError(f"These panel files look like GRCh{other_version} files, not {genome}: {', '.join(wrong_genome)}")

    paths = {}
    for entry, pattern in PANEL_FILE_PATTERNS.items():
        matches = sorted(name for name in names if re.search(pattern, name, re.IGNORECASE))
        if len(matches) > 1:
            raise ValueError(f"More than one file in the panel folder could be {entry}: {', '.join(matches)}")
        # oncoanalyser takes [] for an optional entry the panel does not have
        paths[entry] = matches[0] if matches else []
    missing = [entry for entry in PANEL_REQUIRED if not paths[entry]]
    if missing:
        raise ValueError(f"The panel folder has no file for {', '.join(missing)}")
    return paths


def panel_params(panel: str, genome: str, references_base: str, custom_folder: str,
                 custom_files: list, umi_type: str) -> dict:
    """Panel params for targeted mode; None means remove the param."""

    if panel == "tso500":
        return {
            "panel": "tso500",
            "ref_data_panel_data_path": join_uri(references_base, f"{TSO500_GENOME}/panel_resources/tso500/"),
            "umi_type": None,
        }
    if not custom_folder:
        raise ValueError("Pick the folder that holds your custom panel resources")
    paths = match_panel_files(custom_files, genome)
    if umi_type == "msk" and not paths["known_umis"]:
        # fastq-tools UMI processing (msk) refuses to run without known_umis
        raise ValueError("MSK UMIs need a known_umis file in the panel folder")
    return {
        "panel": CUSTOM_PANEL,
        "force_panel": True,
        "ref_data_panel_data_path": custom_folder.rstrip("/") + "/",
        "panel_data_paths": {CUSTOM_PANEL: {GENOME_VERSION[genome]: paths}},
        "umi_type": None if umi_type in (None, "", "none") else umi_type,
    }


def list_folder_files(uri: str) -> list:
    """Names of the files directly inside an S3 folder."""

    import boto3

    bucket, _, prefix = uri.removeprefix("s3://").partition("/")
    prefix = prefix.rstrip("/") + "/"
    names = []
    for page in boto3.client("s3").get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix, Delimiter="/"):
        names += [item["Key"][len(prefix):] for item in page.get("Contents", [])]
    return [name for name in names if name]


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()
    mode = ds.params["mode"]
    references_base = ds.params["oncoanalyser_references_base"]

    samplesheet = prepare_samplesheet(read_table(ds.params.get("input")), mode)
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    genome = ds.params.get("genome")
    if mode == "targeted":
        panel = ds.params["panel"]
        genome = panel_genome(panel, genome)
        custom_folder = ds.params.get("custom_panel_resources")
        set_params(ds, panel_params(
            panel,
            genome,
            references_base,
            custom_folder,
            list_folder_files(custom_folder) if panel == CUSTOM_PANEL and custom_folder else [],
            ds.params.get("umi_type"),
        ))
    set_params(ds, reference_params(references_base, genome))

    for helper in ["oncoanalyser_references_base", "custom_panel_resources"]:
        ds.remove_param(helper, force=True)
