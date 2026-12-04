#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

SAMPLESHEET_COLUMNS = [
    "sample", "fastq_1", "fastq_2", "bam", "bai", "cram", "crai", "vcf", "tbi", "seq_platform", "seq_center",
]
INPUT_TYPES = ["fastq_1", "bam", "cram", "vcf"]
# Files a row may carry only alongside its main input
COMPANIONS = {"fastq_2": "fastq_1", "bai": "bam", "crai": "cram", "tbi": "vcf"}

# The iGenomes builds rnavar names for these choices. Neither carries known sites, so base
# recalibration uses the GATK bundle in the same iGenomes tree (relative to igenomes_base).
# Contig names match: UCSC-style for NCBI GRCh38 and hg38, numeric for Ensembl GRCh37 and b37.
GATK_BUNDLE = {
    "GRCh38": {
        "dbsnp": "Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/dbsnp_146.hg38.vcf.gz",
        "known_indels": "Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz",
    },
    "GRCh37": {
        "dbsnp": "Homo_sapiens/GATK/GRCh37/Annotation/GATKBundle/dbsnp_138.b37.vcf.gz",
        "known_indels": "Homo_sapiens/GATK/GRCh37/Annotation/GATKBundle/Mills_and_1000G_gold_standard.indels.b37.vcf.gz",
    },
}


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def read_samplesheet(path) -> pd.DataFrame:
    """Read the table filled out in the form, keeping every value as text."""

    # A table the user never touched has no param; one left empty is an empty file
    if not path:
        raise ValueError("The samplesheet is empty: add at least one sample")
    try:
        samplesheet = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one sample")
    return samplesheet.reindex(columns=SAMPLESHEET_COLUMNS, fill_value="")


def check_samplesheet(samplesheet: pd.DataFrame, annotate: bool):
    """Fail before launch on the tables rnavar would reject, or silently misread."""

    filled = samplesheet[INPUT_TYPES] != ""
    for sample in samplesheet.loc[filled.sum(axis=1) != 1, "sample"]:
        raise ValueError(f"Sample {sample}: fill exactly one of FASTQ (R1), BAM, CRAM or VCF in each row")
    for companion, main in COMPANIONS.items():
        stray = (samplesheet[companion] != "") & (samplesheet[main] == "")
        for sample in samplesheet.loc[stray, "sample"]:
            raise ValueError(f"Sample {sample}: a {companion} file needs a {main} file in the same row")

    input_type = filled.idxmax(axis=1)
    if (input_type == "vcf").any() and not annotate:
        raise ValueError("VCF rows are only annotated: select VEP or snpEff, or remove the VCF rows")

    for sample, types in input_type.groupby(samplesheet["sample"], sort=False):
        if types.nunique() > 1:
            raise ValueError(f"Sample {sample}: all of its rows must be the same kind of input (FASTQ, BAM, CRAM or VCF)")
        # rnavar merges FASTQ runs, but keeps only the first BAM, CRAM or VCF of a sample
        if types.iloc[0] != "fastq_1" and len(types) > 1:
            raise ValueError(f"Sample {sample}: give one BAM, CRAM or VCF per sample")
        if types.iloc[0] == "fastq_1":
            paired = samplesheet.loc[types.index, "fastq_2"] != ""
            if paired.nunique() > 1:
                raise ValueError(f"Sample {sample}: its runs must all be single-end or all paired-end")


def genome_params(genome_source: str, star_index: str, fasta: str, annotation_file: str) -> dict:
    """Reference params for the form's genome choice; None means remove the param.

    The form keeps values typed into a genome choice the user then left, so the fields
    of the other choices are removed.
    """

    if genome_source in GATK_BUNDLE:
        return {"genome": genome_source, "igenomes_ignore": False, "fasta": None, "star_index": None}

    # Without igenomes_ignore, rnavar's default genome (GRCh38) fills in whatever the
    # reference leaves out, the STAR index included
    params = {"genome": None, "igenomes_ignore": True}
    if genome_source == "star_dataset":
        if not star_index:
            raise ValueError("Select a STAR genome index dataset")
        # A whole dataset picked in the folder picker ends in a slash
        folder = star_index.rstrip("/")
        return {
            **params,
            "star_index": folder,
            "fasta": f"{folder}/genome.fasta",
            "fasta_fai": f"{folder}/genome.fasta.fai",
            "gtf": f"{folder}/genome.gtf",
        }
    if genome_source == "custom":
        if not fasta or not annotation_file:
            raise ValueError("Your own genome needs its FASTA and its GTF or GFF3 annotation")
        annotation_param = "gtf" if annotation_file.endswith(".gtf") else "gff"
        return {
            **params,
            "fasta": fasta,
            annotation_param: annotation_file,
            "star_index": star_index.rstrip("/") if star_index else None,
        }
    raise ValueError(f"Unknown genome choice: {genome_source!r}")


def known_sites_params(genome_source: str, igenomes_base: str, recalibrate: bool, dbsnp: str, known_indels: str) -> dict:
    """Known sites for BQSR and dbSNP IDs; rnavar refuses BQSR when it has neither file."""

    if genome_source in GATK_BUNDLE:
        bundle = {key: join_uri(igenomes_base, path) for key, path in GATK_BUNDLE[genome_source].items()}
        return {
            "dbsnp": bundle["dbsnp"],
            "dbsnp_tbi": bundle["dbsnp"] + ".tbi",
            "known_indels": bundle["known_indels"],
            "known_indels_tbi": bundle["known_indels"] + ".tbi",
            "skip_baserecalibration": not recalibrate,
        }
    # The pipeline indexes the user's own files
    return {
        "dbsnp": dbsnp or None,
        "dbsnp_tbi": None,
        "known_indels": known_indels or None,
        "known_indels_tbi": None,
        "skip_baserecalibration": not (recalibrate and (dbsnp or known_indels)),
    }


def annotation_params(genome_source: str, annotation_tools: list) -> dict:
    if not annotation_tools:
        return {"tools": None}
    if genome_source not in GATK_BUNDLE:
        raise ValueError("VEP and snpEff annotation need Human GRCh38 or GRCh37 as the genome")
    return {"tools": ",".join(annotation_tools)}


def filter_thresholds(params: dict) -> dict:
    """Pass the QD and FS thresholds as decimals.

    rnavar writes them into GATK filter expressions ("QD < 2"); GATK's JEXL then compares a
    decimal QD against a whole number and fails ("For input string: 24.25"). A float keeps
    the decimal point through params.json ("QD < 2.0"), as in rnavar's own defaults.
    """
    return {
        key: float(params[key]) if params.get(key) is not None else None
        for key in ("gatk_vf_qd_filter", "gatk_vf_fs_filter")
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

    genome_source = ds.params["genome_source"]
    annotation_tools = ds.params.get("annotation_tools") or []

    samplesheet = read_samplesheet(ds.params.get("input"))
    check_samplesheet(samplesheet, bool(annotation_tools))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    recalibrate = ds.params.get("base_recalibration", True)
    known_sites = known_sites_params(
        genome_source,
        ds.params["igenomes_base"],
        recalibrate,
        ds.params.get("dbsnp"),
        ds.params.get("known_indels"),
    )
    if recalibrate and known_sites["skip_baserecalibration"]:
        ds.logger.info("No known variants or indels for this genome: base recalibration is skipped")
    set_params(ds, known_sites)
    set_params(ds, genome_params(
        genome_source,
        ds.params.get("star_index"),
        ds.params.get("fasta"),
        ds.params.get("annotation_file"),
    ))
    set_params(ds, annotation_params(genome_source, annotation_tools))
    ds.add_param("skip_variantfiltration", not ds.params.get("variant_filtration", True), overwrite=True)
    set_params(ds, filter_thresholds(ds.params))

    for helper in ["genome_source", "annotation_file", "annotation_tools", "base_recalibration", "variant_filtration"]:
        ds.remove_param(helper, force=True)
