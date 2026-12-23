#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

SAMPLESHEET_COLUMNS = [
    "sample", "lane", "fastq_1", "fastq_2", "bam", "bai", "cram", "crai",
    "sex", "phenotype", "paternal_id", "maternal_id", "case_id",
]
# Written even when empty: the pedigree columns raredisease always reads
KEPT_COLUMNS = {"sample", "sex", "phenotype", "paternal_id", "maternal_id", "case_id"}
READ_COLUMNS = ["fastq_1", "bam", "cram"]
PER_SAMPLE_COLUMNS = ["sex", "phenotype", "paternal_id", "maternal_id"]
NO_PARENT = "0"
UNKNOWN_SEX = "0"
KNOWN_SEXES = ["1", "2"]

# The shared set under raredisease_references_base, laid out by the staging jobs
# (pipelines/raredisease/stage_*.sh in the nf-core expansion notes)
REFERENCE_PATHS = {
    "bwa": "bwa/",
    "bwamem2": "bwamem2/",
    "hisat2": "hisat2/",
    "vep_cache": "vep_cache/",
    "gnomad_af": "gnomad/grch38_gnomad_genomes_-r4.1-_af.tab.gz",
    "gnomad_af_idx": "gnomad/grch38_gnomad_genomes_-r4.1-_af.tab.gz.tbi",
    "intervals_wgs": "intervals/chr1-chr22chrXchrYchrM_grch38.interval_list",
    "intervals_y": "intervals/chrY_grch38.interval_list",
    "variant_catalog": "repeats/variant_catalog_hg38.json",
    "score_config_snv": "rank_models/grch38_rank_model_snv_-v0.4-.minimal_trimmed.ini",
    "score_config_mt": "rank_models/grch38_rank_model_snv_-v0.4-.minimal_trimmed.ini",
    "score_config_sv": "rank_models/grch38_sv_rank_model_-v0.2-.ini",
    "par_bed": "regions/GRCh38_PAR.bed",
    "contamination_sites": "regions/small_exac_common_3.hg38.vcf.gz",
    "contamination_sites_tbi": "regions/small_exac_common_3.hg38.vcf.gz.tbi",
    "sv_call_region": "regions/grch38_manta_call_regions_-1.0-.bed.gz",
    "sv_call_region_tbi": "regions/grch38_manta_call_regions_-1.0-.bed.gz.tbi",
    "vcf2cytosure_blacklist": "regions/grch38_cytosure_exclusionlist_-1.0-.bed",
}
GNOMAD_VCF = "gnomad/grch38_gnomad_genomes_-r4.1-_af_grpmax.vcf.gz"
HAPLOGROUP_VCF = "vcfanno/grch38_genbank_haplogroup_-2015-08-01-.vcf.gz"
GNOMAD_MT_VCF = "vcfanno/grch38_gnomad_genomes_mt_-r3.1-.vcf.gz"
GNOMAD_SV_VCF = "svdb/grch38_gnomad.v4.1.sv.sites.no_cnv.vcf.gz"
PLUGIN_TABLES = ["vep_plugin_files/LoFtool_scores.txt", "vep_plugin_files/pLI_values.txt"]
# Header-only placeholders: the VEP configs load the SpliceAI plugin unconditionally
SPLICEAI_PLACEHOLDERS = {
    "spliceai_snv": "vep_plugin_files/spliceai_snv.vcf.gz",
    "spliceai_indel": "vep_plugin_files/spliceai_indel.vcf.gz",
}
MOBILE_ELEMENTS = {"ALU": "alu", "HERV": "herv", "L1": "l1", "SVA": "sva"}

# vcfanno matches these by file name among the files vcfanno_resources stages
VCFANNO_TOML = f"""title = "Vcfanno configuration file"

[[annotation]]
file="{GNOMAD_VCF.rsplit("/", 1)[1]}"
fields = ["AF", "AF_grpmax"]
ops=["self", "self"]
names=["GNOMADAF", "GNOMADAF_grpmax"]

[[annotation]]
file="{HAPLOGROUP_VCF.rsplit("/", 1)[1]}"
fields = ["MTAF"]
ops=["self"]
names=["MTAF"]
skip_normalize = true

[[annotation]]
file="{GNOMAD_MT_VCF.rsplit("/", 1)[1]}"
fields = ["AF_hom", "AF_het", "mitotip_score", "mitotip_trna_prediction"]
ops=["self", "self", "self", "self"]
names=["GNOMAD_MTAF_hom", "GNOMAD_MTAF_het", "mitotip_score", "mitotip_trna_prediction"]
"""

# No public GRCh38 source for gCNV and Gens models or for SweGen mobile-element frequencies
ALWAYS_SKIPPED_TOOLS = ["germlinecnvcaller", "gens"]
ALWAYS_SKIPPED_SUBWORKFLOWS = ["me_annotation"]
# Form fields that are not raredisease params
HELPER_PARAMS = ["raredisease_references_base", "spliceai_snv", "spliceai_indel"]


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


def as_list(value) -> list:
    """A checkbox field arrives as a list; a copied run's params may hold a comma-joined string."""
    if not value:
        return []
    if isinstance(value, str):
        return [item for item in value.split(",") if item]
    return list(value)


def prepare_samplesheet(table: pd.DataFrame) -> pd.DataFrame:
    """Check the form's table against raredisease's input rules and write its samplesheet."""

    if table.empty:
        raise ValueError("The samples table is empty: add at least one row")
    table = table.reindex(columns=SAMPLESHEET_COLUMNS, fill_value="").reset_index(drop=True)
    table = table.apply(lambda column: column.str.strip())

    for i, row in table.iterrows():
        where = f"Row {i + 1} ({row['sample']})"
        given = [column for column in READ_COLUMNS if row[column]]
        if len(given) != 1:
            raise ValueError(f"{where}: give exactly one of a FASTQ pair, a BAM or a CRAM")
        for reads, index in [("bam", "bai"), ("cram", "crai")]:
            if row[reads] and not row[index]:
                raise ValueError(f"{where}: a {reads.upper()} needs its index ({index})")
            if row[index] and not row[reads]:
                raise ValueError(f"{where}: {index} is only for {reads.upper()} rows")
        for column in ["fastq_2", "lane"]:
            if row[column] and not row["fastq_1"]:
                raise ValueError(f"{where}: {column} is only for FASTQ rows")

    for column in ["paternal_id", "maternal_id"]:
        table[column] = table[column].replace("", NO_PARENT)
    table["sex"] = table["sex"].replace("", UNKNOWN_SEX)

    _check_samples(table)
    table = _number_lanes(table)
    unused = [column for column in SAMPLESHEET_COLUMNS if column not in KEPT_COLUMNS and not table[column].any()]
    return table.drop(columns=unused)


def _check_samples(table: pd.DataFrame):
    """One case per run; one sex, phenotype and parents per sample; parents are in the table."""

    cases = list(dict.fromkeys(table["case_id"]))
    if len(cases) > 1:
        raise ValueError(f"The table has several cases ({', '.join(cases)}): start a separate run for each")

    for sample, rows in table.groupby("sample", sort=False):
        for column in PER_SAMPLE_COLUMNS:
            values = sorted(set(rows[column]))
            if len(values) > 1:
                raise ValueError(f"Sample {sample}: rows disagree on {column} ({', '.join(values)})")

    samples = table.drop_duplicates("sample").set_index("sample")
    for sample, row in samples.iterrows():
        for column in ["paternal_id", "maternal_id"]:
            parent = row[column]
            if parent == NO_PARENT:
                continue
            if parent == sample:
                raise ValueError(f"Sample {sample}: {column} names the sample itself")
            if parent not in samples.index:
                raise ValueError(f"Sample {sample}: {column} '{parent}' is not a sample in the table")


def _number_lanes(table: pd.DataFrame) -> pd.DataFrame:
    """Give FASTQ rows without a lane 1, 2, ... within their sample, skipping lanes in use.

    raredisease names read groups <file>_<lane>, and a sample's pairs need different lanes.
    """
    table = table.copy()
    fastq = table["fastq_1"] != ""
    for sample, rows in table[fastq].groupby("sample", sort=False):
        lanes = [lane for lane in rows["lane"] if lane]
        if len(lanes) != len(set(lanes)):
            raise ValueError(f"Sample {sample}: two FASTQ pairs have the same lane")
        used = set(lanes)
        n = 1
        for i in rows.index[rows["lane"] == ""]:
            while str(n) in used:
                n += 1
            table.loc[i, "lane"] = str(n)
            used.add(str(n))
    return table


def reference_params(base: str) -> dict:
    return {param: join_uri(base, path) for param, path in REFERENCE_PATHS.items()}


def vcfanno_resources(base: str) -> str:
    files = [join_uri(base, path) for path in [GNOMAD_VCF, HAPLOGROUP_VCF, GNOMAD_MT_VCF]]
    return "".join(f"{uri}\n{uri}.tbi\n" for uri in files)


def vep_plugin_files(base: str, spliceai: dict) -> str:
    """raredisease's vep_plugin_files CSV; the user's SpliceAI files replace the placeholders."""

    given = [key for key in SPLICEAI_PLACEHOLDERS if spliceai.get(key)]
    if len(given) == 1:
        raise ValueError("Give both SpliceAI files (SNV and indel), or neither")
    files = [join_uri(base, path) for path in PLUGIN_TABLES]
    for key, placeholder in SPLICEAI_PLACEHOLDERS.items():
        vcf = spliceai[key] if given else join_uri(base, placeholder)
        files += [vcf, f"{vcf}.tbi"]
    return "vep_files\n" + "".join(f"{uri}\n" for uri in files)


def svdb_query_dbs(base: str) -> str:
    return (
        "filename,in_freq_info_key,in_allele_count_info_key,out_freq_info_key,out_allele_count_info_key\n"
        f"{join_uri(base, GNOMAD_SV_VCF)},AF,AC,gnomad_svAF,gnomad_svAC\n"
    )


def mobile_element_references(base: str) -> str:
    rows = [f"{kind}\t{join_uri(base, f'mobile_elements/grch38_{name}.bed')}\n" for kind, name in MOBILE_ELEMENTS.items()]
    return "type\tpath\n" + "".join(rows)


def sex_source(samplesheet: pd.DataFrame, skip_tools: list) -> str:
    """Use the table's sex, and ngs-bits' estimate for samples without one.

    raredisease rejects 'auto' when ngs-bits is skipped, even if every sample's sex is known.
    """
    if "ngsbits" not in skip_tools:
        return "auto"
    unknown = samplesheet.loc[~samplesheet["sex"].isin(KNOWN_SEXES), "sample"].unique()
    if len(unknown):
        raise ValueError(
            f"Sex is not Male or Female for {', '.join(unknown)}, and estimating it needs ngs-bits: "
            "fill in Sex, or untick ngs-bits under Skip Steps"
        )
    return "samplesheet"


def analysis_params(params: dict) -> dict:
    """Params that depend on the form's choices; None means remove the param."""

    analysis_type = params["analysis_type"]
    skip_tools = as_list(params.get("skip_tools"))
    if analysis_type == "wes" and not params.get("target_bed"):
        raise ValueError("Exome analysis needs a Target BED")

    skip_subworkflows = list(ALWAYS_SKIPPED_SUBWORKFLOWS)
    if not params.get("vep_filters"):
        skip_subworkflows.append("generate_clinical_set")

    cadd_resources = params.get("cadd_resources")
    cadd_prescored = params.get("cadd_prescored")
    if cadd_prescored and not cadd_resources:
        raise ValueError("CADD prescored files are used with the CADD annotation folder: pick that folder too")

    return {
        "skip_tools": ",".join(dict.fromkeys(skip_tools + ALWAYS_SKIPPED_TOOLS)),
        "skip_subworkflows": ",".join(skip_subworkflows),
        "target_bed": params.get("target_bed") if analysis_type != "mito" else None,
        "run_mt_for_wes": bool(params.get("run_mt_for_wes")) if analysis_type == "wes" else None,
        "vep_filters": params.get("vep_filters") or None,
        "cadd_resources": cadd_resources.rstrip("/") + "/" if cadd_resources else None,
        "cadd_prescored": cadd_prescored.rstrip("/") + "/" if cadd_prescored else None,
    }


def write_text(uri: str, text: str):
    import boto3

    bucket, _, key = uri.removeprefix("s3://").partition("/")
    boto3.client("s3").put_object(Bucket=bucket, Key=key, Body=text.encode())


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()
    base = ds.params["raredisease_references_base"]

    samplesheet = prepare_samplesheet(read_table(ds.params.get("input")))
    ds.add_param("sex_source", sex_source(samplesheet, as_list(ds.params.get("skip_tools"))))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], index=None)

    # Written to the dataset's config/ folder (mapped in process-input.json)
    write_text(ds.params["vcfanno_resources"], vcfanno_resources(base))
    write_text(ds.params["vcfanno_toml"], VCFANNO_TOML)
    write_text(ds.params["vep_plugin_files"], vep_plugin_files(base, ds.params))
    write_text(ds.params["svdb_query_dbs"], svdb_query_dbs(base))
    write_text(ds.params["mobile_element_references"], mobile_element_references(base))

    set_params(ds, reference_params(base))
    set_params(ds, analysis_params(ds.params))
    for helper in HELPER_PARAMS:
        ds.remove_param(helper, force=True)
