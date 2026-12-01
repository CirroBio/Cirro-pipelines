#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

# iGenomes keys offered in the form, with their miRBase species (from smrnaseq's igenomes.config)
GENOME_SPECIES = {
    "GRCh38": "hsa",
    "GRCh37": "hsa",
    "GRCm38": "mmu",
    "Rnor_6.0": "rno",
    "GRCz10": "dre",
    "BDGP6": "dme",
    "WBcel235": "cel",
    "TAIR10": "ath",
}

# miRBase files, relative to the smrnaseq_references_base mapped in process-input.json.
# smrnaseq's own defaults for mature, hairpin and (for hsa) the GFF are tiny nf-core test
# files, so every run must set all three. mirbase.org serves its species GFF3s wrapped in
# HTML, which mirtop cannot read, so only the cleaned, staged GFFs are used.
MIRBASE = "mirbase-23.1"
MIRBASE_GFF_SPECIES = set(GENOME_SPECIES.values())

# Adapter and clipping settings of smrnaseq's conf/protocol_*.config profiles
KITS = {
    "illumina": {"clip_r1": 0, "three_prime_clip_r1": 0, "three_prime_adapter": "TGGAATTCTCGGGTGCCAAGG"},
    "nextflex": {"clip_r1": 4, "three_prime_clip_r1": 4, "three_prime_adapter": "TGGAATTCTCGGGTGCCAAGG"},
    "qiaseq": {"clip_r1": 0, "three_prime_clip_r1": 0, "three_prime_adapter": "AACTGTAGGCACCATCAAT"},
    "cats": {"clip_r1": 3, "three_prime_clip_r1": 0, "three_prime_adapter": "AAAAAAAA"},
    "auto-detect": {"clip_r1": 0, "three_prime_clip_r1": 0, "three_prime_adapter": "auto-detect"},
}

CONTAMINATION_FILES = ["rrna", "trna", "cdna", "ncrna", "pirna", "other_contamination"]


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def read_samplesheet(path) -> pd.DataFrame:
    """Read the samplesheet filled out in the form, keeping every value as text."""

    if not path:
        raise ValueError("No samplesheet was provided: add at least one row of FASTQ files")
    try:
        samplesheet = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        samplesheet = pd.DataFrame()
    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one row of FASTQ files")
    return samplesheet


def reference_params(genome: str, fasta: str, species: str, bowtie_index: str) -> dict:
    """Genome params for the form's choice; None means remove the param."""

    if genome in GENOME_SPECIES:
        return {
            "genome": genome,
            "mirtrace_species": GENOME_SPECIES[genome],
            "fasta": None,
            "bowtie_index": None,
        }
    if genome != "custom":
        raise ValueError(f"Unknown genome: {genome!r}")
    if not fasta or not species:
        raise ValueError("A genome you provide needs its FASTA and miRBase species code")
    return {
        "genome": None,
        "mirtrace_species": species,
        "fasta": fasta,
        # The folder picker gives a trailing slash; the pipeline builds the index when absent
        "bowtie_index": bowtie_index.rstrip("/") if bowtie_index else None,
    }


def mirna_params(database: str, species: str, references_base: str, user_gff: str,
                 mirgenedb_files: dict, mirgenedb_species: str) -> dict:
    """miRNA database params; None means remove the param."""

    mirbase = join_uri(references_base, MIRBASE)
    if user_gff:
        gff = user_gff
    elif species in MIRBASE_GFF_SPECIES:
        gff = f"{mirbase}/{species}.gff3"
    else:
        raise ValueError(f"No shared miRBase GFF3 for species {species!r}: add the species' miRBase GFF3 to the genome")
    params = {
        "mature": f"{mirbase}/mature.fa",
        "hairpin": f"{mirbase}/hairpin.fa",
        "mirna_gtf": gff,
    }
    names = ["mirgenedb_mature", "mirgenedb_hairpin", "mirgenedb_gff"]
    if database != "mirgenedb":
        return {**params, "mirgenedb": None, "mirgenedb_species": None, **{name: None for name in names}}

    missing = [name for name in names if not mirgenedb_files.get(name)]
    if missing:
        raise ValueError(f"MirGeneDB needs its mature, precursor and GFF files; missing: {', '.join(missing)}")
    return {
        **params,
        "mirgenedb": True,
        "mirgenedb_species": mirgenedb_species or species.capitalize(),
        **{name: mirgenedb_files[name] for name in names},
    }


def kit_params(kit: str, adapter: str, clip_r1, three_prime_clip_r1) -> dict:
    """Adapter and clipping params; smrnaseq will not run without all three."""

    if kit in KITS:
        return dict(KITS[kit])
    if kit != "custom":
        raise ValueError(f"Unknown library kit: {kit!r}")
    if not adapter:
        raise ValueError("A custom library kit needs its 3' adapter sequence")
    return {
        "three_prime_adapter": adapter,
        "clip_r1": int(clip_r1 or 0),
        "three_prime_clip_r1": int(three_prime_clip_r1 or 0),
    }


def umi_params(with_umi: bool) -> dict:
    if with_umi:
        return {}
    return {name: None for name in ["umitools_extract_method", "umitools_bc_pattern", "umi_discard_read"]}


def contamination_params(filter_contamination: bool, files: dict) -> dict:
    if not filter_contamination:
        return {name: None for name in CONTAMINATION_FILES}
    if not any(files.get(name) for name in CONTAMINATION_FILES):
        raise ValueError("Contamination filtering needs at least one FASTA to filter against")
    return {name: None for name in CONTAMINATION_FILES if not files.get(name)}


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    samplesheet = read_samplesheet(ds.params.get("input"))
    columns = ["sample", "fastq_1"] + (["fastq_2"] if "fastq_2" in samplesheet.columns else [])
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet[columns].to_csv(ds.params["input"], index=None)

    reference = reference_params(
        ds.params.get("genome"),
        ds.params.get("fasta"),
        ds.params.get("mirtrace_species"),
        ds.params.get("bowtie_index"),
    )
    set_params(ds, reference)

    set_params(ds, mirna_params(
        ds.params.get("mirna_database"),
        reference["mirtrace_species"],
        ds.params["smrnaseq_references_base"],
        ds.params.get("mirna_gtf"),
        {name: ds.params.get(name) for name in ["mirgenedb_mature", "mirgenedb_hairpin", "mirgenedb_gff"]},
        ds.params.get("mirgenedb_species"),
    ))
    set_params(ds, kit_params(
        ds.params.get("kit"),
        ds.params.get("three_prime_adapter"),
        ds.params.get("clip_r1"),
        ds.params.get("three_prime_clip_r1"),
    ))
    set_params(ds, umi_params(ds.params.get("with_umi")))
    set_params(ds, contamination_params(
        ds.params.get("filter_contamination"),
        {name: ds.params.get(name) for name in CONTAMINATION_FILES},
    ))

    for helper in ["smrnaseq_references_base", "mirna_database", "kit"]:
        ds.remove_param(helper, force=True)
