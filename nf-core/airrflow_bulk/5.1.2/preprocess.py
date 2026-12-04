#!/usr/bin/env python3

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

# The SDK is imported in __main__, so test_preprocess.py runs without it
if TYPE_CHECKING:
    from cirro.helpers.preprocess_dataset import PreprocessDataset

# Upstream metadata columns that must hold a value; blanks become NA
NA_COLUMNS = ["tissue", "sex", "age", "biomaterial_provider",
              "intervention", "collection_time_point_relative", "cell_subset"]
COLUMN_ORDER = ["sample_id", "filename_R1", "filename_R2", "filename_I1", "subject_id", "species",
                "pcr_target_locus", "single_cell"] + NA_COLUMNS

# Kit presets copied from nf-core/airrflow 5.1.2 conf/<kit>.config. Their primer FASTAs are
# immcantation's protocols/ files, which Cirro hosts under airrflow_references_base.
PROTOCOLS = "protocols/"
KIT_PRESETS = {
    "nebnext_umi_bcr": {
        "cprimers": PROTOCOLS + "AbSeq/AbSeq_R1_Human_IG_Primers.fasta",
        "race_linker": PROTOCOLS + "AbSeq/AbSeq_R2_TS.fasta",
        "library_generation_method": "dt_5p_race_umi",
        "cprimer_position": "R1", "cprimer_start": 0,
        "umi_length": 17, "umi_position": "R2",
        "cluster_sets": False, "primer_r1_maxerror": 0.2, "primer_r2_maxerror": 0.5,
        "assemblepairs_sequential": True, "maskprimers_align": False,
        "align_cregion": True,
        "internal_cregion_sequences": PROTOCOLS + "AbSeq/AbSeq_Human_IG_InternalCRegion.fasta",
        "cregion_maxlen": 100, "cregion_maxerror": 0.3, "cregion_mask_mode": "tag",
    },
    "nebnext_umi_tcr": {
        "cprimers": PROTOCOLS + "AbSeq/AbSeq_R1_Human_TR_Primers.fasta",
        "race_linker": PROTOCOLS + "AbSeq/AbSeq_R2_TS.fasta",
        "library_generation_method": "dt_5p_race_umi",
        "cprimer_position": "R1", "cprimer_start": 0,
        "umi_length": 17, "umi_position": "R2",
        "cluster_sets": False, "primer_r1_maxerror": 0.2, "primer_r2_maxerror": 0.5,
        "assemblepairs_sequential": True, "maskprimers_align": False,
        "align_cregion": False,
        "cregion_maxlen": 100, "cregion_maxerror": 0.3, "cregion_mask_mode": "tag",
        "clonal_threshold": 0,
    },
}
_TAKARA = {
    "library_generation_method": "dt_5p_race_umi",
    "cprimer_position": "R1", "cprimer_start": 0, "vprimer_start": 0,
    "umi_length": 12, "umi_position": "R2",
    "cluster_sets": False, "maskprimers_align_race": True,
    "primer_r1_mask_mode": "cut", "primer_r2_mask_mode": "cut",
    "primer_maxlen": 70, "primer_r1_maxerror": 0.2,
    "assemblepairs_sequential": True, "primer_consensus": 0.6,
}
_IG_PRIMERS = {"cprimers": PROTOCOLS + "Universal/Human_IG_CRegion_RC.fasta"}
_TR_PRIMERS = {"cprimers": PROTOCOLS + "Universal/Human_TR_CRegion_RC.fasta", "clonal_threshold": 0}
KIT_PRESETS["takara_smarter_umi_bcr"] = {**_TAKARA, **_IG_PRIMERS, "primer_r2_extract_len": 9}
KIT_PRESETS["takara_smarter_umi_tcr"] = {**_TAKARA, **_TR_PRIMERS, "primer_r2_extract_len": 9}
KIT_PRESETS["takara_smartseq_umi_bcr"] = {**_TAKARA, **_IG_PRIMERS, "primer_r2_extract_len": 7}
KIT_PRESETS["takara_smartseq_umi_tcr"] = {**_TAKARA, **_TR_PRIMERS, "primer_r2_extract_len": 7}

# Form fields shown only for the custom kit
CUSTOM_FIELDS = ["library_generation_method", "cprimers", "vprimers", "race_linker",
                 "internal_cregion_sequences", "cprimer_position", "cprimer_start", "vprimer_start",
                 "umi_position", "umi_length", "umi_start"]
FILE_FIELDS = {"cprimers", "vprimers", "race_linker", "internal_cregion_sequences"}

GERMLINE_BUNDLE = {
    "reference_fasta": "germlines/imgtdb_base.zip",
    "reference_igblast": "germlines/igblast_base.zip",
}


def join_uri(base: str, path: str) -> str:
    return f"{base.rstrip('/')}/{path}"


def read_table(path) -> pd.DataFrame:
    """Read the TSV Cirro wrote from the form, keeping every value as text."""
    if not path:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def prepare_samplesheet(samplesheet: pd.DataFrame) -> tuple[pd.DataFrame, bool]:
    """Fill what the form leaves blank; return the samplesheet and whether I1 files are used."""

    if samplesheet.empty:
        raise ValueError("The samplesheet is empty: add at least one sample")
    for column in COLUMN_ORDER:
        if column not in samplesheet.columns:
            samplesheet = samplesheet.assign(**{column: ""})

    repeated = samplesheet.loc[samplesheet["sample_id"].duplicated(), "sample_id"]
    if not repeated.empty:
        raise ValueError(f"Each sample needs its own row; repeated: {sorted(set(repeated))}")
    for column in ["filename_R1", "filename_R2", "subject_id", "species", "pcr_target_locus"]:
        missing = samplesheet.loc[samplesheet[column] == "", "sample_id"]
        if not missing.empty:
            raise ValueError(f"{column} is blank for: {sorted(missing)}")

    # airrflow takes I1 files for every sample or for none
    has_index = samplesheet["filename_I1"] != ""
    if has_index.any() and not has_index.all():
        raise ValueError(f"Give an I1 FASTQ for every sample or for none; missing for: "
                         f"{sorted(samplesheet.loc[~has_index, 'sample_id'])}")

    filled = {column: samplesheet[column].replace("", "NA") for column in NA_COLUMNS}
    samplesheet = samplesheet.assign(single_cell="FALSE", **filled)
    if not has_index.any():
        samplesheet = samplesheet.drop(columns="filename_I1")
    return samplesheet[[c for c in COLUMN_ORDER if c in samplesheet.columns]], bool(has_index.any())


def protocol_params(kit: str, form: dict, references_base: str, species: set) -> dict:
    """Params for the chosen kit; None means remove the param."""

    if kit == "custom":
        if not form.get("cprimers"):
            raise ValueError("A custom protocol needs its C-region primers FASTA")
        method = form.get("library_generation_method")
        if method.endswith("_umi") and not form.get("umi_length"):
            raise ValueError(f"{method} needs the UMI length")
        params = {field: form.get(field) or None for field in FILE_FIELDS}
        if not method.endswith("_umi"):
            params.update(umi_length=None, umi_position=None, umi_start=None)
        if form.get("internal_cregion_sequences"):
            params["align_cregion"] = True
        return params

    if species - {"human"}:
        raise ValueError("Kit presets use human primers; use Custom primers for mouse samples")
    preset = dict(KIT_PRESETS[kit])
    for field in FILE_FIELDS & preset.keys():
        preset[field] = join_uri(references_base, preset[field])
    # Custom-only fields the preset does not set go back to the pipeline's defaults
    return {**{field: None for field in CUSTOM_FIELDS}, **preset}


def clonal_threshold(form_value: str, preset: dict):
    """'auto' or a number; a TCR preset's 0 applies unless a number was given."""
    if form_value in (None, "", "auto"):
        return preset.get("clonal_threshold", "auto")
    return float(form_value)


def germline_params(choice: str, references_base: str) -> dict:
    if choice in (None, "", "cirro"):
        return {"fetch_germlines": "none",
                **{key: join_uri(references_base, path) for key, path in GERMLINE_BUNDLE.items()}}
    return {"fetch_germlines": choice, "reference_fasta": None, "reference_igblast": None}


def set_params(ds: PreprocessDataset, params: dict):
    for key, value in params.items():
        if value is None:
            ds.remove_param(key, force=True)
        else:
            ds.add_param(key, value, overwrite=True)


if __name__ == "__main__":

    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()

    samplesheet, index_file = prepare_samplesheet(read_table(ds.params.get("input")))
    # Overwrite the file Cirro wrote to the dataset's config/ folder (mapped in process-input.json)
    samplesheet.to_csv(ds.params["input"], sep="\t", index=None)
    ds.add_param("index_file", index_file, overwrite=True)

    base = ds.params["airrflow_references_base"]
    kit = ds.params["kit"]
    params = protocol_params(kit, ds.params, base, set(samplesheet["species"]))
    preset = KIT_PRESETS.get(kit, {})
    params["clonal_threshold"] = clonal_threshold(ds.params.get("clonal_threshold"), preset)
    params.update(germline_params(ds.params.get("germline_reference"), base))
    set_params(ds, params)

    for helper in ["kit", "germline_reference", "airrflow_references_base"]:
        ds.remove_param(helper, force=True)
