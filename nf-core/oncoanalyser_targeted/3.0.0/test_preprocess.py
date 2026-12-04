"""Offline tests for the nf-core/oncoanalyser 3.0.0 preprocess (shared by the wgts and targeted processes).

preprocess.py imports the Cirro SDK only when it runs, so this is a plain
`python test_preprocess.py` that needs pandas and nothing else.
"""
import importlib.util
import io
import unittest
from pathlib import Path

import pandas as pd


def _load_preprocess():
    path = Path(__file__).with_name("preprocess.py")
    spec = importlib.util.spec_from_file_location("oncoanalyser_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "group_id,subject_id,sample_id,sample_type,sequence_type,filetype,info,filepath,filepath_2\r\n"
BASE = "s3://refs/oncoanalyser/3.0.0/"
D = "s3://b/datasets/d1/data"


def table(text):
    return preprocess.read_table(io.StringIO(HEADER + text))


def prepare(text, mode="wgts"):
    return preprocess.prepare_samplesheet(table(text), mode)


TN_FASTQ = (
    f"P1,,P1-T,tumor,dna,fastq,,{D}/T_R1.fastq.gz,{D}/T_R2.fastq.gz\r\n"
    f"P1,,P1-N,normal,dna,fastq,,{D}/N_R1.fastq.gz,{D}/N_R2.fastq.gz\r\n"
)


class ReadTable(unittest.TestCase):

    def test_missing_or_empty_reads_as_empty(self):
        for path in (None, "", io.StringIO("")):
            self.assertTrue(preprocess.read_table(path).empty)

    def test_values_stay_text(self):
        self.assertEqual(table(f"01,,01,tumor,dna,bam,,{D}/t.bam,\r\n")["group_id"].tolist(), ["01"])


class PrepareSamplesheet(unittest.TestCase):

    def test_empty_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
            preprocess.prepare_samplesheet(pd.DataFrame(), "wgts")

    def test_fastq_pairs_join_and_get_library_and_lane(self):
        sheet = prepare(TN_FASTQ)
        self.assertEqual(sheet.columns.tolist(), preprocess.SAMPLESHEET_COLUMNS)
        self.assertEqual(sheet.loc[0, "filepath"], f"{D}/T_R1.fastq.gz;{D}/T_R2.fastq.gz")
        self.assertEqual(sheet["info"].tolist(), ["library_id:P1-T;lane:001", "library_id:P1-N;lane:001"])
        self.assertEqual(sheet["subject_id"].tolist(), ["P1", "P1"])

    def test_lanes_are_numbered_around_given_ones(self):
        sheet = prepare(
            f"P1,S1,P1-T,tumor,dna,fastq,lane:001,{D}/a_R1.fq.gz,{D}/a_R2.fq.gz\r\n"
            f"P1,S1,P1-T,tumor,dna,fastq,,{D}/b_R1.fq.gz,{D}/b_R2.fq.gz\r\n"
            f"P1,S1,P1-T,tumor,dna,fastq,library_id:L2,{D}/c_R1.fq.gz,{D}/c_R2.fq.gz\r\n"
        )
        self.assertEqual(sheet["info"].tolist(), [
            "lane:001;library_id:P1-T", "library_id:P1-T;lane:002", "library_id:L2;lane:001",
        ])
        self.assertEqual(sheet["subject_id"].tolist(), ["S1"] * 3)

    def test_imported_r1_r2_in_one_cell(self):
        sheet = prepare(f"P1,,P1-T,tumor,rna,fastq,,{D}/a_R1.fq.gz;{D}/a_R2.fq.gz,\r\n")
        self.assertEqual(sheet.loc[0, "filepath"], f"{D}/a_R1.fq.gz;{D}/a_R2.fq.gz")

    def test_fastq_needs_r2_and_others_must_not_have_it(self):
        with self.assertRaisesRegex(ValueError, "needs both R1 and R2"):
            prepare(f"P1,,P1-T,tumor,dna,fastq,,{D}/a_R1.fq.gz,\r\n")
        with self.assertRaisesRegex(ValueError, "only for fastq rows"):
            prepare(f"P1,,P1-T,tumor,dna,bam,,{D}/t.bam,{D}/x.fq.gz\r\n")

    def test_folders_lose_their_slash_and_info_is_kept(self):
        sheet = prepare(
            f"P1,,P1-T,tumor,dna,redux_dir,cancer_type:Skin,{D}/P1/alignments/dna/\r\n"
            f"P1,,P1-T,tumor,dna,purple_dir,,{D}/P1/purple/\r\n"
        )
        self.assertEqual(sheet["filepath"].tolist(), [f"{D}/P1/alignments/dna", f"{D}/P1/purple"])
        self.assertEqual(sheet.loc[0, "info"], "cancer_type:Skin")

    def test_upper_case_types_are_accepted(self):
        sheet = prepare(f"P1,,P1-T,TUMOR,DNA,BAM,,{D}/t.bam,\r\n")
        self.assertEqual(sheet.loc[0, ["sample_type", "sequence_type", "filetype"]].tolist(), ["tumor", "dna", "bam"])

    def test_combination_outside_constants_input_fails(self):
        with self.assertRaisesRegex(ValueError, "purple_dir row is not read for normal dna"):
            prepare(f"P1,,P1-T,tumor,dna,bam,,{D}/t.bam,\r\nP1,,P1-N,normal,dna,purple_dir,,{D}/purple/,\r\n")
        with self.assertRaisesRegex(ValueError, "not read for tumor rna"):
            prepare(f"P1,,P1-T,tumor,rna,redux_dir,,{D}/r/,\r\n")

    def test_targeted_drops_wgts_only_inputs_and_donors(self):
        with self.assertRaisesRegex(ValueError, "targeted mode does not read file type 'cuppa_dir'"):
            prepare(f"P1,,P1-T,tumor,dna,cuppa_dir,,{D}/cuppa/,\r\n", "targeted")
        with self.assertRaisesRegex(ValueError, "not read for donor dna"):
            prepare(f"P1,,P1-T,tumor,dna,bam,,{D}/t.bam,\r\nP1,,P1-D,donor,dna,bam,,{D}/d.bam,\r\n", "targeted")
        prepare(f"P1,,P1-T,tumor,dna,cuppa_dir,,{D}/cuppa/,\r\nP1,,P1-T,tumor,dna,bam,,{D}/t.bam,\r\n")

    def test_info_rules(self):
        with self.assertRaisesRegex(ValueError, "unknown info field 'libary_id'"):
            prepare(f"P1,,P1-T,tumor,dna,bam,libary_id:x,{D}/t.bam,\r\n")
        with self.assertRaisesRegex(ValueError, "'lane' needs a value"):
            prepare(f"P1,,P1-T,tumor,dna,fastq,lane:,{D}/a.fq.gz,{D}/b.fq.gz\r\n")
        with self.assertRaisesRegex(ValueError, "purity estimate"):
            prepare(f"P1,,P1-L,tumor,dna,bam,longitudinal_sample,{D}/t.bam,\r\n")
        with self.assertRaisesRegex(ValueError, "read_group_overrides is only for fastq"):
            prepare(f"P1,,P1-T,tumor,dna,bam,read_group_overrides:PL=x,{D}/t.bam,\r\n")
        sheet = prepare(f"P1,,P1-T,tumor,dna,bam_redux,generate_redux_tsvs_only,{D}/t.redux.bam,\r\n")
        self.assertEqual(sheet.loc[0, "info"], "generate_redux_tsvs_only")


class GroupRules(unittest.TestCase):

    def test_subject_must_match_within_group(self):
        with self.assertRaisesRegex(ValueError, "same subject"):
            prepare(f"P1,S1,P1-T,tumor,dna,bam,,{D}/t.bam,\r\nP1,S2,P1-N,normal,dna,bam,,{D}/n.bam,\r\n")

    def test_one_sample_per_type(self):
        with self.assertRaisesRegex(ValueError, "one tumor dna sample per group"):
            prepare(f"P1,,T1,tumor,dna,bam,,{D}/t1.bam,\r\nP1,,T2,tumor,dna,bam,,{D}/t2.bam,\r\n")

    def test_repeated_file_type_and_lane(self):
        with self.assertRaisesRegex(ValueError, "more than one bam row"):
            prepare(f"P1,,T,tumor,dna,bam,,{D}/t1.bam,\r\nP1,,T,tumor,dna,bam,,{D}/t2.bam,\r\n")
        with self.assertRaisesRegex(ValueError, "repeat a library and lane"):
            prepare(
                f"P1,,T,tumor,dna,fastq,lane:1,{D}/a1.fq.gz,{D}/a2.fq.gz\r\n"
                f"P1,,T,tumor,dna,fastq,lane:1,{D}/b1.fq.gz,{D}/b2.fq.gz\r\n"
            )

    def test_redux_folder_or_alignment(self):
        with self.assertRaisesRegex(ValueError, "not both"):
            prepare(f"P1,,T,tumor,dna,redux_dir,,{D}/r/,\r\nP1,,T,tumor,dna,bam_redux,,{D}/r/T.redux.bam,\r\n")

    def test_samples_need_reads(self):
        with self.assertRaisesRegex(ValueError, "tumor dna needs reads"):
            prepare(f"P1,,T,tumor,dna,purple_dir,,{D}/purple/,\r\n")
        # tumor_normal outputs carry no sample of their own
        prepare(f"P1,,T,tumor,dna,bam,,{D}/t.bam,\r\nP1,,T,tumor_normal,dna,esvee_dir,,{D}/esvee/,\r\n")

    def test_sample_combinations(self):
        with self.assertRaisesRegex(ValueError, "donor sample needs a normal"):
            prepare(f"P1,,T,tumor,dna,bam,,{D}/t.bam,\r\nP1,,D,donor,dna,bam,,{D}/d.bam,\r\n")
        with self.assertRaisesRegex(ValueError, "germline-only"):
            prepare(f"P1,,N,normal,dna,bam,,{D}/n.bam,\r\n")
        prepare(f"P1,,R,tumor,rna,bam,,{D}/r.bam,\r\n")
        with self.assertRaisesRegex(ValueError, "RNA alone"):
            prepare(f"P1,,R,tumor,rna,bam,,{D}/r.bam,\r\n", "targeted")

    def test_sample_names_differ_across_types(self):
        with self.assertRaisesRegex(ValueError, "need different names"):
            prepare(f"P1,,X,tumor,dna,bam,,{D}/t.bam,\r\nP1,,X,tumor,rna,bam,,{D}/r.bam,\r\n")

    def test_groups_are_checked_separately(self):
        sheet = prepare(TN_FASTQ + f"P2,,P2-R,tumor,rna,bam,,{D}/r.bam,\r\n")
        self.assertEqual(sheet["group_id"].tolist(), ["P1", "P1", "P2"])


class ReferenceParams(unittest.TestCase):

    def test_grch38_layout(self):
        params = preprocess.reference_params(BASE, "GRCh38_hmf")
        fasta = "s3://refs/oncoanalyser/3.0.0/GRCh38_hmf/GRCh38_masked_exclusions_alts_hlas.fasta"
        self.assertEqual(params["genome"], "GRCh38_hmf")
        self.assertEqual(params["ref_data_genome_fasta"], fasta)
        self.assertEqual(params["ref_data_genome_img"], fasta + ".img")
        self.assertEqual(params["ref_data_genome_star_index"], "s3://refs/oncoanalyser/3.0.0/GRCh38_hmf/star_index/")
        self.assertEqual(params["ref_data_hmf_data_path"], "s3://refs/oncoanalyser/3.0.0/GRCh38_hmf/hmf_pipeline_resources/")
        # None of these may stay a tarball, or oncoanalyser extracts it on every run
        self.assertFalse(any(value.endswith("tar.gz") for value in params.values()))

    def test_grch37_fasta(self):
        params = preprocess.reference_params(BASE, "GRCh37_hmf")
        self.assertTrue(params["ref_data_genome_fai"].endswith("/GRCh37_hmf/Homo_sapiens.GRCh37.GATK.illumina.fasta.fai"))


TSO500_NAMES_38 = [
    "cobalt_normalisation.mine.38.tsv", "driver_genes.mine.38.tsv", "panel_definition.mine.38.bed.gz",
    "pon_artefacts.mine.38.tsv.gz", "read_93_exp_counts.38.csv", "read_93_exp_gc_ratios.38.csv",
    "tpm_normalisation.mine.38.csv", "notes.txt",
]


class PanelParams(unittest.TestCase):

    def test_tso500_uses_grch37_and_shared_resources(self):
        self.assertEqual(preprocess.panel_genome("tso500", "GRCh38_hmf"), "GRCh37_hmf")
        params = preprocess.panel_params("tso500", "GRCh37_hmf", BASE, None, [], None)
        self.assertEqual(params["ref_data_panel_data_path"], "s3://refs/oncoanalyser/3.0.0/GRCh37_hmf/panel_resources/tso500/")
        self.assertNotIn("panel_data_paths", params)

    def test_custom_needs_genome_and_folder(self):
        with self.assertRaisesRegex(ValueError, "Choose the genome"):
            preprocess.panel_genome("custom", None)
        with self.assertRaisesRegex(ValueError, "Pick the folder"):
            preprocess.panel_params("custom", "GRCh38_hmf", BASE, None, [], None)

    def test_custom_files_fill_panel_data_paths(self):
        params = preprocess.panel_params("custom", "GRCh38_hmf", BASE, f"{D}/panel/", TSO500_NAMES_38, "twist")
        self.assertTrue(params["force_panel"])
        self.assertEqual(params["panel"], "custom")
        self.assertEqual(params["ref_data_panel_data_path"], f"{D}/panel/")
        self.assertEqual(params["umi_type"], "twist")
        self.assertEqual(params["panel_data_paths"], {"custom": {"38": {
            "driver_gene_panel": "driver_genes.mine.38.tsv",
            "pon_artefacts": "pon_artefacts.mine.38.tsv.gz",
            "target_regions_bed": "panel_definition.mine.38.bed.gz",
            "target_regions_normalisation": "cobalt_normalisation.mine.38.tsv",
            "msi_model_error_rates": [],
            "isofox_tpm_norm": "tpm_normalisation.mine.38.csv",
            "isofox_counts": "read_93_exp_counts.38.csv",
            "isofox_gc_ratios": "read_93_exp_gc_ratios.38.csv",
            "known_umis": [],
        }}})

    def test_panel_resource_creation_names_match(self):
        paths = preprocess.match_panel_files([
            "DriverGenePanel.38.tsv", "target_regions_definition.38.bed.gz",
            "cobalt.region_normalisation.38.tsv", "pave.somatic_artefacts.38.tsv",
            "isofox.gene_normalisation.38.csv",
        ], "GRCh38_hmf")
        self.assertEqual(paths["target_regions_normalisation"], "cobalt.region_normalisation.38.tsv")
        self.assertEqual(paths["pon_artefacts"], "pave.somatic_artefacts.38.tsv")
        self.assertEqual(paths["isofox_tpm_norm"], "isofox.gene_normalisation.38.csv")
        self.assertEqual(paths["isofox_counts"], [])

    def test_bad_panel_folders(self):
        with self.assertRaisesRegex(ValueError, "no file for pon_artefacts"):
            preprocess.match_panel_files(["driver_genes.38.tsv", "p.38.bed", "cobalt_normalisation.38.tsv"], "GRCh38_hmf")
        with self.assertRaisesRegex(ValueError, "More than one file .* target_regions_bed"):
            preprocess.match_panel_files(TSO500_NAMES_38 + ["other.bed"], "GRCh38_hmf")
        with self.assertRaisesRegex(ValueError, "look like GRCh37"):
            preprocess.match_panel_files(TSO500_NAMES_38 + ["driver_genes.tso500.37.tsv"], "GRCh38_hmf")

    def test_msk_needs_known_umis_and_none_drops_umi_type(self):
        with self.assertRaisesRegex(ValueError, "known_umis"):
            preprocess.panel_params("custom", "GRCh38_hmf", BASE, f"{D}/panel", TSO500_NAMES_38, "msk")
        params = preprocess.panel_params(
            "custom", "GRCh38_hmf", BASE, f"{D}/panel", TSO500_NAMES_38 + ["known_umis.38.tsv"], "msk")
        self.assertEqual(params["panel_data_paths"]["custom"]["38"]["known_umis"], "known_umis.38.tsv")
        params = preprocess.panel_params("custom", "GRCh38_hmf", BASE, f"{D}/panel", TSO500_NAMES_38, "none")
        self.assertIsNone(params["umi_type"])


if __name__ == "__main__":
    unittest.main()
