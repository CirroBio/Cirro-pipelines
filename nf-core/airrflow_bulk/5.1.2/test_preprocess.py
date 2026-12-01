"""Offline tests for the nf-core/airrflow 5.1.2 bulk preprocess.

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
    spec = importlib.util.spec_from_file_location("airrflow_bulk_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = ("sample_id\tfilename_R1\tfilename_R2\tfilename_I1\tsubject_id\tspecies\tpcr_target_locus\t"
          "tissue\tsex\tage\tbiomaterial_provider\tintervention\tcollection_time_point_relative\tcell_subset\r\n")
BASE = "s3://refs/airrflow/2026-12/"


def samples(text):
    return preprocess.read_table(io.StringIO(HEADER + text))


def row(sample, i1="", subject="P1", species="human", locus="IG", tissue=""):
    return (f"{sample}\ts3://b/{sample}_R1.fastq.gz\ts3://b/{sample}_R2.fastq.gz\t{i1}\t{subject}\t"
            f"{species}\t{locus}\t{tissue}\t\t\t\t\t\t\r\n")


class PrepareSamplesheet(unittest.TestCase):

    def test_empty_fails_clearly(self):
        for table in (pd.DataFrame(), samples("")):
            with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
                preprocess.prepare_samplesheet(table)

    def test_blanks_become_na_and_single_cell_is_false(self):
        prepared, index_file = preprocess.prepare_samplesheet(samples(row("S1", tissue="blood") + row("02")))
        self.assertEqual(prepared["sample_id"].tolist(), ["S1", "02"])
        self.assertEqual(prepared["tissue"].tolist(), ["blood", "NA"])
        self.assertEqual(prepared["age"].tolist(), ["NA", "NA"])
        self.assertEqual(prepared["single_cell"].tolist(), ["FALSE", "FALSE"])
        self.assertFalse(index_file)
        self.assertNotIn("filename_I1", prepared.columns)

    def test_index_files_for_all_rows(self):
        prepared, index_file = preprocess.prepare_samplesheet(
            samples(row("S1", i1="s3://b/S1_I1.fastq.gz") + row("S2", i1="s3://b/S2_I1.fastq.gz")))
        self.assertTrue(index_file)
        self.assertEqual(prepared.columns.tolist()[:4], ["sample_id", "filename_R1", "filename_R2", "filename_I1"])

    def test_index_files_for_some_rows_fail(self):
        with self.assertRaisesRegex(ValueError, "every sample or for none"):
            preprocess.prepare_samplesheet(samples(row("S1", i1="s3://b/S1_I1.fastq.gz") + row("S2")))

    def test_repeated_sample_fails(self):
        with self.assertRaisesRegex(ValueError, "its own row"):
            preprocess.prepare_samplesheet(samples(row("S1") + row("S1")))

    def test_missing_required_value_fails(self):
        with self.assertRaisesRegex(ValueError, "subject_id is blank for: \\['S1'\\]"):
            preprocess.prepare_samplesheet(samples(row("S1", subject="")))

    def test_table_without_optional_columns(self):
        table = pd.DataFrame({"sample_id": ["S1"], "filename_R1": ["a"], "filename_R2": ["b"],
                              "subject_id": ["P"], "species": ["human"], "pcr_target_locus": ["TR"]})
        prepared, _ = preprocess.prepare_samplesheet(table)
        self.assertEqual(prepared.loc[0, "cell_subset"], "NA")


class ProtocolParams(unittest.TestCase):

    def test_preset_points_primers_at_the_base(self):
        params = preprocess.protocol_params("nebnext_umi_bcr", {}, BASE, {"human"})
        self.assertEqual(params["cprimers"], BASE + "protocols/AbSeq/AbSeq_R1_Human_IG_Primers.fasta")
        self.assertEqual(params["internal_cregion_sequences"],
                         BASE + "protocols/AbSeq/AbSeq_Human_IG_InternalCRegion.fasta")
        self.assertEqual(params["umi_length"], 17)
        self.assertIsNone(params["vprimers"])
        self.assertIsNone(params["umi_start"])

    def test_every_preset_uses_only_hosted_primer_files(self):
        for kit in preprocess.KIT_PRESETS:
            params = preprocess.protocol_params(kit, {}, BASE, {"human"})
            for field in preprocess.FILE_FIELDS:
                if params[field] is not None:
                    self.assertTrue(params[field].startswith(BASE + "protocols/"), (kit, field))

    def test_preset_refuses_mouse(self):
        with self.assertRaisesRegex(ValueError, "human primers"):
            preprocess.protocol_params("takara_smarter_umi_tcr", {}, BASE, {"human", "mouse"})

    def test_custom_keeps_form_values_and_drops_blank_files(self):
        form = {"library_generation_method": "specific_pcr_umi", "cprimers": "s3://b/C.fasta",
                "vprimers": "s3://b/V.fasta", "race_linker": "", "umi_length": 8}
        params = preprocess.protocol_params("custom", form, BASE, {"mouse"})
        self.assertEqual(params["cprimers"], "s3://b/C.fasta")
        self.assertIsNone(params["race_linker"])
        self.assertNotIn("umi_length", params)
        self.assertNotIn("align_cregion", params)

    def test_custom_without_umis_drops_umi_settings(self):
        form = {"library_generation_method": "specific_pcr", "cprimers": "s3://b/C.fasta", "umi_length": 0}
        params = preprocess.protocol_params("custom", form, BASE, {"human"})
        self.assertIsNone(params["umi_length"])
        self.assertIsNone(params["umi_position"])

    def test_custom_needs_primers_and_umi_length(self):
        with self.assertRaisesRegex(ValueError, "C-region primers"):
            preprocess.protocol_params("custom", {"library_generation_method": "dt_5p_race"}, BASE, {"human"})
        with self.assertRaisesRegex(ValueError, "needs the UMI length"):
            preprocess.protocol_params(
                "custom", {"library_generation_method": "dt_5p_race_umi", "cprimers": "s3://b/C.fasta",
                           "umi_length": 0}, BASE, {"human"})

    def test_custom_cregion_turns_on_alignment(self):
        form = {"library_generation_method": "dt_5p_race", "cprimers": "s3://b/C.fasta",
                "internal_cregion_sequences": "s3://b/I.fasta"}
        self.assertTrue(preprocess.protocol_params("custom", form, BASE, {"human"})["align_cregion"])


class ClonalThreshold(unittest.TestCase):

    def test_auto_takes_the_preset_value(self):
        self.assertEqual(preprocess.clonal_threshold("auto", {"clonal_threshold": 0}), 0)
        self.assertEqual(preprocess.clonal_threshold("auto", {}), "auto")
        self.assertEqual(preprocess.clonal_threshold(None, {}), "auto")

    def test_number_wins(self):
        self.assertEqual(preprocess.clonal_threshold("0.12", {"clonal_threshold": 0}), 0.12)


class GermlineParams(unittest.TestCase):

    def test_hosted_bundle(self):
        params = preprocess.germline_params("cirro", BASE)
        self.assertEqual(params["fetch_germlines"], "none")
        self.assertEqual(params["reference_fasta"], BASE + "germlines/imgtdb_base.zip")
        self.assertEqual(params["reference_igblast"], BASE + "germlines/igblast_base.zip")

    def test_fetch_at_run_time(self):
        params = preprocess.germline_params("airrc-imgt", BASE)
        self.assertEqual(params["fetch_germlines"], "airrc-imgt")
        self.assertIsNone(params["reference_fasta"])


if __name__ == "__main__":
    unittest.main()
