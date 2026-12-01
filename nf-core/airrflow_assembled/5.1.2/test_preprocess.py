"""Offline tests for the nf-core/airrflow 5.1.2 assembled-input preprocess.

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
    spec = importlib.util.spec_from_file_location("airrflow_assembled_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = ("sample_id\tfilename\tsubject_id\tspecies\tpcr_target_locus\tsingle_cell\t"
          "tissue\tsex\tage\tbiomaterial_provider\tintervention\tcollection_time_point_relative\tcell_subset\r\n")
BASE = "s3://refs/airrflow/2026-12/"


def samples(text):
    return preprocess.read_table(io.StringIO(HEADER + text))


def row(sample, filename=None, subject="P1", single_cell="", sex=""):
    filename = filename or f"s3://b/{sample}/outs/airr_rearrangement.tsv"
    return f"{sample}\t{filename}\t{subject}\thuman\tIG\t{single_cell}\t\t{sex}\t\t\t\t\t\r\n"


class PrepareSamplesheet(unittest.TestCase):

    def test_empty_fails_clearly(self):
        for table in (pd.DataFrame(), samples("")):
            with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
                preprocess.prepare_samplesheet(table)

    def test_blanks_are_filled(self):
        prepared = preprocess.prepare_samplesheet(samples(
            row("01", sex="female") + row("bulk", filename="s3://b/bulk.fasta", single_cell="FALSE")))
        self.assertEqual(prepared["sample_id"].tolist(), ["01", "bulk"])
        self.assertEqual(prepared["single_cell"].tolist(), ["TRUE", "FALSE"])
        self.assertEqual(prepared["sex"].tolist(), ["female", "NA"])
        self.assertEqual(prepared["biomaterial_provider"].tolist(), ["NA", "NA"])
        self.assertEqual(prepared.columns.tolist(), preprocess.COLUMN_ORDER)

    def test_table_without_optional_columns(self):
        table = pd.DataFrame({"sample_id": ["S1"], "filename": ["s3://b/a.tsv"], "subject_id": ["P"],
                              "species": ["mouse"], "pcr_target_locus": ["TR"]})
        prepared = preprocess.prepare_samplesheet(table)
        self.assertEqual(prepared.loc[0, "single_cell"], "TRUE")
        self.assertEqual(prepared.loc[0, "age"], "NA")

    def test_repeated_sample_fails(self):
        with self.assertRaisesRegex(ValueError, "its own row"):
            preprocess.prepare_samplesheet(samples(row("S1") + row("S1")))

    def test_missing_required_value_fails(self):
        with self.assertRaisesRegex(ValueError, "subject_id is blank for: \\['S1'\\]"):
            preprocess.prepare_samplesheet(samples(row("S1", subject="")))


class Params(unittest.TestCase):

    def test_clonal_threshold(self):
        self.assertEqual(preprocess.clonal_threshold("auto"), "auto")
        self.assertEqual(preprocess.clonal_threshold(None), "auto")
        self.assertEqual(preprocess.clonal_threshold("0"), 0.0)

    def test_hosted_germline_bundle(self):
        params = preprocess.germline_params("cirro", BASE)
        self.assertEqual(params["fetch_germlines"], "none")
        self.assertEqual(params["reference_igblast"], BASE + "germlines/igblast_base.zip")

    def test_fetch_at_run_time(self):
        params = preprocess.germline_params("imgt", BASE)
        self.assertEqual(params, {"fetch_germlines": "imgt", "reference_fasta": None, "reference_igblast": None})


if __name__ == "__main__":
    unittest.main()
