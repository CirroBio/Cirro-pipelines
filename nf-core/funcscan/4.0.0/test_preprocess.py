"""Offline tests for the nf-core/funcscan 4.0.0 preprocess.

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
    spec = importlib.util.spec_from_file_location("funcscan_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "sample,fasta,protein,gbk,gff,gff_type\r\n"
BASE = "s3://refs/funcscan/2026-12/"


def table(text):
    return preprocess.read_samplesheet(io.StringIO(HEADER + text))


class ReadSamplesheet(unittest.TestCase):

    def test_missing_fails_clearly(self):
        for path in (None, ""):
            with self.assertRaisesRegex(ValueError, "No genomes were provided"):
                preprocess.read_samplesheet(path)

    def test_empty_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "table is empty"):
            preprocess.read_samplesheet(io.StringIO(""))
        with self.assertRaisesRegex(ValueError, "table is empty"):
            table("")

    def test_values_stay_text(self):
        samplesheet = table("01,s3://b/data/01.fa.gz,,,,\r\n")
        self.assertEqual(samplesheet["sample"].tolist(), ["01"])
        self.assertEqual(samplesheet["gbk"].tolist(), [""])


class CheckSamplesheet(unittest.TestCase):

    def test_contigs_only_passes_in_pipeline_order(self):
        checked = preprocess.check_samplesheet(pd.DataFrame({"fasta": ["a.fa"], "sample": ["A"]}))
        self.assertEqual(checked.columns.tolist(), preprocess.SAMPLESHEET_COLUMNS)
        self.assertEqual(checked.loc[0, "protein"], "")

    def test_full_annotation_passes(self):
        preprocess.check_samplesheet(table("A,a.fa,a.faa,a.gbk,a.gff,prodigal\r\n"))

    def test_protein_and_gbk_go_together(self):
        for row in ("A,a.fa,a.faa,,,\r\n", "A,a.fa,,a.gbk,,\r\n"):
            with self.assertRaisesRegex(ValueError, "together, or neither"):
                preprocess.check_samplesheet(table(row))

    def test_gff_needs_protein(self):
        with self.assertRaisesRegex(ValueError, "a GFF needs the protein FASTA"):
            preprocess.check_samplesheet(table("A,a.fa,,,a.gff,prodigal\r\n"))

    def test_gff_needs_type(self):
        with self.assertRaisesRegex(ValueError, "pick the GFF Type"):
            preprocess.check_samplesheet(table("A,a.fa,a.faa,a.gbk,a.gff,\r\n"))

    def test_fasta_required(self):
        with self.assertRaisesRegex(ValueError, "contigs FASTA is required"):
            preprocess.check_samplesheet(table("A,,,,,\r\n"))

    def test_repeated_sample_fails(self):
        with self.assertRaisesRegex(ValueError, "its own sample name"):
            preprocess.check_samplesheet(table("A,a.fa,,,,\r\nA,b.fa,,,,\r\n"))


class CheckScreening(unittest.TestCase):

    def test_none_selected_fails(self):
        with self.assertRaisesRegex(ValueError, "at least one screening"):
            preprocess.check_screening({"run_arg_screening": False, "run_taxa_classification": True})

    def test_one_selected_passes(self):
        preprocess.check_screening({"run_cazyme_screening": True})


class DatabaseParams(unittest.TestCase):

    def test_shared_paths_sit_under_the_base(self):
        params = preprocess.database_params(BASE, "pyrodigal", None)
        self.assertEqual(params["arg_rgi_db"], "s3://refs/funcscan/2026-12/card/card_database_processed")
        self.assertEqual(params["amp_ampcombi_db"], "s3://refs/funcscan/2026-12/ampcombi/amp_DRAMP_database")
        self.assertEqual(set(params) - {"annotation_bakta_db"}, set(preprocess.SHARED_DATABASES))

    def test_bakta_db_only_for_bakta(self):
        self.assertIsNone(preprocess.database_params(BASE, "prokka", "s3://b/data/db/")["annotation_bakta_db"])

    def test_bakta_uses_shared_light_db_by_default(self):
        params = preprocess.database_params(BASE, "bakta", "")
        self.assertEqual(params["annotation_bakta_db"], "s3://refs/funcscan/2026-12/bakta/db-light")

    def test_own_bakta_db_wins_and_loses_its_slash(self):
        params = preprocess.database_params(BASE, "bakta", "s3://b/data/db/")
        self.assertEqual(params["annotation_bakta_db"], "s3://b/data/db")


class HmmsearchParams(unittest.TestCase):

    def test_off_without_a_model(self):
        for models in (None, ""):
            self.assertEqual(preprocess.hmmsearch_params(models),
                             {"amp_run_hmmsearch": False, "amp_hmmsearch_models": None})

    def test_on_with_a_model(self):
        self.assertEqual(preprocess.hmmsearch_params("s3://b/data/x.hmm"),
                         {"amp_run_hmmsearch": True, "amp_hmmsearch_models": "s3://b/data/x.hmm"})


if __name__ == "__main__":
    unittest.main()
