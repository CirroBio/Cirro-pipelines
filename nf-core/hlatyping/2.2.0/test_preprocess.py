"""Offline tests for the nf-core/hlatyping 2.2.0 preprocess.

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
    spec = importlib.util.spec_from_file_location("hlatyping_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "sample,fastq_1,fastq_2,bam,seq_type\r\n"


def samples(text):
    return preprocess.read_samplesheet(io.StringIO(HEADER + text))


class ReadSamplesheet(unittest.TestCase):

    def test_values_stay_text(self):
        table = samples("01,s3://b/data/01_R1.fastq.gz,,,dna\r\n")
        self.assertEqual(table["sample"].tolist(), ["01"])
        self.assertEqual(table["bam"].tolist(), [""])

    def test_no_param_fails_clearly(self):
        for path in (None, ""):
            with self.assertRaisesRegex(ValueError, "No samplesheet was provided"):
                preprocess.read_samplesheet(path)

    def test_empty_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
            preprocess.read_samplesheet(io.StringIO(""))
        with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
            preprocess.read_samplesheet(io.StringIO(HEADER))


class ValidateSamplesheet(unittest.TestCase):

    def test_fastq_and_bam_rows_pass_in_pipeline_order(self):
        table = samples(
            "A,a_R1.fastq.gz,a_R2.fastq.gz,,dna\r\n"
            "B,b.fastq.gz,,,rna\r\n"
            "C,,,c.bam,dna\r\n"
        )
        self.assertEqual(preprocess.validate_samplesheet(table).columns.tolist(), preprocess.COLUMNS)

    def test_missing_columns_are_added(self):
        table = pd.DataFrame({"seq_type": ["dna"], "sample": ["A"], "fastq_1": ["a.fastq.gz"]})
        validated = preprocess.validate_samplesheet(table)
        self.assertEqual(validated.columns.tolist(), preprocess.COLUMNS)
        self.assertEqual(validated.loc[0, "bam"], "")

    def test_row_needs_fastq_or_bam(self):
        with self.assertRaisesRegex(ValueError, "Sample A: give either"):
            preprocess.validate_samplesheet(samples("A,,,,dna\r\n"))
        with self.assertRaisesRegex(ValueError, "Sample A: give either"):
            preprocess.validate_samplesheet(samples("A,a.fastq.gz,,a.bam,dna\r\n"))

    def test_bam_row_cannot_have_r2(self):
        with self.assertRaisesRegex(ValueError, "cannot also have FASTQ"):
            preprocess.validate_samplesheet(samples("A,,a_R2.fastq.gz,a.bam,dna\r\n"))

    def test_seq_type_is_required(self):
        with self.assertRaisesRegex(ValueError, "Sample A: set Sequencing Type"):
            preprocess.validate_samplesheet(samples("A,a.fastq.gz,,,\r\n"))


if __name__ == "__main__":
    unittest.main()
