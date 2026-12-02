"""Offline tests for the nf-core/mag 5.5 preprocess.

preprocess.py imports the Cirro SDK only when it runs, so this is a plain
`python test_preprocess.py` that needs pandas and nothing else.

The samplesheet is the structured input Cirro writes from the run form: a CSV with
CRLF line endings, a header from the form's columns, and blank cells left empty.
"""
import importlib.util
import io
import unittest
from pathlib import Path

import pandas as pd


def _load_preprocess():
    path = Path(__file__).with_name("preprocess.py")
    spec = importlib.util.spec_from_file_location("mag_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "sample,run,group,short_reads_1,short_reads_2,short_reads_platform,long_reads,long_reads_platform\r\n"
REFS = "s3://refs"
MAG_REFS = "s3://refs/mag/5.5"


def sheet(*rows) -> pd.DataFrame:
    return preprocess.read_samplesheet(io.StringIO(HEADER + "".join(row + "\r\n" for row in rows)))


class ReadSamplesheet(unittest.TestCase):

    def test_values_stay_text(self):
        samplesheet = sheet("01,,,s3://b/data/01_R1.fastq.gz,s3://b/data/01_R2.fastq.gz,,,")
        self.assertEqual(samplesheet["sample"].tolist(), ["01"])
        self.assertEqual(samplesheet["run"].tolist(), [""])

    def test_missing_or_empty_fails_clearly(self):
        for path in (None, ""):
            with self.assertRaisesRegex(ValueError, "No samplesheet was provided"):
                preprocess.read_samplesheet(path)
        for text in ("", HEADER):
            with self.assertRaisesRegex(ValueError, "The samplesheet is empty"):
                preprocess.read_samplesheet(io.StringIO(text))


class FillDefaults(unittest.TestCase):

    def test_blank_group_and_platforms_are_filled_only_where_reads_exist(self):
        filled = preprocess.fill_defaults(sheet(
            "A,,,s3://b/A_R1.fastq.gz,s3://b/A_R2.fastq.gz,,,",
            "B,,2,,,,s3://b/B.fastq.gz,",
            "C,,,s3://b/C_R1.fastq.gz,s3://b/C_R2.fastq.gz,DNBSEQ,s3://b/C.fastq.gz,PACBIO_HIFI",
        ))
        self.assertEqual(filled["group"].tolist(), ["0", "2", "0"])
        self.assertEqual(filled["short_reads_platform"].tolist(), ["ILLUMINA", "", "DNBSEQ"])
        self.assertEqual(filled["long_reads_platform"].tolist(), ["", "OXFORD_NANOPORE", "PACBIO_HIFI"])

    def test_columns_missing_from_an_older_sheet_are_added(self):
        filled = preprocess.fill_defaults(pd.DataFrame({
            "sample": ["A"], "short_reads_1": ["s3://b/A_R1.fastq.gz"], "short_reads_2": [""],
        }))
        self.assertEqual(filled["short_reads_platform"].tolist(), ["ILLUMINA"])
        self.assertEqual(filled["long_reads"].tolist(), [""])


class CheckRows(unittest.TestCase):

    def test_long_read_only_row_passes(self):
        preprocess.check_rows(preprocess.fill_defaults(sheet("B,,,,,,s3://b/B.fastq.gz,")))

    def test_row_without_reads_fails(self):
        with self.assertRaisesRegex(ValueError, "short reads, long reads or both; check sample\\(s\\) A"):
            preprocess.check_rows(preprocess.fill_defaults(sheet("A,,,,,,,")))

    def test_r2_without_r1_fails(self):
        with self.assertRaisesRegex(ValueError, "needs Short reads \\(R1\\); check sample\\(s\\) A"):
            preprocess.check_rows(preprocess.fill_defaults(sheet("A,,,,s3://b/A_R2.fastq.gz,,s3://b/A.fastq.gz,")))

    def test_blank_and_zero_run_collide(self):
        with self.assertRaisesRegex(ValueError, "different run ID; check sample\\(s\\) A"):
            preprocess.check_rows(preprocess.fill_defaults(sheet(
                "A,,,s3://b/A1_R1.fastq.gz,,,,",
                "A,0,,s3://b/A2_R1.fastq.gz,,,,",
            )))


class IsSingleEnd(unittest.TestCase):

    def test_long_read_rows_are_ignored(self):
        samplesheet = preprocess.fill_defaults(sheet(
            "A,,,s3://b/A_R1.fastq.gz,s3://b/A_R2.fastq.gz,,,",
            "B,,,,,,s3://b/B.fastq.gz,",
        ))
        self.assertFalse(preprocess.is_single_end(samplesheet))

    def test_single_end(self):
        self.assertTrue(preprocess.is_single_end(preprocess.fill_defaults(sheet("A,,,s3://b/A_R1.fastq.gz,,,,"))))

    def test_long_read_only_run_is_not_single_end(self):
        self.assertFalse(preprocess.is_single_end(preprocess.fill_defaults(sheet("B,,,,,,s3://b/B.fastq.gz,"))))

    def test_mixed_fails(self):
        with self.assertRaisesRegex(ValueError, "all single-end or all paired-end"):
            preprocess.is_single_end(preprocess.fill_defaults(sheet(
                "A,,,s3://b/A_R1.fastq.gz,s3://b/A_R2.fastq.gz,,,",
                "C,,,s3://b/C_R1.fastq.gz,,,,",
            )))


class DatabaseParams(unittest.TestCase):

    FORM_DEFAULTS = {
        "run_busco": True,
        "run_checkm": False,
        "run_checkm2": False,
        "busco_db": "busco/bacteria_odb10.2024-01-08.tar.gz",
        "checkm_db": "s3://refs/checkm/checkm_data_2015_01_16/",
        "cat_db": "s3://refs/CAT/CAT_prepare_20210107.tar.gz",
        "metaeuk_db": "mmseqs/2024-05-10/UniRef90/",
        "run_gtdb": False,
        "run_cat": False,
    }

    def params(self, **changes):
        return preprocess.database_params({**self.FORM_DEFAULTS, **changes}, MAG_REFS, REFS)

    def test_form_defaults(self):
        self.assertEqual(self.params(), {
            "run_busco": True,
            "run_checkm": False,
            "run_checkm2": False,
            "busco_db": "s3://refs/busco/bacteria_odb10.2024-01-08.tar.gz",
            "busco_db_lineage": "bacteria_odb10",
            "checkm_db": None,
            "checkm2_db": None,
            "skip_gtdbtk": True,
            "gtdb_db": None,
            "cat_db": None,
            "genomad_db": None,
            "metaeuk_db": "s3://refs/mmseqs/2024-05-10/UniRef90/",
        })

    def test_every_database_on(self):
        params = self.params(run_checkm=True, run_checkm2=True, run_gtdb=True, run_cat=True, run_virus_identification=True)
        self.assertEqual(params["checkm_db"], "s3://refs/checkm/checkm_data_2015_01_16/")
        self.assertEqual(params["checkm2_db"], "s3://refs/mag/5.5/checkm2/checkm2_db_v3.dmnd")
        self.assertEqual(params["gtdb_db"], "s3://refs/mag/5.5/gtdbtk/gtdbtk_r232_data.tar.gz")
        self.assertFalse(params["skip_gtdbtk"])
        self.assertEqual(params["cat_db"], "s3://refs/CAT/CAT_prepare_20210107.tar.gz")
        self.assertEqual(params["genomad_db"], "s3://refs/mag/5.5/genomad/genomad_db_v1.9/")

    def test_skip_binqc_turns_every_qc_tool_off(self):
        params = self.params(skip_binqc=True, run_checkm=True, run_checkm2=True)
        self.assertEqual([params[k] for k in ("run_busco", "run_checkm", "run_checkm2")], [False, False, False])
        self.assertIsNone(params["busco_db"])
        self.assertIsNone(params["busco_db_lineage"])
        self.assertIsNone(params["checkm2_db"])

    def test_skip_metaeuk_drops_its_database(self):
        self.assertIsNone(self.params(skip_metaeuk=True)["metaeuk_db"])

    def test_absolute_values_are_kept(self):
        params = self.params(busco_db="s3://other/archaea_odb10.2024-01-08.tar.gz")
        self.assertEqual(params["busco_db"], "s3://other/archaea_odb10.2024-01-08.tar.gz")
        self.assertEqual(params["busco_db_lineage"], "archaea_odb10")

    def test_trailing_slash_on_the_base_is_not_doubled(self):
        params = preprocess.database_params({**self.FORM_DEFAULTS, "run_gtdb": True}, MAG_REFS + "/", REFS)
        self.assertEqual(params["gtdb_db"], "s3://refs/mag/5.5/gtdbtk/gtdbtk_r232_data.tar.gz")


class HostParams(unittest.TestCase):

    def test_none_keeps_every_read(self):
        self.assertEqual(preprocess.host_params("none"), {"host_genome": None})

    def test_a_genome_is_passed_on(self):
        self.assertEqual(preprocess.host_params("GRCh38"), {"host_genome": "GRCh38"})


if __name__ == "__main__":
    unittest.main()
