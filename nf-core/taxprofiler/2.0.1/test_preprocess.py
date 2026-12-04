"""Offline tests for the nf-core/taxprofiler 2.0.1 preprocess.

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
    spec = importlib.util.spec_from_file_location("taxprofiler_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

SAMPLES_HEADER = "sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta\r\n"
DATABASES_HEADER = "tool,db_name,db_params,db_type,db_path\r\n"
SHARED_BASE = "s3://refs/taxprofiler/2026-12/"


def samples(text):
    return preprocess.read_table(io.StringIO(SAMPLES_HEADER + text))


class ReadTable(unittest.TestCase):

    def test_missing_or_empty_reads_as_empty(self):
        for path in (None, "", io.StringIO("")):
            self.assertTrue(preprocess.read_table(path).empty)

    def test_values_stay_text(self):
        table = samples("01,,,s3://b/data/01_R1.fastq.gz,,\r\n")
        self.assertEqual(table["sample"].tolist(), ["01"])
        self.assertEqual(table["fastq_2"].tolist(), [""])


class PrepareSamplesheet(unittest.TestCase):

    def test_empty_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
            preprocess.prepare_samplesheet(pd.DataFrame())
        with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
            preprocess.prepare_samplesheet(samples(""))

    def test_blanks_are_filled(self):
        prepared = preprocess.prepare_samplesheet(samples(
            "A,,,a1_R1.fastq.gz,a1_R2.fastq.gz,\r\n"
            "A,A_1,,a2_R1.fastq.gz,,\r\n"
            "A,,OXFORD_NANOPORE,a3.fastq.gz,,\r\n"
            "B,,,,,b.fa.gz\r\n"
        ))
        self.assertEqual(prepared["run_accession"].tolist(), ["A_2", "A_1", "A_3", "B_1"])
        self.assertEqual(prepared["instrument_platform"].tolist(),
                         ["ILLUMINA", "ILLUMINA", "OXFORD_NANOPORE", "ILLUMINA"])

    def test_columns_are_in_pipeline_order(self):
        table = pd.DataFrame({"fastq_1": ["a.fastq.gz"], "sample": ["A"]})
        prepared = preprocess.prepare_samplesheet(table)
        self.assertEqual(prepared.columns.tolist(),
                         ["sample", "run_accession", "instrument_platform", "fastq_1", "fastq_2", "fasta"])

    def test_row_needs_fastq_or_fasta(self):
        with self.assertRaisesRegex(ValueError, "Sample A: give either"):
            preprocess.prepare_samplesheet(samples("A,,,,,\r\n"))
        with self.assertRaisesRegex(ValueError, "Sample A: give either"):
            preprocess.prepare_samplesheet(samples("A,,,a.fastq.gz,,a.fa.gz\r\n"))

    def test_fasta_row_cannot_have_r2(self):
        with self.assertRaisesRegex(ValueError, "cannot also have FASTQ"):
            preprocess.prepare_samplesheet(samples("A,,,,a_R2.fastq.gz,a.fa.gz\r\n"))

    def test_repeated_run_fails(self):
        with self.assertRaisesRegex(ValueError, "its own Run name"):
            preprocess.prepare_samplesheet(samples(
                "A,r1,,a1.fastq.gz,,\r\nA,r1,,a2.fastq.gz,,\r\n"
            ))


class BuildDatabases(unittest.TestCase):

    def user(self, text):
        return preprocess.read_table(io.StringIO(DATABASES_HEADER + text))

    def test_nothing_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "No databases"):
            preprocess.build_databases(pd.DataFrame(), [], SHARED_BASE)

    def test_shared_rows_point_under_the_base(self):
        databases = preprocess.build_databases(pd.DataFrame(), ["kraken2_standard_8", "sylph_gtdb_r220"], SHARED_BASE)
        self.assertEqual(databases["tool"].tolist(), ["bracken", "sylph"])
        self.assertEqual(databases["db_path"].tolist(), [
            "s3://refs/taxprofiler/2026-12/kraken2/k2_standard_08gb/",
            "s3://refs/taxprofiler/2026-12/sylph/gtdb-r220-c200-dbv1.syldb",
        ])
        self.assertEqual(databases.columns.tolist(), preprocess.DATABASE_COLUMNS)

    def test_user_rows_come_first_and_blanks_stay_blank(self):
        databases = preprocess.build_databases(
            self.user("kaiju,mine,,,s3://b/data/kaiju.tar.gz\r\n"), ["metaphlan_vjun23"], SHARED_BASE)
        self.assertEqual(databases["db_name"].tolist(), ["mine", "mpa_vJun23"])
        self.assertEqual(databases.loc[0, "db_type"], "")

    def test_table_without_optional_columns(self):
        user = pd.DataFrame({"tool": ["kraken2"], "db_name": ["k"], "db_path": ["s3://b/k/"]})
        databases = preprocess.build_databases(user, [], SHARED_BASE)
        self.assertEqual(databases.loc[0, "db_params"], "")

    def test_bracken_params_get_a_separator(self):
        databases = preprocess.build_databases(
            self.user("bracken,b1,--quick,,s3://b/k/\r\nbracken,b2,;-r 150,,s3://b/k/\r\n"), [], SHARED_BASE)
        self.assertEqual(databases["db_params"].tolist(), ["--quick;", ";-r 150"])

    def test_repeated_name_fails(self):
        with self.assertRaisesRegex(ValueError, "unique per profiler"):
            preprocess.build_databases(
                self.user("kaiju,a,,,s3://b/1\r\nkaiju,a,,,s3://b/2\r\n"), [], SHARED_BASE)

    def test_kraken2_and_bracken_share_names(self):
        with self.assertRaisesRegex(ValueError, "Kraken2 and a Bracken"):
            preprocess.build_databases(
                self.user("kraken2,k2_standard_8,,,s3://b/k/\r\n"), ["kraken2_standard_8"], SHARED_BASE)


class ProfilerParams(unittest.TestCase):

    def test_each_tool_runs_once(self):
        databases = pd.DataFrame({"tool": ["kaiju", "kaiju", "metaphlan"]})
        self.assertEqual(preprocess.profiler_params(databases), {"run_kaiju": True, "run_metaphlan": True})

    def test_bracken_keeps_its_kraken2_report(self):
        params = preprocess.profiler_params(pd.DataFrame({"tool": ["bracken"]}))
        self.assertEqual(params, {"run_bracken": True, "run_kraken2": True, "bracken_save_intermediatekraken2": True})


class TaxonomyParams(unittest.TestCase):

    def test_taxdump_only_when_tables_are_annotated(self):
        self.assertEqual(preprocess.taxonomy_params(True, SHARED_BASE),
                         {"taxpasta_taxonomy_dir": "s3://refs/taxprofiler/2026-12/taxdump/"})
        self.assertEqual(preprocess.taxonomy_params(False, SHARED_BASE), {"taxpasta_taxonomy_dir": None})


class HostParams(unittest.TestCase):

    def test_none_removes_host_params(self):
        for host in ("none", None):
            params = preprocess.host_params(host, "s3://refs", "s3://b/g.fa", "")
            self.assertFalse(params["perform_shortread_hostremoval"])
            self.assertIsNone(params["hostremoval_reference"])
            self.assertIsNone(params["shortread_hostremoval_index"])

    def test_human_uses_shared_grch38(self):
        params = preprocess.host_params("human", "s3://refs/", None, None)
        self.assertEqual(params["hostremoval_reference"],
                         "s3://refs/igenomes/Homo_sapiens/NCBI/GRCh38/Sequence/WholeGenomeFasta/genome.fa")
        self.assertEqual(params["shortread_hostremoval_index"],
                         "s3://refs/igenomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index")
        self.assertTrue(params["perform_longread_hostremoval"])

    def test_custom_needs_a_fasta(self):
        with self.assertRaisesRegex(ValueError, "needs its FASTA"):
            preprocess.host_params("custom", "s3://refs", "", "")

    def test_custom_index_is_optional_and_loses_its_slash(self):
        params = preprocess.host_params("custom", "s3://refs", "s3://b/data/g.fa", "s3://b/data/idx/")
        self.assertEqual(params["shortread_hostremoval_index"], "s3://b/data/idx")
        params = preprocess.host_params("custom", "s3://refs", "s3://b/data/g.fa", None)
        self.assertIsNone(params["shortread_hostremoval_index"])


if __name__ == "__main__":
    unittest.main()
