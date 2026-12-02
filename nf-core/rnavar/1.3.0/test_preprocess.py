"""Offline tests for the nf-core/rnavar 1.3.0 preprocess.

preprocess.py imports the Cirro SDK only when it runs, so this is a plain
`python test_preprocess.py` that needs pandas and nothing else.
"""
import importlib.util
import io
import json
import unittest
from pathlib import Path

import pandas as pd


def _load_preprocess():
    path = Path(__file__).with_name("preprocess.py")
    spec = importlib.util.spec_from_file_location("rnavar_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

IGENOMES = "s3://refs/igenomes/"


def samples(header, *rows):
    text = header + "\r\n" + "".join(f"{row}\r\n" for row in rows)
    return preprocess.read_samplesheet(io.StringIO(text))


class ReadSamplesheet(unittest.TestCase):

    def test_missing_or_empty_fails_clearly(self):
        for path in (None, "", io.StringIO("")):
            with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
                preprocess.read_samplesheet(path)

    def test_values_stay_text_and_columns_are_completed(self):
        table = samples("sample,bam", "01,s3://b/data/01.bam")
        self.assertEqual(table["sample"].tolist(), ["01"])
        self.assertEqual(table.columns.tolist(), preprocess.SAMPLESHEET_COLUMNS)
        self.assertEqual(table.loc[0, "fastq_1"], "")


class CheckSamplesheet(unittest.TestCase):

    def test_fastq_bam_and_cram_rows_pass(self):
        preprocess.check_samplesheet(samples(
            "sample,fastq_1,fastq_2,bam,bai,cram,crai",
            "A,a1_R1.fastq.gz,a1_R2.fastq.gz,,,,",
            "A,a2_R1.fastq.gz,a2_R2.fastq.gz,,,,",
            "B,,,b.bam,b.bam.bai,,",
            "C,,,,,c.cram,",
        ), annotate=False)

    def test_row_needs_exactly_one_input(self):
        with self.assertRaisesRegex(ValueError, "Sample A: fill exactly one"):
            preprocess.check_samplesheet(samples("sample,fastq_1,bam", "A,,"), annotate=False)
        with self.assertRaisesRegex(ValueError, "Sample A: fill exactly one"):
            preprocess.check_samplesheet(samples("sample,fastq_1,bam", "A,a.fastq.gz,a.bam"), annotate=False)

    def test_companion_needs_its_main_file(self):
        with self.assertRaisesRegex(ValueError, "a bai file needs a bam file"):
            preprocess.check_samplesheet(samples("sample,cram,bai", "A,a.cram,a.bam.bai"), annotate=False)
        with self.assertRaisesRegex(ValueError, "a fastq_2 file needs a fastq_1 file"):
            preprocess.check_samplesheet(samples("sample,bam,fastq_2", "A,a.bam,a_R2.fastq.gz"), annotate=False)

    def test_vcf_rows_need_annotation(self):
        table = samples("sample,vcf,tbi", "A,a.vcf.gz,a.vcf.gz.tbi")
        with self.assertRaisesRegex(ValueError, "VCF rows are only annotated"):
            preprocess.check_samplesheet(table, annotate=False)
        preprocess.check_samplesheet(table, annotate=True)

    def test_sample_cannot_mix_input_types(self):
        with self.assertRaisesRegex(ValueError, "same kind of input"):
            preprocess.check_samplesheet(samples("sample,fastq_1,bam", "A,a.fastq.gz,", "A,,a.bam"), annotate=False)

    def test_one_alignment_per_sample(self):
        with self.assertRaisesRegex(ValueError, "one BAM, CRAM or VCF per sample"):
            preprocess.check_samplesheet(samples("sample,bam", "A,a1.bam", "A,a2.bam"), annotate=False)

    def test_runs_of_a_sample_share_endedness(self):
        with self.assertRaisesRegex(ValueError, "must all be single-end or all paired-end"):
            preprocess.check_samplesheet(samples(
                "sample,fastq_1,fastq_2", "A,a1_R1.fastq.gz,a1_R2.fastq.gz", "A,a2.fastq.gz,"
            ), annotate=False)


class GenomeParams(unittest.TestCase):

    def test_igenomes_clears_custom_fields(self):
        params = preprocess.genome_params("GRCh38", "s3://b/data/star/", "s3://b/g.fa", "s3://b/g.gtf")
        self.assertEqual(params, {"genome": "GRCh38", "igenomes_ignore": False, "fasta": None, "star_index": None})

    def test_star_dataset_uses_its_files(self):
        params = preprocess.genome_params("star_dataset", "s3://b/datasets/x/data/", None, None)
        self.assertEqual(params["star_index"], "s3://b/datasets/x/data")
        self.assertEqual(params["fasta"], "s3://b/datasets/x/data/genome.fasta")
        self.assertEqual(params["fasta_fai"], "s3://b/datasets/x/data/genome.fasta.fai")
        self.assertEqual(params["gtf"], "s3://b/datasets/x/data/genome.gtf")
        self.assertTrue(params["igenomes_ignore"])
        self.assertIsNone(params["genome"])

    def test_star_dataset_needs_a_pick(self):
        with self.assertRaisesRegex(ValueError, "Select a STAR genome index"):
            preprocess.genome_params("star_dataset", "", None, None)

    def test_custom_routes_gtf_or_gff(self):
        params = preprocess.genome_params("custom", None, "s3://b/g.fa.gz", "s3://b/g.gtf")
        self.assertEqual(params["gtf"], "s3://b/g.gtf")
        self.assertNotIn("gff", params)
        self.assertIsNone(params["star_index"])
        params = preprocess.genome_params("custom", "s3://b/idx/", "s3://b/g.fa", "s3://b/g.gff3")
        self.assertEqual(params["gff"], "s3://b/g.gff3")
        self.assertNotIn("gtf", params)
        self.assertEqual(params["star_index"], "s3://b/idx")

    def test_custom_needs_fasta_and_annotation(self):
        with self.assertRaisesRegex(ValueError, "needs its FASTA"):
            preprocess.genome_params("custom", None, "s3://b/g.fa", None)

    def test_unknown_choice_fails(self):
        with self.assertRaisesRegex(ValueError, "Unknown genome choice"):
            preprocess.genome_params("mm10", None, None, None)


class KnownSitesParams(unittest.TestCase):

    def test_human_uses_the_gatk_bundle(self):
        params = preprocess.known_sites_params("GRCh38", IGENOMES, True, "s3://b/mine.vcf.gz", None)
        self.assertEqual(params["dbsnp"],
                         "s3://refs/igenomes/Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/dbsnp_146.hg38.vcf.gz")
        self.assertEqual(params["known_indels_tbi"],
                         "s3://refs/igenomes/Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/"
                         "Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi")
        self.assertFalse(params["skip_baserecalibration"])

    def test_grch37_uses_b37(self):
        params = preprocess.known_sites_params("GRCh37", IGENOMES, True, None, None)
        self.assertTrue(params["dbsnp"].endswith("GRCh37/Annotation/GATKBundle/dbsnp_138.b37.vcf.gz"))

    def test_unticked_skips_bqsr_but_keeps_dbsnp(self):
        params = preprocess.known_sites_params("GRCh38", IGENOMES, False, None, None)
        self.assertTrue(params["skip_baserecalibration"])
        self.assertIsNotNone(params["dbsnp"])

    def test_other_genomes_skip_bqsr_without_known_sites(self):
        params = preprocess.known_sites_params("custom", IGENOMES, True, "", None)
        self.assertTrue(params["skip_baserecalibration"])
        self.assertIsNone(params["dbsnp"])
        self.assertIsNone(params["known_indels"])

    def test_other_genomes_use_their_own_known_sites(self):
        params = preprocess.known_sites_params("star_dataset", IGENOMES, True, None, "s3://b/indels.vcf.gz")
        self.assertFalse(params["skip_baserecalibration"])
        self.assertEqual(params["known_indels"], "s3://b/indels.vcf.gz")
        self.assertIsNone(params["known_indels_tbi"])


class AnnotationParams(unittest.TestCase):

    def test_no_tools_removes_the_param(self):
        self.assertEqual(preprocess.annotation_params("custom", []), {"tools": None})

    def test_tools_are_comma_joined(self):
        self.assertEqual(preprocess.annotation_params("GRCh37", ["vep", "snpeff"]), {"tools": "vep,snpeff"})

    def test_annotation_needs_a_human_genome(self):
        with self.assertRaisesRegex(ValueError, "need Human GRCh38 or GRCh37"):
            preprocess.annotation_params("star_dataset", ["vep"])


class FilterThresholds(unittest.TestCase):

    def test_whole_numbers_become_decimals(self):
        thresholds = preprocess.filter_thresholds({"gatk_vf_qd_filter": 2, "gatk_vf_fs_filter": 30})
        self.assertEqual(thresholds, {"gatk_vf_qd_filter": 2.0, "gatk_vf_fs_filter": 30.0})
        self.assertEqual(json.dumps(thresholds), '{"gatk_vf_qd_filter": 2.0, "gatk_vf_fs_filter": 30.0}')

    def test_missing_values_are_removed(self):
        self.assertEqual(preprocess.filter_thresholds({}), {"gatk_vf_qd_filter": None, "gatk_vf_fs_filter": None})


if __name__ == "__main__":
    unittest.main()
