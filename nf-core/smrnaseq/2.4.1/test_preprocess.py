"""Offline tests for the nf-core/smrnaseq 2.4.1 preprocess.

preprocess.py imports the Cirro SDK only when it runs, so this is a plain
`python test_preprocess.py` that needs pandas and nothing else.
"""
import importlib.util
import io
import unittest
from pathlib import Path


def _load_preprocess():
    path = Path(__file__).with_name("preprocess.py")
    spec = importlib.util.spec_from_file_location("smrnaseq_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

REFS = "s3://refs/smrnaseq/"
MIRGENEDB_FILES = {
    "mirgenedb_mature": "s3://b/data/hsa_mature.fa",
    "mirgenedb_hairpin": "s3://b/data/hsa_pre.fa",
    "mirgenedb_gff": "s3://b/data/hsa.gff",
}


class ReadSamplesheet(unittest.TestCase):

    def test_values_stay_text(self):
        samplesheet = preprocess.read_samplesheet(io.StringIO(
            "sample,fastq_1,fastq_2\r\n01,s3://b/data/01.fastq.gz,\r\n"
        ))
        self.assertEqual(samplesheet["sample"].tolist(), ["01"])
        self.assertEqual(samplesheet["fastq_2"].tolist(), [""])

    def test_missing_or_empty_fails_clearly(self):
        for path in (None, ""):
            with self.assertRaisesRegex(ValueError, "No samplesheet"):
                preprocess.read_samplesheet(path)
        for text in ("", "sample,fastq_1,fastq_2\r\n"):
            with self.assertRaisesRegex(ValueError, "samplesheet is empty"):
                preprocess.read_samplesheet(io.StringIO(text))


class ReferenceParams(unittest.TestCase):

    def test_igenomes_key_sets_species_and_drops_custom_fields(self):
        params = preprocess.reference_params("GRCm38", "s3://b/g.fa", "xxx", "s3://b/idx/")
        self.assertEqual(params, {"genome": "GRCm38", "mirtrace_species": "mmu", "fasta": None, "bowtie_index": None})

    def test_custom_genome(self):
        params = preprocess.reference_params("custom", "s3://b/data/g.fa", "ssc", "s3://b/data/idx/")
        self.assertEqual(params, {
            "genome": None, "mirtrace_species": "ssc", "fasta": "s3://b/data/g.fa", "bowtie_index": "s3://b/data/idx",
        })
        self.assertIsNone(preprocess.reference_params("custom", "s3://b/data/g.fa", "ssc", None)["bowtie_index"])

    def test_custom_genome_needs_fasta_and_species(self):
        for fasta, species in (("", "hsa"), ("s3://b/g.fa", "")):
            with self.assertRaisesRegex(ValueError, "FASTA and miRBase species"):
                preprocess.reference_params("custom", fasta, species, None)

    def test_unknown_genome_fails(self):
        with self.assertRaisesRegex(ValueError, "Unknown genome"):
            preprocess.reference_params("hg38", None, None, None)


class MirnaParams(unittest.TestCase):

    def test_mirbase_always_sets_all_three_files(self):
        params = preprocess.mirna_params("mirbase", "hsa", REFS, None, {}, None)
        self.assertEqual(params["mature"], "s3://refs/smrnaseq/mirbase-23.1/mature.fa")
        self.assertEqual(params["hairpin"], "s3://refs/smrnaseq/mirbase-23.1/hairpin.fa")
        self.assertEqual(params["mirna_gtf"], "s3://refs/smrnaseq/mirbase-23.1/hsa.gff3")
        self.assertIsNone(params["mirgenedb"])
        self.assertIsNone(params["mirgenedb_gff"])

    def test_species_without_a_shared_gff_needs_the_users_gff(self):
        with self.assertRaisesRegex(ValueError, "No shared miRBase GFF3 for species 'ssc'"):
            preprocess.mirna_params("mirbase", "ssc", REFS, None, {}, None)
        params = preprocess.mirna_params("mirbase", "ssc", REFS, "s3://b/data/ssc.gff3", {}, None)
        self.assertEqual(params["mirna_gtf"], "s3://b/data/ssc.gff3")
        self.assertEqual(params["mature"], "s3://refs/smrnaseq/mirbase-23.1/mature.fa")

    def test_mirgenedb_uses_the_users_files(self):
        params = preprocess.mirna_params("mirgenedb", "hsa", REFS, None, MIRGENEDB_FILES, "")
        self.assertTrue(params["mirgenedb"])
        self.assertEqual(params["mirgenedb_species"], "Hsa")
        self.assertEqual(params["mirgenedb_gff"], "s3://b/data/hsa.gff")

    def test_mirgenedb_species_given(self):
        params = preprocess.mirna_params("mirgenedb", "hsa", REFS, None, MIRGENEDB_FILES, "Mmu")
        self.assertEqual(params["mirgenedb_species"], "Mmu")

    def test_mirgenedb_needs_all_three_files(self):
        with self.assertRaisesRegex(ValueError, "missing: mirgenedb_gff"):
            preprocess.mirna_params("mirgenedb", "hsa", REFS, None, {**MIRGENEDB_FILES, "mirgenedb_gff": None}, "")


class KitParams(unittest.TestCase):

    def test_presets_match_the_protocol_profiles(self):
        self.assertEqual(preprocess.kit_params("nextflex", None, None, None),
                         {"clip_r1": 4, "three_prime_clip_r1": 4, "three_prime_adapter": "TGGAATTCTCGGGTGCCAAGG"})
        self.assertEqual(preprocess.kit_params("auto-detect", "IGNORED", 9, 9)["three_prime_adapter"], "auto-detect")

    def test_custom(self):
        self.assertEqual(preprocess.kit_params("custom", "ACGT", 2, None),
                         {"three_prime_adapter": "ACGT", "clip_r1": 2, "three_prime_clip_r1": 0})
        with self.assertRaisesRegex(ValueError, "3' adapter"):
            preprocess.kit_params("custom", "", 0, 0)

    def test_unknown_kit_fails(self):
        with self.assertRaisesRegex(ValueError, "Unknown library kit"):
            preprocess.kit_params("truseq", None, None, None)


class OptionalGroups(unittest.TestCase):

    def test_umi_off_removes_its_params(self):
        self.assertEqual(set(preprocess.umi_params(False)),
                         {"umitools_extract_method", "umitools_bc_pattern", "umi_discard_read"})
        self.assertEqual(preprocess.umi_params(True), {})

    def test_contamination(self):
        self.assertEqual(set(preprocess.contamination_params(False, {"rrna": "s3://b/r.fa"})),
                         set(preprocess.CONTAMINATION_FILES))
        kept = preprocess.contamination_params(True, {"rrna": "s3://b/r.fa"})
        self.assertNotIn("rrna", kept)
        self.assertIn("trna", kept)
        with self.assertRaisesRegex(ValueError, "at least one FASTA"):
            preprocess.contamination_params(True, {})


if __name__ == "__main__":
    unittest.main()
