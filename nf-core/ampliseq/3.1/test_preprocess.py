"""Offline tests for the nf-core/ampliseq 3.1 preprocess script.

preprocess.py imports the Cirro SDK only when it runs, so this is a plain
`python test_preprocess.py` that needs pandas and nothing else.

The samplesheet is the structured input Cirro writes from the run form: a TSV with
CRLF line endings, a header from the form's columns, and blank cells left empty.
"""
import importlib.util
import io
import unittest
from pathlib import Path

import pandas as pd


def _load_preprocess():
    path = Path(__file__).with_name("preprocess.py")
    spec = importlib.util.spec_from_file_location("ampliseq_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "sample\tfastq_1\tfastq_2\trun\tcontrol\tquant_reading\r\n"
DATA = "s3://bucket/datasets/ds1/data"


def samplesheet(*rows):
    return preprocess.read_samplesheet(io.StringIO(HEADER + "".join(f"{row}\r\n" for row in rows)))


def paired(sample: str, run: str = "", control: str = "", quant: str = "") -> str:
    return f"{sample}\t{DATA}/{sample}_R1_001.fastq.gz\t{DATA}/{sample}_R2_001.fastq.gz\t{run}\t{control}\t{quant}"


def forward_only(sample: str) -> str:
    return f"{sample}\t{DATA}/{sample}_R1_001.fastq.gz\t\t\t\t"


class ReadSamplesheet(unittest.TestCase):

    def test_tab_separated_values_stay_text(self):
        table = samplesheet(paired("S01", run="01", quant="1.50"))
        self.assertEqual(table.columns.tolist(), ["sample", "fastq_1", "fastq_2", "run", "control", "quant_reading"])
        self.assertEqual(table["run"].tolist(), ["01"])
        self.assertEqual(table["quant_reading"].tolist(), ["1.50"])

    def test_missing_or_empty_fails_clearly(self):
        for path in (None, ""):
            with self.assertRaisesRegex(ValueError, "No samplesheet was provided"):
                preprocess.read_samplesheet(path)
        for text in ("", HEADER):
            with self.assertRaisesRegex(ValueError, "The samplesheet is empty"):
                preprocess.read_samplesheet(io.StringIO(text))


class CheckUniqueSamples(unittest.TestCase):

    def test_distinct_samples_pass(self):
        preprocess.check_unique_samples(samplesheet(paired("S1"), paired("S2")))

    def test_repeated_sample_fails_naming_it(self):
        with self.assertRaisesRegex(ValueError, "repeated: S1$"):
            preprocess.check_unique_samples(samplesheet(paired("S1"), paired("S2"), paired("S1", run="B")))


class SequencingType(unittest.TestCase):

    def test_paired_rows_stay_paired_end(self):
        self.assertEqual(preprocess.sequencing_type(samplesheet(paired("S1"), paired("S2")), "illumina_pe"), "illumina_pe")

    def test_any_row_without_reverse_reads_makes_illumina_single_end(self):
        self.assertEqual(preprocess.sequencing_type(samplesheet(paired("S1"), forward_only("S2")), "illumina_pe"), "illumina_se")

    def test_chosen_single_end_types_are_kept(self):
        for chosen in ("illumina_se", "pacbio", "iontorrent", "nanopore"):
            self.assertEqual(preprocess.sequencing_type(samplesheet(paired("S1")), chosen), chosen)

    def test_unset_means_illumina_paired_end(self):
        self.assertEqual(preprocess.sequencing_type(samplesheet(paired("S1")), None), "illumina_pe")


class CheckDecontam(unittest.TestCase):

    def test_off_needs_nothing(self):
        for decontam in (None, "none"):
            preprocess.check_decontam(samplesheet(paired("S1")), decontam)

    def test_controls_or_quantities_are_enough(self):
        preprocess.check_decontam(samplesheet(paired("S1", control="sample"), paired("NEG", control="control")), "decontaminate")
        preprocess.check_decontam(samplesheet(paired("S1", quant="2.1")), "notcontaminant")

    def test_neither_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "Decontam needs negative controls or DNA quantities"):
            preprocess.check_decontam(samplesheet(paired("S1", control="sample")), "decontaminate")


class CheckMetadataIds(unittest.TestCase):

    def test_every_sample_present_passes(self):
        metadata = pd.DataFrame({"ID": ["S1 ", "S2", "S3"], "treatment": ["a", "b", "a"]})
        preprocess.check_metadata_ids(samplesheet(paired("S1"), paired("S2")), metadata)

    def test_missing_sample_fails_naming_it(self):
        metadata = pd.DataFrame({"ID": ["S1"], "treatment": ["a"]})
        with self.assertRaisesRegex(ValueError, "Missing: S2$"):
            preprocess.check_metadata_ids(samplesheet(paired("S1"), paired("S2")), metadata)


class TaxonomyParams(unittest.TestCase):

    def test_unticked_box_drops_prefilled_pickers(self):
        params = {"use_custom_taxonomy": False, "dada_ref_tax_custom": "s3://refs/x.fa.gz", "dada_ref_taxonomy": "silva=138.2"}
        self.assertEqual(preprocess.taxonomy_params(params), {"dada_ref_tax_custom": None, "dada_ref_tax_custom_sp": None})

    def test_custom_with_species_file_replaces_the_named_database(self):
        params = {"use_custom_taxonomy": True, "dada_ref_tax_custom": "s3://refs/x.fa.gz", "dada_ref_tax_custom_sp": "s3://refs/sp.fa.gz"}
        self.assertEqual(preprocess.taxonomy_params(params), {"dada_ref_taxonomy": None})

    def test_custom_without_species_file_skips_species_assignment(self):
        params = {"use_custom_taxonomy": True, "dada_ref_tax_custom": "s3://refs/x.fa.gz"}
        self.assertEqual(preprocess.taxonomy_params(params), {"dada_ref_taxonomy": None, "skip_dada_addspecies": True})

    def test_ticked_box_without_file_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "no DADA2 Custom Taxonomy file was picked"):
            preprocess.taxonomy_params({"use_custom_taxonomy": True})


if __name__ == "__main__":
    unittest.main()
