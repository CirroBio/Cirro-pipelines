"""Offline tests for the nf-core/raredisease 4.0.0 preprocess.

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
    spec = importlib.util.spec_from_file_location("raredisease_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "sample,lane,fastq_1,fastq_2,bam,bai,cram,crai,sex,phenotype,paternal_id,maternal_id,case_id\r\n"
BASE = "s3://refs/raredisease/4.0.0/"
D = "s3://b/datasets/d1/data"

TRIO = (
    f"kid,,{D}/kid_L1_R1.fastq.gz,{D}/kid_L1_R2.fastq.gz,,,,,1,2,dad,mom,fam1\r\n"
    f"kid,,{D}/kid_L2_R1.fastq.gz,{D}/kid_L2_R2.fastq.gz,,,,,1,2,dad,mom,fam1\r\n"
    f"dad,,,,{D}/dad.bam,{D}/dad.bam.bai,,,1,1,,,fam1\r\n"
    f"mom,,,,,,{D}/mom.cram,{D}/mom.cram.crai,2,1,0,0,fam1\r\n"
)


def table(text):
    return preprocess.read_table(io.StringIO(HEADER + text))


def prepare(text):
    return preprocess.prepare_samplesheet(table(text))


class ReadTable(unittest.TestCase):

    def test_missing_or_empty_reads_as_empty(self):
        for path in (None, "", io.StringIO("")):
            self.assertTrue(preprocess.read_table(path).empty)

    def test_values_stay_text(self):
        self.assertEqual(table(f"01,,,,{D}/a.bam,{D}/a.bai,,,1,2,,,01\r\n")["sample"].tolist(), ["01"])


class PrepareSamplesheet(unittest.TestCase):

    def test_empty_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "table is empty"):
            preprocess.prepare_samplesheet(pd.DataFrame())

    def test_trio(self):
        sheet = prepare(TRIO)
        self.assertEqual(sheet.columns.tolist(), preprocess.SAMPLESHEET_COLUMNS)
        self.assertEqual(sheet["lane"].tolist(), ["1", "2", "", ""])
        self.assertEqual(sheet["paternal_id"].tolist(), ["dad", "dad", "0", "0"])
        self.assertEqual(sheet["maternal_id"].tolist(), ["mom", "mom", "0", "0"])

    def test_unused_read_columns_are_dropped(self):
        sheet = prepare(f"a,,,,{D}/a.bam,{D}/a.bai,,,2,2,,,c1\r\n")
        self.assertEqual(
            sheet.columns.tolist(),
            ["sample", "bam", "bai", "sex", "phenotype", "paternal_id", "maternal_id", "case_id"],
        )

    def test_lanes_are_numbered_around_given_ones(self):
        sheet = prepare(
            f"a,2,{D}/a1_R1.fq.gz,{D}/a1_R2.fq.gz,,,,,2,2,,,c1\r\n"
            f"a,,{D}/a2_R1.fq.gz,{D}/a2_R2.fq.gz,,,,,2,2,,,c1\r\n"
            f"a,,{D}/a3_R1.fq.gz,{D}/a3_R2.fq.gz,,,,,2,2,,,c1\r\n"
        )
        self.assertEqual(sheet["lane"].tolist(), ["2", "1", "3"])

    def test_repeated_lane_fails(self):
        with self.assertRaisesRegex(ValueError, "same lane"):
            prepare(
                f"a,1,{D}/a1_R1.fq.gz,,,,,,2,2,,,c1\r\n"
                f"a,1,{D}/a2_R1.fq.gz,,,,,,2,2,,,c1\r\n"
            )

    def test_one_read_source_per_row(self):
        with self.assertRaisesRegex(ValueError, "exactly one"):
            prepare(f"a,,{D}/a_R1.fq.gz,,{D}/a.bam,{D}/a.bai,,,2,2,,,c1\r\n")
        with self.assertRaisesRegex(ValueError, "exactly one"):
            prepare("a,,,,,,,,2,2,,,c1\r\n")

    def test_alignment_needs_its_index(self):
        with self.assertRaisesRegex(ValueError, "needs its index"):
            prepare(f"a,,,,,,{D}/a.cram,,2,2,,,c1\r\n")
        with self.assertRaisesRegex(ValueError, "only for BAM rows"):
            prepare(f"a,,,,,{D}/a.bai,{D}/a.cram,{D}/a.crai,2,2,,,c1\r\n")

    def test_fastq_only_columns(self):
        with self.assertRaisesRegex(ValueError, "lane is only for FASTQ"):
            prepare(f"a,1,,,{D}/a.bam,{D}/a.bai,,,2,2,,,c1\r\n")

    def test_rows_of_a_sample_agree(self):
        with self.assertRaisesRegex(ValueError, "disagree on phenotype"):
            prepare(
                f"a,,{D}/a1_R1.fq.gz,,,,,,2,2,,,c1\r\n"
                f"a,,{D}/a2_R1.fq.gz,,,,,,2,1,,,c1\r\n"
            )

    def test_one_case_per_run(self):
        with self.assertRaisesRegex(ValueError, r"several cases \(c1, c2\)"):
            prepare(
                f"a,,,,{D}/a.bam,{D}/a.bai,,,1,2,,,c1\r\n"
                f"b,,,,{D}/b.bam,{D}/b.bai,,,1,2,,,c2\r\n"
            )

    def test_parent_must_be_another_sample_in_the_table(self):
        with self.assertRaisesRegex(ValueError, "'dad' is not a sample in the table"):
            prepare(f"kid,,,,{D}/k.bam,{D}/k.bai,,,1,2,dad,,c1\r\n")
        with self.assertRaisesRegex(ValueError, "names the sample itself"):
            prepare(f"kid,,,,{D}/k.bam,{D}/k.bai,,,1,2,,kid,c1\r\n")


class ReferenceFiles(unittest.TestCase):

    def test_reference_params_sit_under_the_base(self):
        params = preprocess.reference_params(BASE)
        self.assertEqual(params["bwamem2"], "s3://refs/raredisease/4.0.0/bwamem2/")
        self.assertEqual(params["vep_cache"], "s3://refs/raredisease/4.0.0/vep_cache/")
        self.assertTrue(all(value.startswith(BASE) for value in params.values()))
        self.assertNotIn("//", "".join(value.removeprefix("s3://") for value in params.values()))

    def test_vcfanno_resources_list_each_file_and_index(self):
        lines = preprocess.vcfanno_resources(BASE).splitlines()
        self.assertEqual(len(lines), 6)
        self.assertEqual(lines[1], lines[0] + ".tbi")
        named = [line.rsplit("/", 1)[1] for line in lines if not line.endswith(".tbi")]
        for name in named:
            self.assertIn(f'file="{name}"', preprocess.VCFANNO_TOML)

    def test_plugin_files_use_placeholders_without_spliceai(self):
        csv = pd.read_csv(io.StringIO(preprocess.vep_plugin_files(BASE, {})))
        self.assertEqual(csv.columns.tolist(), ["vep_files"])
        self.assertIn(BASE + "vep_plugin_files/spliceai_snv.vcf.gz.tbi", csv["vep_files"].tolist())
        self.assertEqual(len(csv), 6)

    def test_plugin_files_take_the_users_spliceai(self):
        spliceai = {"spliceai_snv": f"{D}/spliceai_snv.vcf.gz", "spliceai_indel": f"{D}/spliceai_indel.vcf.gz"}
        files = pd.read_csv(io.StringIO(preprocess.vep_plugin_files(BASE, spliceai)))["vep_files"].tolist()
        self.assertIn(f"{D}/spliceai_indel.vcf.gz.tbi", files)
        self.assertFalse(any("spliceai" in uri and uri.startswith(BASE) for uri in files))

    def test_one_spliceai_file_fails(self):
        with self.assertRaisesRegex(ValueError, "both SpliceAI files"):
            preprocess.vep_plugin_files(BASE, {"spliceai_snv": f"{D}/spliceai_snv.vcf.gz"})

    def test_svdb_and_mobile_element_tables(self):
        svdb = pd.read_csv(io.StringIO(preprocess.svdb_query_dbs(BASE)))
        self.assertEqual(svdb.loc[0, "out_freq_info_key"], "gnomad_svAF")
        mobile = pd.read_csv(io.StringIO(preprocess.mobile_element_references(BASE)), sep="\t")
        self.assertEqual(mobile["type"].tolist(), ["ALU", "HERV", "L1", "SVA"])
        self.assertEqual(mobile.loc[2, "path"], BASE + "mobile_elements/grch38_l1.bed")


class SexSource(unittest.TestCase):

    def samplesheet(self, *sexes):
        return pd.DataFrame({"sample": [f"s{i}" for i in range(len(sexes))], "sex": sexes})

    def test_missing_sex_is_estimated(self):
        self.assertEqual(preprocess.sex_source(self.samplesheet("1", "0"), []), "auto")

    def test_blank_sex_is_written_as_unknown(self):
        table = pd.DataFrame([{"sample": "s1", "bam": f"{D}/a.bam", "bai": f"{D}/a.bai", "sex": "", "phenotype": "2", "case_id": "c"}])
        self.assertEqual(list(preprocess.prepare_samplesheet(table)["sex"]), ["0"])

    def test_known_sexes_allow_skipping_ngsbits(self):
        self.assertEqual(preprocess.sex_source(self.samplesheet("1", "2"), ["ngsbits"]), "samplesheet")

    def test_missing_sex_needs_ngsbits(self):
        for sex in ("0", "other"):
            with self.assertRaisesRegex(ValueError, "Male or Female for s1, .*ngs-bits"):
                preprocess.sex_source(self.samplesheet("1", sex), ["ngsbits"])


class AnalysisParams(unittest.TestCase):

    def test_wgs_defaults(self):
        params = preprocess.analysis_params({"analysis_type": "wgs", "skip_tools": []})
        self.assertEqual(params["skip_tools"], "germlinecnvcaller,gens")
        self.assertEqual(params["skip_subworkflows"], "me_annotation,generate_clinical_set")
        self.assertIsNone(params["run_mt_for_wes"])
        self.assertIsNone(params["vep_filters"])
        self.assertIsNone(params["cadd_resources"])

    def test_gene_list_keeps_the_clinical_set(self):
        params = preprocess.analysis_params({"analysis_type": "wgs", "vep_filters": f"{D}/genes.txt"})
        self.assertEqual(params["skip_subworkflows"], "me_annotation")
        self.assertEqual(params["vep_filters"], f"{D}/genes.txt")

    def test_user_skips_come_first_and_are_not_repeated(self):
        for skip_tools in (["tiddit", "gens"], "tiddit,gens"):
            params = preprocess.analysis_params({"analysis_type": "wgs", "skip_tools": skip_tools})
            self.assertEqual(params["skip_tools"], "tiddit,gens,germlinecnvcaller")

    def test_wes_needs_a_target_bed(self):
        with self.assertRaisesRegex(ValueError, "Target BED"):
            preprocess.analysis_params({"analysis_type": "wes"})
        params = preprocess.analysis_params({"analysis_type": "wes", "target_bed": f"{D}/t.bed", "run_mt_for_wes": True})
        self.assertTrue(params["run_mt_for_wes"])

    def test_mito_drops_a_leftover_target_bed(self):
        params = preprocess.analysis_params({"analysis_type": "mito", "target_bed": f"{D}/t.bed", "run_mt_for_wes": True})
        self.assertIsNone(params["target_bed"])
        self.assertIsNone(params["run_mt_for_wes"])

    def test_cadd_folders(self):
        params = preprocess.analysis_params({"analysis_type": "wgs", "cadd_resources": f"{D}/cadd", "cadd_prescored": f"{D}/pre/"})
        self.assertEqual(params["cadd_resources"], f"{D}/cadd/")
        self.assertEqual(params["cadd_prescored"], f"{D}/pre/")
        with self.assertRaisesRegex(ValueError, "annotation folder"):
            preprocess.analysis_params({"analysis_type": "wgs", "cadd_prescored": f"{D}/pre/"})


if __name__ == "__main__":
    unittest.main()
