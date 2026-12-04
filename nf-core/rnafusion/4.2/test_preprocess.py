"""Offline tests for the nf-core/rnafusion 4.2 preprocess.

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
    spec = importlib.util.spec_from_file_location("rnafusion_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

HEADER = "sample,fastq_1,fastq_2,strandedness\r\n"


class ReadSamplesheet(unittest.TestCase):

    def test_values_stay_text(self):
        samplesheet = preprocess.read_samplesheet(io.StringIO(HEADER + "01,s3://b/data/01_R1.fastq.gz,,\r\n"))
        self.assertEqual(samplesheet["sample"].tolist(), ["01"])
        self.assertEqual(samplesheet["fastq_2"].tolist(), [""])

    def test_missing_or_empty_fails_clearly(self):
        for path in (None, ""):
            with self.assertRaisesRegex(ValueError, "No samplesheet was provided"):
                preprocess.read_samplesheet(path)
        for text in ("", HEADER):
            with self.assertRaisesRegex(ValueError, "The samplesheet is empty"):
                preprocess.read_samplesheet(io.StringIO(text))


class FillStrandedness(unittest.TestCase):

    def test_blank_becomes_unknown_and_set_values_are_kept(self):
        samplesheet = pd.DataFrame({"sample": ["A", "B"], "strandedness": ["", "reverse"]})
        self.assertEqual(preprocess.fill_strandedness(samplesheet)["strandedness"].tolist(), ["unknown", "reverse"])

    def test_missing_column_is_added(self):
        filled = preprocess.fill_strandedness(pd.DataFrame({"sample": ["A"]}))
        self.assertEqual(filled["strandedness"].tolist(), ["unknown"])


class ToolParams(unittest.TestCase):

    def test_everything_on(self):
        params = preprocess.tool_params(["starfusion", "arriba"], True, True, True)
        self.assertEqual(params["tools"], "arriba,starfusion,fusionreport,fusioninspector,fastp,salmon")
        self.assertIsNone(params["skip_vis"])
        self.assertIsNone(params["skip_qc"])

    def test_reports_and_qc_off_skip_their_steps(self):
        params = preprocess.tool_params(["fusioncatcher"], False, False, False)
        self.assertEqual(params, {"tools": "fusioncatcher", "skip_vis": True, "skip_qc": True})

    def test_no_detector_fails_clearly(self):
        for detectors in (None, []):
            with self.assertRaisesRegex(ValueError, "at least one fusion detection tool"):
                preprocess.tool_params(detectors, True, False, True)

    def test_unknown_tool_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, "Unknown fusion detection tools: all"):
            preprocess.tool_params(["arriba", "all"], True, False, True)


if __name__ == "__main__":
    unittest.main()
