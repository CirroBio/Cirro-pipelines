"""Offline tests for the wf-clone-validation preprocess script.

preprocess.py imports the Cirro SDK only when it runs, so this is a plain
`python test_preprocess.py` that needs nothing else.
"""
import importlib.util
import unittest
from pathlib import Path


def _load_preprocess():
    path = Path(__file__).with_name("preprocess.py")
    spec = importlib.util.spec_from_file_location("wf_clone_validation_preprocess", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = _load_preprocess()

READS = "s3://bucket/datasets/reads-1/data/"


class FakeLogger:
    def info(self, *args):
        pass


class FakeDataset:

    def __init__(self, params):
        self.params = dict(params)
        self.logger = FakeLogger()

    def add_param(self, name, value, overwrite=False):
        if name in self.params and not overwrite:
            raise ValueError(f"{name} already set")
        self.params[name] = value

    def remove_param(self, name, force=False):
        del self.params[name]


class TestPreprocess(unittest.TestCase):

    def test_empty_params_are_dropped(self):
        ds = FakeDataset({"fastq": READS, "primers": "", "approx_size": 7000})
        preprocess.drop_empty_params(ds)
        self.assertEqual(ds.params, {"fastq": READS, "approx_size": 7000})

    def test_false_and_zero_are_kept(self):
        ds = FakeDataset({"fastq": READS, "large_construct": False, "trim_length": 0})
        preprocess.drop_empty_params(ds)
        self.assertEqual(ds.params["large_construct"], False)
        self.assertEqual(ds.params["trim_length"], 0)

    def test_fastq_keeps_one_trailing_slash(self):
        ds = FakeDataset({"fastq": READS})
        preprocess.end_fastq_with_slash(ds)
        self.assertEqual(ds.params["fastq"], READS)

    def test_fastq_gets_exactly_one_trailing_slash(self):
        for picked in ["s3://bucket/datasets/reads-1/data", "s3://bucket/datasets/reads-1/data//"]:
            ds = FakeDataset({"fastq": picked})
            preprocess.end_fastq_with_slash(ds)
            self.assertEqual(ds.params["fastq"], READS)

    def test_sample_and_sample_sheet_conflict(self):
        ds = FakeDataset({"sample": "pA", "sample_sheet": "s3://bucket/sheet.csv"})
        with self.assertRaises(ValueError):
            preprocess.check_sample_options(ds)

    def test_either_sample_option_alone_is_accepted(self):
        preprocess.check_sample_options(FakeDataset({"sample": "pA"}))
        preprocess.check_sample_options(FakeDataset({"sample_sheet": "s3://bucket/sheet.csv"}))
        preprocess.check_sample_options(FakeDataset({}))


if __name__ == "__main__":
    unittest.main()
