"""Offline tests: `python test_preprocess.py` needs pandas but not the Cirro SDK."""
import io
import json
import unittest
from pathlib import Path

import preprocess

HEADER = "sample,fastq_1,fastq_2\r\n"
SHARED = {
    "database_source": "shared",
    "shared_database": "gtdb_r202",
    "shared_databases_base": "s3://refs/midas/",
}


class DatabaseFolder(unittest.TestCase):

    def test_shared(self):
        self.assertEqual(preprocess.database_folder(SHARED), "s3://refs/midas/gtdb-r202/")

    def test_custom_ends_in_one_slash(self):
        for picked in ("s3://b/datasets/1/data", "s3://b/datasets/1/data/"):
            params = {**SHARED, "database_source": "custom", "custom_database": picked}
            self.assertEqual(preprocess.database_folder(params), "s3://b/datasets/1/data/")

    def test_custom_needs_a_folder(self):
        with self.assertRaisesRegex(ValueError, "Select a Database Folder"):
            preprocess.database_folder({**SHARED, "database_source": "custom"})


class RequireRows(unittest.TestCase):

    def test_missing_or_empty_table_fails(self):
        for table in (None, io.StringIO(""), io.StringIO(HEADER)):
            with self.assertRaisesRegex(ValueError, "no rows"):
                preprocess.require_rows(table, "no rows")

    def test_one_row_passes(self):
        preprocess.require_rows(io.StringIO(HEADER + "A,s3://b/A_R1.fastq.gz,\r\n"), "no rows")


class MatchesConfig(unittest.TestCase):

    def test_every_shared_database_in_the_form_has_a_folder(self):
        form = json.loads(Path(__file__).with_name("process-form.json").read_text())
        options = form["form"]["properties"]["database"]["dependencies"]["source"]["oneOf"]
        offered = next(o["properties"]["shared_database"]["enum"] for o in options if "shared_database" in o["properties"])
        self.assertEqual(offered, list(preprocess.SHARED_DATABASES))

    def test_form_only_params_are_mapped(self):
        mapping = json.loads(Path(__file__).with_name("process-input.json").read_text())
        self.assertLessEqual(set(preprocess.FORM_ONLY_PARAMS), set(mapping))


if __name__ == "__main__":
    unittest.main()
