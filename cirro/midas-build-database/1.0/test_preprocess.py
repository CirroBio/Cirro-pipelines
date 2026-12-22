"""Offline tests: `python test_preprocess.py` needs pandas but not the Cirro SDK."""
import io
import unittest

import preprocess

HEADER = "genome,species,fasta,representative\r\n"


class RequireRows(unittest.TestCase):

    def test_missing_or_empty_table_fails(self):
        for table in (None, io.StringIO(""), io.StringIO(HEADER)):
            with self.assertRaisesRegex(ValueError, "no rows"):
                preprocess.require_rows(table, "no rows")

    def test_one_row_passes(self):
        preprocess.require_rows(io.StringIO(HEADER + "g1,Rothia sp.,s3://b/g1.fa,\r\n"), "no rows")


if __name__ == "__main__":
    unittest.main()
