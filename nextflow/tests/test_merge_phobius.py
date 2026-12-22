#!/usr/bin/env python3
"""test_merge_phobius.py -- the header line of phobius.pl is not merged as a protein.

Usage: python3 nextflow/tests/test_merge_phobius.py
"""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "bin" / "merge_phobius.py"
# phobius.pl 1.01 really prints this ("SEQENCE", and a space before "ID").
HEADER = "SEQENCE ID                     TM SP PREDICTION\n"
ROWS = ("F1_000001-T1                    2  0 i7-29o35-57i\n"
        "F1_000002-T1                    0  Y n3-14c19/20o\n"
        "F1_000003-T1                    0  0 o\n")


class MergePhobius(unittest.TestCase):
    def merge(self, header):
        with tempfile.TemporaryDirectory() as d:
            f, out = Path(d, "F1.phobius.short.txt.gz"), Path(d, "out.csv")
            with gzip.open(f, "wt") as fh:
                fh.write(header + ROWS)
            subprocess.run([sys.executable, str(SCRIPT), str(f), "-o", str(out)],
                           check=True, stderr=subprocess.DEVNULL)
            with open(out) as fh:
                return list(csv.reader(fh))[1:]

    def test_header_is_skipped(self):
        want = [["F1", "F1_000001-T1", "2", "N", "i7-29o35-57i"],
                ["F1", "F1_000002-T1", "0", "Y", "n3-14c19/20o"]]
        self.assertEqual(self.merge(HEADER), want)
        self.assertEqual(self.merge("SEQENCE_ID  TM  SP  Prediction\n"), want)   # stub header


if __name__ == "__main__":
    unittest.main()
