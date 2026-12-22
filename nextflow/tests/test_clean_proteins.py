"""Tests for bin/clean_proteins.py. Run: python3 -m unittest tests/test_clean_proteins.py (from nextflow/)."""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

TOOL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin", "clean_proteins.py")


def run(text, *args, gz=False):
    with tempfile.TemporaryDirectory() as d:
        src, dst, rep = (os.path.join(d, x) for x in ("in", "out", "rep"))
        with (gzip.open if gz else open)(src, "wt") as f:
            f.write(text)
        p = subprocess.run([sys.executable, TOOL, "-i", src, "-o", dst, "--report", rep] + list(args),
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if p.returncode:
            return p.returncode, p.stderr, None
        return 0, open(dst).read(), open(rep).read().splitlines()[1:]


class CleanProteins(unittest.TestCase):
    def test_trailing_removed_internal_recoded(self):
        rc, out, rep = run(">a desc one\nMK*L\nV*\n>b\nMKLV\n")
        self.assertEqual((rc, out), (0, ">a desc one\nMKXLV\n>b\nMKLV\n"))
        self.assertEqual(rep, ["a\t1\t1"])

    def test_stop_at_line_end_is_not_trailing(self):
        # the '*' ends a line, not the protein
        self.assertEqual(run(">a\nMK*\nLV\n")[1], ">a\nMKXLV\n")

    def test_remove_mode(self):
        self.assertEqual(run(">a\nM*K**\n", "--internal", "remove")[1], ">a\nMK\n")

    def test_star_in_header_kept_and_gzip_and_wrap(self):
        s = "M" * 60 + "KV"
        self.assertEqual(run(">a*b x*\n" + s + "\n", gz=True)[1], ">a*b x*\n" + "M" * 60 + "\nKV\n")

    def test_errors(self):
        for bad in ("", "MKV\n", ">a\n**\n", ">a\nMK\n>b\n"):
            self.assertNotEqual(run(bad)[0], 0, bad)


if __name__ == "__main__":
    unittest.main()
