#!/usr/bin/env python3
"""Tests for bin/deepkoala_batch.py with a fake deepkoala command (no GPU, no model).
Run: python3.12 nextflow/tests/test_deepkoala_batch.py"""
import gzip
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "bin" / "deepkoala_batch.py"
# KO = K + sequence length; above threshold if the sequence starts with M. Logs what it was given.
FAKE = """#!{py}
import csv, sys
a = sys.argv
recs = open(a[a.index('-i') + 1]).read().split('>')[1:]
open({log!r}, 'w').write(''.join(recs))
w = csv.writer(open(a[a.index('-o') + 1], 'w', newline=''))
w.writerow(['name', 'predict_label', 'probability', 'threshold', 'annotate', 'description'])
for r in recs{drop}:
    n, s = r.split()
    w.writerow([n, 'K%05d' % len(s), 0.9, 0.5, '*' if s[0] == 'M' else '', 'an enzyme, odd [EC:1.1.1.1 2.-.-.-]'])
"""


class Batch(unittest.TestCase):
    def go(self, genomes, drop=""):
        d = Path(self.enterContext(tempfile.TemporaryDirectory()))
        fake = d / "fake"
        fake.write_text(FAKE.format(py=sys.executable, log=str(d / "log"), drop=drop))
        fake.chmod(0o755)
        rows = []
        for lt, text in genomes.items():
            with gzip.open(d / f"{lt}.fa.gz", "wt") as f:
                f.write(text)
            rows.append(f"{lt}\t{d}/{lt}.fa.gz\t{d}/out/{lt}.gz\n")
        (d / "m.tsv").write_text("".join(rows))
        p = subprocess.run([sys.executable, str(SCRIPT), "--manifest", str(d / "m.tsv"), "--release", "202612",
                            "--deepkoala", str(fake), "--tmp", str(d)], capture_output=True, text=True)
        out = {g: gzip.open(d / "out" / f"{g}.gz", "rt").read().splitlines()[1:]
               for g in genomes if (d / "out" / f"{g}.gz").exists()}
        return p, out, (d / "log").read_text().split() if (d / "log").exists() else []

    def test_dedup_and_order(self):
        p, out, log = self.go({"A": ">a2 x\nMKV*\n>a1\nLK\nVV\n", "B": ">b1\nmkv\n>b2\n*\n"})
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(log, ["0", "MKV", "1", "LKVV"])   # shared sequence sent once, final '*' gone
        tail = "\tan enzyme, odd\t1.1.1.1,2.-.-.-"
        self.assertEqual(out["A"], ["a2\tK00003\t0.9\t0.5\t1" + tail, "a1\tK00004\t0.9\t0.5\t0" + tail])
        self.assertEqual(out["B"], ["b1\tK00003\t0.9\t0.5\t1" + tail, "b2\t\t\t\t0\t\t"])

    def test_missing_result_fails_without_output(self):
        p, out, _ = self.go({"A": ">a\nMK\n>b\nMKV\n"}, drop="[1:]")
        self.assertNotEqual(p.returncode, 0)
        self.assertEqual(out, {})

    def test_duplicate_id_fails(self):
        self.assertNotEqual(self.go({"A": ">a\nMK\n>a\nMKV\n"})[0].returncode, 0)

    def merge(self, *lines):
        d = Path(self.enterContext(tempfile.TemporaryDirectory()))
        with gzip.open(d / "F1.deepkoala_202612.tsv.gz", "wt") as f:
            f.write("id_protein\tid_ko\tprobability\tthreshold\tabove_threshold\tdefinition\tenzyme_commission\n")
            f.writelines(l + "\n" for l in lines)
        (d / "files").write_text(f"{d}/F1.deepkoala_202612.tsv.gz\t0\t0\n")
        nf = SCRIPT.parent.parent
        p = subprocess.run([sys.executable, str(nf / "bin/duckdb_merge.py"), "--sql", str(nf / "sql/merge/deepkoala.sql"),
                            "--files", str(d / "files"), "--out", str(d / "o.parquet"), "--param", "RELEASE=202612"],
                           capture_output=True, text=True)
        rows = subprocess.run(["duckdb", "-csv", "-noheader", "-c", f"FROM '{d}/o.parquet'"],
                              capture_output=True, text=True).stdout.split("\n")[:-1]
        return p, rows

    @unittest.skipUnless(shutil.which("duckdb"), "duckdb not on PATH")
    def test_merge_sql(self):
        p, rows = self.merge("F1_1\tK00001\t0.9\t0.5\t1\tenz\t1.1.1.1", "F1_2\tK00002\t0.1\t0.5\t0\tx\t",
                             "F1_3\tK00003\t0.9\t0.5\t1\ty\t", "F1_4\t\t\t\t0\t\t")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(rows, ["F1,F1_1,K00001,0.9,0.5,enz,1.1.1.1,202612", "F1,F1_3,K00003,0.9,0.5,y,,202612"])
        self.assertNotEqual(self.merge("F1_1\tK00001\t0.9")[0].returncode, 0)   # cut-off line


if __name__ == "__main__":
    unittest.main()
