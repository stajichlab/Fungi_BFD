#!/usr/bin/env python3
"""Tests for bin/seqstore.py. Run: /usr/bin/python3.12 -m unittest tests/test_seqstore.py (needs duckdb, pyarrow)."""
import glob
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin")
FAKE = '''
class Renderer:
    def __init__(self, args): self.tag = args["tag"]
    def write(self, lt, prots, out):
        with open(f"{out}/{lt}.txt", "w") as f:
            f.write(f"{self.tag} {len(prots)}\\n")
            f.writelines(f"{p}\\t{v}\\n" for p, v in prots)
'''


def key(s):
    return hashlib.blake2b(s.encode(), digest_size=16).hexdigest()


class TestSeqstore(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        # a private copy of bin/ so the fake adapter is never in the repo
        os.makedirs(f"{self.d}/bin/seqstore_tools")
        with open(f"{BIN}/seqstore.py") as i, open(f"{self.d}/bin/seqstore.py", "w") as o:
            o.write(i.read())
        with open(f"{self.d}/bin/seqstore_tools/fake.py", "w") as o:
            o.write(FAKE)

    def tearDown(self):
        self.tmp.cleanup()

    def run_(self, *args, ok=True):
        r = subprocess.run([sys.executable, f"{self.d}/bin/seqstore.py", *map(str, args)], cwd=self.d,
                           capture_output=True, text=True)
        if ok:
            self.assertEqual(r.returncode, 0, r.stderr)
        else:
            self.assertNotEqual(r.returncode, 0)
        return r

    def genomes(self, name, gs):
        with open(f"{self.d}/{name}.in", "w") as m:
            for lt, prots in gs.items():
                p = f"{self.d}/{lt}.fa.gz"
                with gzip.open(p, "wt") as f:
                    for pid, s in prots:
                        f.write(f">{pid} desc\n{s}\n")
                m.write(f"{lt}\t{p}\n")
        self.run_("hash", "--genomes", f"{name}.in", "--out-prefix", name)

    def plan(self, *names, size=2):
        out = tempfile.mkdtemp(dir=self.d)
        self.run_("plan", "--seq-files", *[f"{n}.seq.tsv.gz" for n in names], "--store", "store",
                  "--chunk-size", size, "--out-dir", out)
        with open(f"{out}/plan.json") as f:
            return json.load(f), sorted(glob.glob(f"{out}/chunk_*.fa"))

    def search(self, fa, hit=lambda s: "W" in s, ident="v1", extra=(), ok=True):
        base = fa[:-3]
        with open(fa) as f, open(base + ".payload", "w") as o:
            lines = f.read().split("\n")
            for h, s in zip(lines[0::2], lines[1::2]):
                self.assertEqual(h[1:], key(s))
                if hit(s):
                    o.write(f"{h[1:]}\thit:{s}\n")
        with open(base + ".ident.json", "w") as o:
            json.dump({"tool": ident}, o)
        self.run_("pack", "--fasta", fa, "--payload", base + ".payload", "--out", base, *extra, ok=ok)
        return base

    def commit(self, bases, ok=True):
        return self.run_("commit", "--store", "store", "--rows", *[b + ".rows.parquet" for b in bases],
                         "--idents", *[b + ".ident.json" for b in bases], ok=ok)

    def expand(self, name):
        out = tempfile.mkdtemp(dir=self.d)
        self.run_("expand", "--tool", "fake", "--tool-args", '{"tag":"T"}', "--map", f"{name}.map.tsv.gz",
                  "--genomes", f"{name}.genomes.tsv", "--store", "store", "--out-dir", out, "--report", f"{out}/r")
        with open(f"{out}/r") as f:
            rep = {x.split("\t")[0]: x.split("\t")[1] for x in f.read().splitlines()[1:]}
        return out, rep

    G1 = {"A": [("a1", "MW"), ("a2", "MK"), ("a3", ""), ("a4", "MW")], "B": [("b1", "MK"), ("b2", "MWW*")]}

    def test_round_trip_and_reuse(self):
        self.genomes("s1", self.G1)
        plan, chunks = self.plan("s1")
        self.assertEqual((plan["distinct"], plan["to_compute"]), (3, 3))
        self.commit([self.search(c) for c in chunks])
        out, rep = self.expand("s1")
        self.assertEqual(rep, {"A": "written", "B": "written"})
        with open(f"{out}/A.txt") as f:
            self.assertEqual(f.read(), "T 4\na1\thit:MW\na2\t\na3\tNone\na4\thit:MW\n")
        with open(f"{out}/B.txt") as f:
            self.assertEqual(f.read(), "T 2\nb1\t\nb2\thit:MWW*\n")
        # a new genome: only its new sequence is searched, also when two slices share it
        self.genomes("s2", {"C": [("c1", "MW"), ("c2", "MNEW")]})
        self.genomes("s3", {"D": [("d1", "MNEW")]})
        plan, chunks = self.plan("s2", "s3")
        self.assertEqual((plan["in_store"], plan["to_compute"], len(chunks)), (1, 1, 1))
        self.assertEqual(self.expand("s2")[1], {"C": "incomplete"})
        self.commit([self.search(c) for c in chunks])
        self.assertEqual(self.expand("s2")[1], {"C": "written"})
        self.assertEqual(self.plan("s1", "s2", "s3")[0]["to_compute"], 0)

    def test_commit_retry_adds_nothing(self):
        self.genomes("s1", self.G1)
        b = [self.search(c) for c in self.plan("s1")[1]]
        self.commit(b)
        self.assertIn("already committed", self.commit(b).stderr)
        self.assertEqual(len(glob.glob(f"{self.d}/store/parts/*.parquet")), 1)

    def test_other_identity_is_refused(self):
        self.genomes("s1", self.G1)
        self.commit([self.search(c) for c in self.plan("s1")[1]])
        self.genomes("s2", {"C": [("c", "MNEW")]})
        self.commit([self.search(c, ident="v2") for c in self.plan("s2")[1]], ok=False)

    def test_pack_guards(self):
        self.genomes("s1", self.G1)
        c = self.plan("s1", size=10)[1][0]
        self.search(c, hit=lambda s: False, extra=("--min-seqs-with-hits", 3), ok=False)
        self.search(c, extra=("--require-all",), ok=False)
        self.search(c, hit=lambda s: True, extra=("--require-all",))
        with open(c, "a") as f:
            f.write(">deadbeef\nMM\n")
        self.run_("pack", "--fasta", c, "--payload", c[:-3] + ".payload", "--out", c[:-3], ok=False)

    def test_key_len_and_bad_genomes(self):
        self.genomes("s1", {"A": [("a1", "MKKA"), ("a2", "MKKC")], "E": []})
        self.run_("hash", "--genomes", "s1.in", "--out-prefix", "n", "--key-len", 3)
        self.assertEqual(self.plan("n")[0]["distinct"], 1)
        self.assertEqual(self.expand("n")[1]["E"], "no_output_no_proteins")
        with open(f"{self.d}/E.fa.gz", "w") as f:
            f.write("not gzip")
        self.run_("hash", "--genomes", "s1.in", "--out-prefix", "n")
        self.assertEqual(self.expand("n")[1]["E"], "no_output_unreadable")


if __name__ == "__main__":
    unittest.main()
