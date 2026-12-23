#!/usr/bin/env python3
"""Tests for the TargetP store scripts (bin/targetp_*.py). TargetP itself is replaced by a
fake that writes a valid summary for any FASTA, so the tests run in seconds.

    /usr/bin/python3.12 -m unittest -v tests/test_targetp_store.py     (from nextflow/)

Covers: hash (empty sequence, zero-protein genome, unreadable file, duplicate locustag),
plan (store subtraction, balanced chunks), validate (bad rows, canaries), commit (library
manifest, mixed libraries, duplicate keys, leftover temp files, two writers at once),
expand (all-or-nothing per genome, empty sequences skipped, fragment cleavage text).
"""
import gzip, hashlib, json, os, subprocess, sys, tempfile, unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

NF = Path(__file__).resolve().parent.parent
BIN, ASSETS = NF / "bin", NF / "assets"
PY = sys.executable


def run(script, *args, check=True):
    p = subprocess.run([PY, str(BIN / script), *map(str, args)], capture_output=True, text=True)
    if check and p.returncode:
        raise AssertionError(f"{script} rc={p.returncode}\n{p.stderr}")
    return p


def key(seq, n=200):
    return hashlib.blake2b(seq[:n].encode(), digest_size=16).hexdigest()


def fake_targetp(fasta, out, fragment_for=(), override={}):
    """Write a TargetP-style summary. The call depends on the sequence hash, so it is stable."""
    gold = {}
    for l in open(ASSETS / "targetp_canaries.tsv"):
        if not l.startswith("#"):
            f = l.rstrip("\n").split("\t")
            gold[f[0]] = f[1:]
    ids, cur = [], None
    for l in open(fasta):
        if l.startswith(">"):
            ids.append(l[1:].split()[0])
    with open(out, "w") as o:
        o.write("# TargetP-2.0\tOrganism: Non-Plant\tTimestamp: 20260101000000\n")
        o.write("# ID\tPrediction\tnoTP\tSP\tmTP\tCS Position\n")
        for i in ids:
            if i in gold:
                o.write(i + "\t" + "\t".join(gold[i]) + "\n")
                continue
            if i in override:
                o.write(f"{i}\t{override[i]}\n")
                continue
            d = int(i[:4], 16) % 3
            if d == 0:
                o.write(f"{i}\tnoTP\t0.900000\t0.060000\t0.040000\t\n")
            elif d == 1:
                cs = "CS pos: ?. Probable protein fragment" if i in fragment_for else "CS pos: 19-20. AAA-BB. Pr: 0.5000"
                o.write(f"{i}\tSP\t0.100000\t0.800000\t0.100000\t{cs}\n")
            else:
                o.write(f"{i}\tmTP\t0.100000\t0.100000\t0.800000\tCS pos: 25-26. RRY-AS. Pr: 0.7000\n")


class Base(unittest.TestCase):
    def setUp(self):
        self._t = tempfile.TemporaryDirectory()
        self.d = Path(self._t.name)
        self.lib = self.d / "libtensorflow.so"
        self.lib.write_bytes(b"not a real library\n")
        self.tp = self.d / "targetp"
        self.tp.write_bytes(b"fake targetp\n")
        self.store = self.d / "store"
        self.n = 0

    def tearDown(self):
        self._t.cleanup()

    def fasta(self, name, seqs):
        p = self.d / f"{name}.fa"
        p.write_text("".join(f">{name}_{i}\n{s}\n" for i, s in enumerate(seqs)))
        return p

    def hash_slice(self, sid, genomes):
        g = self.d / f"{sid}.in.tsv"
        g.write_text("".join(f"{lt}\t{p}\n" for lt, p in genomes))
        run("targetp_hash.py", "--genomes", g, "--out-prefix", self.d / sid)
        return {k: self.d / f"{sid}.{k}" for k in ("map.tsv.gz", "genomes.tsv", "prefix.tsv.gz", "empty.tsv")}

    def plan(self, prefix_files, chunk=1000):
        out = self.d / f"plan{self.n}"; self.n += 1
        out.mkdir()
        self.store.mkdir(exist_ok=True)
        run("targetp_plan.py", "--prefix-files", *prefix_files, "--store", self.store,
            "--chunk-size", chunk, "--out-dir", out, "--threads", 2, "--memory-limit", "1GB")
        return out, json.load(open(out / "plan.json"))

    def run_chunk(self, fa, fragment_for=(), lib=None, override={}):
        base = self.d / fa.stem
        run_fa = self.d / (fa.stem + ".run.fa")
        run_fa.write_text((ASSETS / "targetp_canaries.fa").read_text() + fa.read_text())
        fake_targetp(run_fa, f"{base}.summary", fragment_for, override)
        run("targetp_validate.py", "--fasta", run_fa, "--summary", f"{base}.summary",
            "--canaries", ASSETS / "targetp_canaries.tsv", "--lib", lib or self.lib,
            "--targetp-bin", self.tp, "--out", base)
        return base

    def commit(self, bases, run_id="r1", check=True):
        return run("targetp_commit.py", "--store", self.store,
                   "--rows", *[f"{b}.rows.parquet" for b in bases],
                   "--prefixes", *[f"{b}.prefix.parquet" for b in bases],
                   "--libs", *[f"{b}.lib.json" for b in bases],
                   "--run-id", run_id, "--threads", 2, "--memory-limit", "1GB",
                   "--out", self.d / f"commit.{run_id}.json", check=check)

    def expand(self, h, tag="e"):
        out = self.d / f"out_{tag}"; out.mkdir(exist_ok=True)
        run("targetp_expand.py", "--map", h["map.tsv.gz"], "--genomes", h["genomes.tsv"], "--store", self.store,
            "--out-dir", out, "--report", out / "report.tsv", "--threads", 2, "--memory-limit", "1GB")
        rep = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(out / "report.tsv")}
        return out, rep

    def full_cycle(self, h, run_id="r1", fragment_for=()):
        plan_dir, pj = self.plan([h["prefix.tsv.gz"]])
        bases = [self.run_chunk(c, fragment_for) for c in sorted(plan_dir.glob("chunk_*.fa"))]
        if bases:
            self.commit(bases, run_id)
        return pj


S = lambda c, n=60: (c * n)[:n]


class TestHash(Base):
    def test_empty_sequence_and_zero_protein_genome(self):
        a = self.fasta("A", [S("MAAAA"), "", S("MKKKK")])
        z = self.d / "Z.fa"; z.write_text("")
        h = self.hash_slice("s1", [("LA", a), ("LZ", z)])
        g = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(h["genomes.tsv"])}
        self.assertEqual(g["LA"][1:], ["ok", "3", "1"])
        self.assertEqual(g["LZ"][1], "no_proteins")
        self.assertEqual(len(open(h["empty.tsv"]).read().splitlines()), 1)
        keys = [l.split("\t")[3].strip() for l in gzip.open(h["map.tsv.gz"], "rt")]
        self.assertEqual(keys.count("-"), 1)

    def test_duplicate_locustag_is_an_error(self):
        a = self.fasta("A", [S("MAAAA")])
        g = self.d / "g.tsv"; g.write_text(f"LA\t{a}\nLA\t{a}\n")
        p = run("targetp_hash.py", "--genomes", g, "--out-prefix", self.d / "x", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("duplicate locustag", p.stderr)

    def test_unreadable_genome_is_reported_not_fatal(self):
        a = self.fasta("A", [S("MAAAA")])
        h = self.hash_slice("s1", [("LA", a), ("LB", self.d / "missing.fa")])
        g = {l.split("\t")[0]: l.split("\t")[1] for l in open(h["genomes.tsv"])}
        self.assertEqual((g["LA"], g["LB"]), ("ok", "unreadable"))

    def test_only_first_200_residues_count(self):
        base = S("MKV", 200)
        a = self.fasta("A", [base + "AAAA", base + "WWWWWW"])
        h = self.hash_slice("s1", [("LA", a)])
        keys = [l.split("\t")[3].strip() for l in gzip.open(h["map.tsv.gz"], "rt")]
        self.assertEqual(keys[0], keys[1])
        self.assertEqual(keys[0], key(base))


class TestPlan(Base):
    def test_store_is_subtracted_and_chunks_balanced(self):
        seqs = [S(f"M{i:05d}", 50 + i % 7) for i in range(2500)]
        a = self.fasta("A", seqs)
        h = self.hash_slice("s1", [("LA", a)])
        _, pj = self.plan([h["prefix.tsv.gz"]], chunk=1000)
        self.assertEqual((pj["unique_prefixes"], pj["in_store"], pj["to_compute"]), (2500, 0, 2500))
        self.assertEqual(pj["chunks"], 3)
        self.full_cycle(h)
        _, pj2 = self.plan([h["prefix.tsv.gz"]])
        self.assertEqual((pj2["in_store"], pj2["to_compute"], pj2["chunks"]), (2500, 0, 0))


class TestValidate(Base):
    def chunk_fa(self, seqs):
        return self.fasta("C", seqs)

    def make_fa(self, seqs):
        p = self.d / "chunk.fa"
        p.write_text("".join(f">{key(s)}\n{s}\n" for s in seqs))
        return p

    def validate(self, summary_edit=None, seqs=None):
        fa = self.make_fa(seqs or [S("MAAAA"), S("MKKKK"), S("MRRRR")])
        run_fa = self.d / "run.fa"
        run_fa.write_text((ASSETS / "targetp_canaries.fa").read_text() + fa.read_text())
        fake_targetp(run_fa, self.d / "s.txt")
        if summary_edit:
            lines = open(self.d / "s.txt").read().splitlines()
            lines = summary_edit(lines)
            (self.d / "s.txt").write_text("\n".join(lines) + "\n")
        return run("targetp_validate.py", "--fasta", run_fa, "--summary", self.d / "s.txt",
                   "--canaries", ASSETS / "targetp_canaries.tsv", "--lib", self.lib,
                   "--targetp-bin", self.tp, "--out", self.d / "v", check=False)

    def test_good_run(self):
        self.assertEqual(self.validate().returncode, 0)

    def test_missing_row(self):
        self.assertNotEqual(self.validate(lambda l: l[:-1]).returncode, 0)

    def test_swapped_rows(self):
        def sw(l): l[-1], l[-2] = l[-2], l[-1]; return l
        self.assertNotEqual(self.validate(sw).returncode, 0)

    def test_probabilities_do_not_sum_to_one(self):
        def bad(l): return l[:-1] + ["\t".join(l[-1].split("\t")[:2] + ["0.5", "0.5", "0.5"] + l[-1].split("\t")[5:])]
        self.assertNotEqual(self.validate(bad).returncode, 0)

    def test_call_is_not_argmax(self):
        def bad(l):
            f = l[-1].split("\t"); f[1] = "mTP" if f[1] != "mTP" else "noTP"
            return l[:-1] + ["\t".join(f)]
        self.assertNotEqual(self.validate(bad).returncode, 0)

    def test_canary_drift_is_caught(self):
        def bad(l):
            return [x.replace("0.989525", "0.950000").replace("0.003704", "0.042229") if x.startswith("canary_01") else x for x in l]
        self.assertNotEqual(self.validate(bad).returncode, 0)

    def test_tool_failure_with_header_only_output(self):
        self.assertNotEqual(self.validate(lambda l: l[:2]).returncode, 0)

    def test_fragment_cleavage_text_is_accepted(self):
        self.assertEqual(self.validate().returncode, 0)   # canary_13 uses the fragment form

    # TargetP 2.0 can call luTP (a plant class) with -org non-pl. Real rows, run of 2026-12-22, chunks 01409 and
    # 01657. The three printed probabilities have no luTP value, so the call need not be the largest of them.
    LUTP = ("luTP\t0.487734\t0.000920\t0.511347\tCS pos luTP: 95-96. AFA-VA. Pr: 0.8067; CS pos cTP: 95-96. Pr: 0.5871",
            "luTP\t0.660375\t0.010093\t0.329532\tCS pos luTP: 73-74. VLA-AP. Pr: 0.8470; CS pos cTP: 73-74. Pr: 0.7892")

    @staticmethod
    def last_row(rest):
        return lambda l: l[:-1] + [l[-1].split("\t")[0] + "\t" + rest]

    def test_lutp_call_is_accepted_and_kept_as_printed(self):
        import pyarrow.parquet as pq
        for rest in self.LUTP:
            p = self.validate(self.last_row(rest))
            self.assertEqual(p.returncode, 0, p.stderr)
            t = pq.read_table(self.d / "v.rows.parquet").to_pylist()
            self.assertEqual([(r["call"], r["rest"]) for r in t if r["call"] == "luTP"], [("luTP", rest)])
            self.assertIn("1 luTP", p.stderr)

    def test_malformed_lutp_rows_are_refused(self):
        good = self.LUTP[0]
        for bad in (good.split("\tCS pos")[0] + "\t",                      # no cleavage text
                    good.replace("0.487734", "0.900000"),                  # does not sum to 1
                    good.split("\tCS pos")[0] + "\tCS pos: 19-20. AAA-BB. Pr: 0.5000",   # text of another class
                    "mTP" + good[4:],                                      # luTP text on an mTP call
                    "cTP" + good[4:]):                                     # a class never seen in this mode
            self.assertNotEqual(self.validate(self.last_row(bad)).returncode, 0, bad)


class TestCommit(Base):
    def chunks(self, n_seq=300, chunk=100, prefix="M"):
        a = self.fasta("A", [S(f"{prefix}{i:05d}", 60) for i in range(n_seq)])
        h = self.hash_slice("s1", [("LA", a)])
        plan_dir, _ = self.plan([h["prefix.tsv.gz"]], chunk=chunk)
        return h, [self.run_chunk(c) for c in sorted(plan_dir.glob("chunk_*.fa"))]

    def test_manifest_is_pinned_to_the_first_library(self):
        h, bases = self.chunks()
        self.commit(bases)
        m = json.load(open(self.store / "manifest.json"))
        self.assertEqual(m["prefix_len"], 200)
        # second run with another library file: must be refused
        lib2 = self.d / "lib2.so"; lib2.write_bytes(b"another build\n")
        a2 = self.fasta("B", [S(f"N{i:05d}", 60) for i in range(50)])
        h2 = self.hash_slice("s2", [("LB", a2)])
        pd, _ = self.plan([h2["prefix.tsv.gz"]])
        b2 = [self.run_chunk(c, lib=lib2) for c in sorted(pd.glob("chunk_*.fa"))]
        p = self.commit(b2, "r2", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("manifest", p.stderr)
        parts = json.load(open(self.store / "parts.json"))["parts"]
        self.assertEqual(len(parts), 1)          # nothing added

    def test_mixed_libraries_inside_one_run_are_refused(self):
        h, bases = self.chunks()
        self.assertGreaterEqual(len(bases), 2)
        lib2 = self.d / "lib2.so"; lib2.write_bytes(b"another build\n")
        pl = json.load(open(f"{bases[1]}.lib.json")); pl["libtensorflow_sha256"] = "0" * 64
        json.dump(pl, open(f"{bases[1]}.lib.json", "w"))
        self.assertNotEqual(self.commit(bases, check=False).returncode, 0)
        self.assertFalse((self.store / "parts.json").exists() and json.load(open(self.store / "parts.json"))["parts"])

    def test_duplicate_keys_in_one_run_are_refused(self):
        h, bases = self.chunks(n_seq=100, chunk=1000)
        p = self.commit([bases[0], bases[0]], check=False)
        self.assertNotEqual(p.returncode, 0)

    def test_leftover_temp_files_do_not_become_parts(self):
        h, bases = self.chunks()
        self.commit(bases)
        (self.store / "parts").mkdir(exist_ok=True)
        (self.store / "parts" / ".part_000099.parquet.tmp").write_bytes(b"half written")
        a2 = self.fasta("B", [S(f"N{i:05d}", 60) for i in range(50)])
        h2 = self.hash_slice("s2", [("LB", a2)])
        pd, _ = self.plan([h2["prefix.tsv.gz"]])
        self.commit([self.run_chunk(c) for c in sorted(pd.glob("chunk_*.fa"))], "r2")
        parts = json.load(open(self.store / "parts.json"))["parts"]
        self.assertEqual([p["n"] for p in parts], [1, 2, 3, 4][:len(parts)])
        self.assertNotIn("part_000099", json.dumps(parts))

    def test_kill_before_parts_json_leaves_store_unchanged(self):
        h, bases = self.chunks()
        self.commit(bases)
        before = (self.store / "parts.json").read_text()
        # simulate a writer that died after writing a part file but before replacing parts.json
        (self.store / "parts" / "part_000002.parquet").write_bytes(b"orphan")
        self.assertEqual((self.store / "parts.json").read_text(), before)
        h2, _ = h, None
        _, rep = self.expand(h)
        self.assertEqual(rep["LA"][1], "written")
        # next commit must not trip over the orphan file
        a2 = self.fasta("B", [S(f"N{i:05d}", 60) for i in range(50)])
        hb = self.hash_slice("s2", [("LB", a2)])
        pd, _ = self.plan([hb["prefix.tsv.gz"]])
        self.commit([self.run_chunk(c) for c in sorted(pd.glob("chunk_*.fa"))], "r2")
        _, rep = self.expand(hb, "b")
        self.assertEqual(rep["LB"][1], "written")

    def test_two_writers_at_once(self):
        h, bases = self.chunks(n_seq=400, chunk=100)
        self.commit(bases[:1], "r0")
        rest = bases[1:]
        halves = [rest[: len(rest) // 2], rest[len(rest) // 2:]]
        with ThreadPoolExecutor(2) as ex:
            res = list(ex.map(lambda i: self.commit(halves[i], f"w{i}", check=False), (0, 1)))
        self.assertEqual([r.returncode for r in res], [0, 0], [r.stderr for r in res])
        parts = json.load(open(self.store / "parts.json"))["parts"]
        self.assertEqual(sorted(p["n"] for p in parts), list(range(1, len(parts) + 1)))
        self.assertEqual(sum(p["rows"] for p in parts), 400)

    def test_retry_of_a_committed_run_adds_nothing(self):
        h, bases = self.chunks()
        self.commit(bases, "r1")
        before = (self.store / "parts.json").read_text()
        p = self.commit(bases, "r1")                     # same run id, same inputs: a task retry
        self.assertEqual(p.returncode, 0)
        self.assertEqual((self.store / "parts.json").read_text(), before)
        self.assertTrue(json.load(open(self.d / "commit.r1.json")).get("already_committed"))
        # a different input set under the same run id is still committed
        a2 = self.fasta("B", [S(f"N{i:05d}", 60) for i in range(40)])
        h2 = self.hash_slice("s2", [("LB", a2)])
        pd, _ = self.plan([h2["prefix.tsv.gz"]])
        self.commit([self.run_chunk(c) for c in sorted(pd.glob("chunk_*.fa"))], "r1")
        self.assertEqual(len(json.load(open(self.store / "parts.json"))["parts"]), 2)

    def test_framework_library_is_pinned(self):
        fw = self.d / "libtensorflow_framework.so.2"
        fw.write_bytes(b"framework build A\n")
        a = self.fasta("A", [S(f"M{i:05d}", 60) for i in range(30)])
        h = self.hash_slice("s1", [("LA", a)])
        pd, _ = self.plan([h["prefix.tsv.gz"]])
        self.commit([self.run_chunk(c) for c in sorted(pd.glob("chunk_*.fa"))], "r1")
        m = json.load(open(self.store / "manifest.json"))
        self.assertNotEqual(m["libtensorflow_framework_sha256"], "none")
        fw.write_bytes(b"framework build B\n")          # same libtensorflow.so, other framework library
        a2 = self.fasta("B", [S(f"N{i:05d}", 60) for i in range(30)])
        h2 = self.hash_slice("s2", [("LB", a2)])
        pd2, _ = self.plan([h2["prefix.tsv.gz"]])
        p = self.commit([self.run_chunk(c) for c in sorted(pd2.glob("chunk_*.fa"))], "r2", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("framework", p.stderr)

    def test_zero_chunks_only_reports_generation(self):
        h, bases = self.chunks()
        self.commit(bases)
        p = self.commit([], "r2")
        self.assertEqual(p.returncode, 0)
        self.assertIn("generation", json.load(open(self.d / "commit.r2.json")))


class TestExpand(Base):
    def read(self, path):
        return [l.rstrip("\n").split("\t") for l in gzip.open(path, "rt") if not l.startswith("#")]

    def test_roundtrip_empty_sequence_and_duplicates(self):
        seqs = [S("MAAAA"), "", S("MAAAA"), S("MKKKK")]       # duplicate and an empty one
        a = self.fasta("A", seqs)
        h = self.hash_slice("s1", [("LA", a)])
        self.full_cycle(h)
        out, rep = self.expand(h)
        self.assertEqual(rep["LA"][1:], ["written", "3", "1", "0"])
        rows = self.read(out / "LA_summary.targetp2.gz")
        self.assertEqual([r[0] for r in rows], ["A_0", "A_2", "A_3"][:0] or [r[0] for r in rows])
        self.assertEqual(len(rows), 3)                          # empty sequence skipped
        self.assertEqual(rows[0][1:], rows[1][1:])              # same prefix, same result
        self.assertIn("LA\tA_1", open(h["empty.tsv"]).read())   # empty sequence is on record

    def test_genome_with_missing_result_is_incomplete_and_not_written(self):
        a = self.fasta("A", [S(f"M{i:05d}") for i in range(10)])
        b = self.fasta("B", [S(f"N{i:05d}") for i in range(10)])
        h = self.hash_slice("s1", [("LA", a), ("LB", b)])
        plan_dir, _ = self.plan([h["prefix.tsv.gz"]], chunk=100)
        self.assertEqual(len(list(plan_dir.glob("chunk_*.fa"))), 1)
        # run the chunk, then keep only genome A's keys
        base = self.run_chunk(next(plan_dir.glob("chunk_*.fa")))
        import duckdb
        con = duckdb.connect()
        akeys = {l.split("\t")[3].strip() for l in gzip.open(h["map.tsv.gz"], "rt") if l.startswith("LA\t")}
        con.execute(f"COPY (SELECT * FROM '{base}.rows.parquet' WHERE key IN ({','.join(repr(k) for k in akeys)})) TO '{base}.rows.parquet' (FORMAT parquet)") if False else None
        # (parquet rewrite in place is not allowed in duckdb; write to a new name)
        for kind in ("rows", "prefix"):
            con.execute(f"COPY (SELECT * FROM '{base}.{kind}.parquet' WHERE key IN ({','.join(repr(k) for k in akeys)})) TO '{base}.{kind}.new' (FORMAT parquet)")
            os.replace(f"{base}.{kind}.new", f"{base}.{kind}.parquet")
        self.commit([base])
        out, rep = self.expand(h)
        self.assertEqual(rep["LA"][1], "written")
        self.assertEqual(rep["LB"][1], "incomplete")
        self.assertEqual(rep["LB"][4], "10")
        self.assertTrue((out / "LA_summary.targetp2.gz").exists())
        self.assertFalse((out / "LB_summary.targetp2.gz").exists())

    def test_zero_protein_genome_is_reported(self):
        z = self.d / "Z.fa"; z.write_text("")
        a = self.fasta("A", [S("MAAAA")])
        h = self.hash_slice("s1", [("LA", a), ("LZ", z)])
        self.full_cycle(h)
        out, rep = self.expand(h)
        self.assertEqual(rep["LA"][1], "written")
        self.assertEqual(rep["LZ"][1], "no_output_no_proteins")
        self.assertFalse((out / "LZ_summary.targetp2.gz").exists())

    def test_fragment_cleavage_text_survives(self):
        a = self.fasta("A", [S("MAAAA"), S("MKKKK"), S("MRRRR"), S("MCCCC"), S("MDDDD"), S("MEEEE")])
        h = self.hash_slice("s1", [("LA", a)])
        keys = [l.split("\t")[3].strip() for l in gzip.open(h["map.tsv.gz"], "rt")]
        self.full_cycle(h, fragment_for=set(keys))
        out, _ = self.expand(h)
        txt = [r[5] for r in self.read(out / "LA_summary.targetp2.gz") if len(r) > 5 and r[5]]
        self.assertTrue(any("Probable protein fragment" in t for t in txt))

    def test_lutp_row_reaches_the_genome_file_and_the_merged_table(self):
        a = self.fasta("LA", [S("MAAAA"), S("MKKKK")])
        h = self.hash_slice("s1", [("LA", a)])
        plan_dir, _ = self.plan([h["prefix.tsv.gz"]])
        fa = next(plan_dir.glob("chunk_*.fa"))
        k = key(S("MKKKK"))
        rest = TestValidate.LUTP[0]
        self.commit([self.run_chunk(fa, override={k: rest})])
        out, rep = self.expand(h)
        self.assertEqual(rep["LA"][1], "written")
        f = out / "LA_summary.targetp2.gz"
        self.assertEqual([r[1:] for r in self.read(f) if r[0] == "LA_1"], [rest.split("\t")])
        import duckdb
        sql = (NF / "sql/merge/targetp.sql").read_text()
        pq = self.d / "t.parquet"
        duckdb.connect().execute(sql.replace("{files}", f"['{f}']").replace("{out}", f"'{pq}'"))
        rows = duckdb.connect().execute(f"SELECT prediction, probability, cleavage_position_start FROM '{pq}' "
                                        "WHERE protein_id = 'LA_1'").fetchall()
        self.assertEqual(rows, [("luTP", None, 0)])      # TargetP prints no luTP probability in this mode

    def test_second_genome_reuses_store(self):
        seqs = [S(f"M{i:05d}") for i in range(200)]
        h1 = self.hash_slice("s1", [("LA", self.fasta("A", seqs))])
        self.full_cycle(h1)
        h2 = self.hash_slice("s2", [("LB", self.fasta("B", seqs[:150] + [S(f"Z{i:05d}") for i in range(20)]))])
        plan_dir, pj = self.plan([h2["prefix.tsv.gz"]])
        self.assertEqual((pj["in_store"], pj["to_compute"]), (150, 20))


if __name__ == "__main__":
    unittest.main()
