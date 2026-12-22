#!/usr/bin/env python3
"""Tests for bin/eggnog_cache.py (species-level eggNOG-mapper result cache).
emapper is replaced by a fake: a sequence that starts with 'Z' has no hit; every other
sequence gets a row built from its own sequence, so a wrong row for a wrong protein shows.

    /usr/bin/python3.12 -m unittest -v tests/test_eggnog_cache.py     (from nextflow/)

Covers: plan/assemble round trip, second run fully cached, no-hit rows cached, sequence
normalization (case, trailing stop), duplicate proteins, empty sequence, gz input, mixed
species in one batch, per-species separation, delta -> snapshot compaction (idempotent,
conflict count, header), tag and argument changes use a new cache, emapper failure
(empty output) refuses to cache, missing emapper file, seed from existing output.
"""
import gzip, os, subprocess, sys, tempfile, unittest
from pathlib import Path

NF = Path(__file__).resolve().parent.parent
SCRIPT = NF / "bin" / "eggnog_cache.py"
PY = sys.executable
HEADER = "#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\t" \
         "Preferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\t" \
         "BRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs"


def cli(*args, check=True):
    p = subprocess.run([PY, str(SCRIPT), *map(str, args)], capture_output=True, text=True)
    if check and p.returncode:
        raise AssertionError(f"rc={p.returncode}\n{p.stderr}")
    return p


def fasta(path, items):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        for name, seq in items:
            fh.write(f">{name} some description\n{seq}\n")


def n_seqs(path):
    return sum(1 for l in Path(path).read_text().splitlines() if l.startswith(">"))


def fake_row(seq):
    s = seq.upper().rstrip("*")
    return "\t".join([f"seed.{s[:6]}", "1e-10", "100.0", f"OG_{s[:4]}", "4751|Fungi", "S", f"desc {s}",
                      "-", "-", "-", "-", "-", "-", "-", "-", "-", "-", "-", "-", "PF00001"])


def fake_emapper(misses_faa, out_path):
    """Write what emapper --no_file_comments writes: header, then one row per hit query."""
    names, seq, cur = [], {}, None
    for line in Path(misses_faa).read_text().splitlines():
        line = line.rstrip("\n")
        if line.startswith(">"):
            cur = line[1:]
            names.append(cur)
            seq[cur] = ""
        else:
            seq[cur] += line
    with open(out_path, "w") as fh:
        fh.write(HEADER + "\n")
        for n in names:
            if not seq[n].startswith("Z"):
                fh.write(n + "\t" + fake_row(seq[n]) + "\n")


class Base(unittest.TestCase):
    def setUp(self):
        self._t = tempfile.TemporaryDirectory()
        self.tmp = Path(self._t.name)
        self.cache = self.tmp / "cache"
        self.n = 0

    def tearDown(self):
        self._t.cleanup()

    def run_batch(self, genomes, tag="v1", args="--itype proteins", emapper=True, extra=()):
        """genomes: list of (locustag, species, fasta_path). Returns (workdir, {locustag: out_path})."""
        self.n += 1
        wd = self.tmp / f"task{self.n}"
        wd.mkdir()
        outs = {lt: wd / "b" / f"{lt}.emapper.annotations.gz" for lt, _sp, _f in genomes}
        man = wd / "genomes.tsv"
        man.write_text("".join(f"{lt}\t{sp}\t{f}\t{outs[lt]}\n" for lt, sp, f in genomes))
        base = ["--cache-dir", self.cache, "--tag", tag, "--args", args, *extra]
        cli("plan", *base, "--manifest", man, "--out-dir", wd)
        misses = wd / "misses.faa"
        if emapper and misses.stat().st_size:
            fake_emapper(misses, wd / "pool.emapper.annotations")
        cli("assemble", *base, "--manifest", man, "--plan-dir", wd,
            "--emapper", wd / "pool.emapper.annotations")
        return wd, outs

    @staticmethod
    def read_out(path):
        with gzip.open(path, "rt") as fh:
            lines = fh.read().splitlines()
        return lines[0], {l.split("\t", 1)[0]: l.split("\t", 1)[1] for l in lines[1:]}


class RoundTrip(Base):
    def test_cold_then_warm(self):
        f1, f2 = self.tmp / "a.faa", self.tmp / "b.faa"
        fasta(f1, [("A_1", "MKVLAAGG"), ("A_2", "MPPQQRRS"), ("A_3", "ZZNOHIT")])
        fasta(f2, [("B_1", "mkvlaagg*"), ("B_2", "MQQQQQQQ"), ("B_3", "ZZNOHIT")])
        wd, outs = self.run_batch([("AAAA", "Aspergillus fumigatus", f1)])
        hdr, rows = self.read_out(outs["AAAA"])
        self.assertEqual(hdr, HEADER)
        self.assertEqual(set(rows), {"A_1", "A_2"})                # no-hit protein has no row
        self.assertEqual(rows["A_1"], fake_row("MKVLAAGG"))
        # second genome: B_1 is A_1 in lower case with a trailing stop, B_3 is a cached no-hit
        wd2, outs2 = self.run_batch([("BBBB", "Aspergillus fumigatus", f2)])
        misses = [l for l in (wd2 / "misses.faa").read_text().splitlines() if not l.startswith(">")]
        self.assertEqual([m.strip() for m in misses], ["MQQQQQQQ"])  # only the new sequence is searched
        _h, rows2 = self.read_out(outs2["BBBB"])
        self.assertEqual(rows2["B_1"], fake_row("MKVLAAGG"))
        self.assertEqual(rows2["B_2"], fake_row("MQQQQQQQ"))
        self.assertNotIn("B_3", rows2)

    def test_fully_cached_batch_needs_no_emapper(self):
        f = self.tmp / "a.faa"
        fasta(f, [("A_1", "MKVLAAGG"), ("A_2", "ZZNOHIT")])
        self.run_batch([("AAAA", "Sp one", f)])
        g = self.tmp / "g.faa"
        fasta(g, [("G_1", "MKVLAAGG"), ("G_2", "ZZNOHIT")])
        wd, outs = self.run_batch([("GGGG", "Sp one", g)], emapper=False)
        self.assertEqual((wd / "misses.faa").stat().st_size, 0)
        self.assertFalse((wd / "pool.emapper.annotations").exists())
        hdr, rows = self.read_out(outs["GGGG"])
        self.assertEqual(hdr, HEADER)                               # header comes from the cache
        self.assertEqual(rows, {"G_1": fake_row("MKVLAAGG")})

    def test_duplicates_empty_sequence_and_gz(self):
        f = self.tmp / "a.faa.gz"
        fasta(f, [("A_1", "MKVLAAGG"), ("A_2", "MKVLAAGG"), ("A_3", ""), ("A_4", "MPPQQRRS")])
        wd, outs = self.run_batch([("AAAA", "Sp one", f)])
        _h, rows = self.read_out(outs["AAAA"])
        self.assertEqual(set(rows), {"A_1", "A_2", "A_4"})
        n = n_seqs(wd / "misses.faa")
        self.assertEqual(n, 2)                                      # duplicates searched once

    def test_output_order_follows_input(self):
        f = self.tmp / "a.faa"
        fasta(f, [("P3", "MCCCCCCC"), ("P1", "MAAAAAAA"), ("P2", "MBBBBBBB")])
        _wd, outs = self.run_batch([("AAAA", "Sp one", f)])
        lines = gzip.open(outs["AAAA"], "rt").read().splitlines()[1:]
        self.assertEqual([l.split("\t")[0] for l in lines], ["P3", "P1", "P2"])


class Species(Base):
    def test_mixed_species_batch_keeps_species_separate(self):
        f1, f2 = self.tmp / "a.faa", self.tmp / "b.faa"
        fasta(f1, [("A_1", "MKVLAAGG")])
        fasta(f2, [("B_1", "MKVLAAGG")])
        wd, _o = self.run_batch([("AAAA", "Sp one", f1), ("BBBB", "Sp two", f2)])
        # same sequence in two species: searched once, but a cache row is written for each species
        self.assertEqual(n_seqs(wd / "misses.faa"), 1)
        self.assertEqual(len(list(self.cache.glob("*/*/deltas/*.tsv.gz"))), 2)
        # a third genome of species one finds the row; a genome of species three does not
        f3, f4 = self.tmp / "c.faa", self.tmp / "d.faa"
        fasta(f3, [("C_1", "MKVLAAGG")])
        fasta(f4, [("D_1", "MKVLAAGG")])
        wd3, _o = self.run_batch([("CCCC", "Sp one", f3), ("DDDD", "Sp three", f4)])
        self.assertEqual(len((wd3 / "misses.tsv").read_text().splitlines()), 1)
        self.assertIn("Sp three", (wd3 / "misses.tsv").read_text())


class Versioning(Base):
    def test_new_tag_or_args_start_a_new_cache(self):
        f = self.tmp / "a.faa"
        fasta(f, [("A_1", "MKVLAAGG")])
        self.run_batch([("AAAA", "Sp one", f)], tag="v1", args="--x 1")
        wd, _o = self.run_batch([("AAAA", "Sp one", f)], tag="v2", args="--x 1")
        self.assertEqual(n_seqs(wd / "misses.faa"), 1)
        wd, _o = self.run_batch([("AAAA", "Sp one", f)], tag="v1", args="--x 2")
        self.assertEqual(n_seqs(wd / "misses.faa"), 1)
        wd, _o = self.run_batch([("AAAA", "Sp one", f)], tag="v1", args="--x 1")
        self.assertEqual((wd / "misses.faa").stat().st_size, 0)

    def test_cache_disabled_still_works(self):
        f = self.tmp / "a.faa"
        fasta(f, [("A_1", "MKVLAAGG")])
        wd = self.tmp / "t"; wd.mkdir()
        out = wd / "o" / "AAAA.emapper.annotations.gz"
        man = wd / "m.tsv"; man.write_text(f"AAAA\tSp one\t{f}\t{out}\n")
        cli("plan", "--manifest", man, "--out-dir", wd)
        fake_emapper(wd / "misses.faa", wd / "pool.emapper.annotations")
        cli("assemble", "--manifest", man, "--plan-dir", wd, "--emapper", wd / "pool.emapper.annotations")
        self.assertEqual(set(self.read_out(out)[1]), {"A_1"})
        self.assertFalse(self.cache.exists())


class Failure(Base):
    def test_empty_emapper_output_is_not_cached(self):
        f = self.tmp / "a.faa"
        fasta(f, [(f"A_{i}", "M" + "ACDEFGHIKLMNPQRSTVWY"[i % 20] * 8 + str(i).translate(
            str.maketrans("0123456789", "ACDEFGHIKL"))) for i in range(60)])
        wd = self.tmp / "t"; wd.mkdir()
        out = wd / "o" / "AAAA.emapper.annotations.gz"
        man = wd / "m.tsv"; man.write_text(f"AAAA\tSp one\t{f}\t{out}\n")
        base = ["--cache-dir", self.cache, "--tag", "v1"]
        cli("plan", *base, "--manifest", man, "--out-dir", wd)
        (wd / "pool.emapper.annotations").write_text(HEADER + "\n")       # emapper found nothing
        p = cli("assemble", *base, "--manifest", man, "--plan-dir", wd,
                "--emapper", wd / "pool.emapper.annotations", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("refusing to cache", p.stderr)
        self.assertEqual(list(self.cache.glob("**/*.tsv.gz")), [])

    def test_missing_emapper_file_fails(self):
        f = self.tmp / "a.faa"
        fasta(f, [("A_1", "MKVLAAGG")])
        wd = self.tmp / "t"; wd.mkdir()
        man = wd / "m.tsv"; man.write_text(f"AAAA\tSp one\t{f}\t{wd}/o.gz\n")
        cli("plan", "--cache-dir", self.cache, "--manifest", man, "--out-dir", wd)
        p = cli("assemble", "--cache-dir", self.cache, "--manifest", man, "--plan-dir", wd,
                "--emapper", wd / "nope", check=False)
        self.assertNotEqual(p.returncode, 0)

    def test_small_batch_with_no_hits_is_cached(self):
        f = self.tmp / "a.faa"
        fasta(f, [("A_1", "ZZNOHIT")])
        self.run_batch([("AAAA", "Sp one", f)])
        wd, _o = self.run_batch([("BBBB", "Sp one", f)], emapper=False)
        self.assertEqual((wd / "misses.faa").stat().st_size, 0)


class Compaction(Base):
    def setUp(self):
        super().setUp()
        self.f1, self.f2 = self.tmp / "a.faa", self.tmp / "b.faa"
        fasta(self.f1, [("A_1", "MKVLAAGG"), ("A_2", "ZZNOHIT")])
        fasta(self.f2, [("B_1", "MKVLAAGG"), ("B_2", "MPPQQRRS")])
        # two tasks that ran at the same time: both missed MKVLAAGG, both wrote it
        self.run_batch([("AAAA", "Sp one", self.f1)])
        shutil_rm = list(self.cache.glob("*/*/deltas/*.tsv.gz"))
        self.first_delta = shutil_rm[0]
        # second task ran with an empty cache: copy the first delta aside, rerun, restore
        hold = self.tmp / "hold.tsv.gz"
        os.replace(self.first_delta, hold)
        self.run_batch([("BBBB", "Sp one", self.f2)])
        os.replace(hold, self.first_delta)

    def test_compact_merges_and_is_idempotent(self):
        cli("compact", "--cache-dir", self.cache, "--all")
        snap = next(self.cache.glob("*/*/snapshot.sqlite"))
        self.assertTrue(snap.exists())
        self.assertEqual(list(self.cache.glob("*/*/deltas/*.tsv.gz")), [])
        self.assertEqual(len(list(self.cache.glob("*/*/merged/*.tsv.gz"))), 2)
        out = cli("stats", "--cache-dir", self.cache).stdout
        self.assertIn("snapshot_rows=3", out)       # MKVLAAGG (once), ZZNOHIT, MPPQQRRS
        self.assertIn("no_hit=1", out)
        p = cli("compact", "--cache-dir", self.cache, "--all")   # nothing left to merge
        self.assertEqual(p.returncode, 0)
        # a later genome now reads the snapshot, not deltas
        g = self.tmp / "g.faa"
        fasta(g, [("G_1", "MPPQQRRS"), ("G_2", "ZZNOHIT"), ("G_3", "MKVLAAGG")])
        wd, outs = self.run_batch([("GGGG", "Sp one", g)], emapper=False)
        self.assertEqual((wd / "misses.faa").stat().st_size, 0)
        self.assertEqual(set(self.read_out(outs["GGGG"])[1]), {"G_1", "G_3"})

    def test_conflicting_repeat_keeps_first_and_is_counted(self):
        # rewrite the second delta so MKVLAAGG has a different row
        deltas = sorted(self.cache.glob("*/*/deltas/*.tsv.gz"))
        other = [d for d in deltas if d != self.first_delta][0]
        text = gzip.open(other, "rt").read().replace("seed.MKVLAA", "seed.OTHER1")
        with gzip.open(other, "wt") as fh:
            fh.write(text)
        p = cli("compact", "--cache-dir", self.cache, "--all")
        self.assertIn("1 conflicting repeats", p.stderr)

    def test_compact_refuses_when_locked(self):
        d = next(self.cache.glob("*/*/deltas")).parent
        (d / "compact.lock").write_text("x")
        p = cli("compact", "--cache-dir", self.cache, "--all", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("another compaction", p.stderr)


class Compression(Base):
    def test_dictionary_snapshot_round_trip_and_size(self):
        import random, sqlite3
        rng = random.Random(3)
        aa = "ACDEFGHIKLMNPQRSTVWY"
        seqs = ["M" + "".join(rng.choice(aa) for _ in range(40)) for _ in range(400)]
        f = self.tmp / "a.faa"
        fasta(f, [(f"A_{i}", s) for i, s in enumerate(seqs)])
        self.run_batch([("AAAA", "Sp one", f)])
        cli("compact", "--cache-dir", self.cache, "--all")
        snap = next(self.cache.glob("*/*/snapshot.sqlite"))
        con = sqlite3.connect(f"file:{snap}?mode=ro&immutable=1", uri=True)
        zd = con.execute("select v from meta where k='zdict'").fetchone()[0]
        self.assertGreater(len(zd), 1000)                           # dictionary was trained
        raw = sum(len(fake_row(s)) for s in seqs)
        packed = con.execute("select sum(length(row)) from entries").fetchone()[0]
        self.assertLess(packed, raw / 2)
        g = self.tmp / "g.faa"
        fasta(g, [(f"G_{i}", s.lower()) for i, s in enumerate(seqs)])
        wd, outs = self.run_batch([("GGGG", "Sp one", g)], emapper=False)
        _h, rows = self.read_out(outs["GGGG"])
        self.assertEqual(len(rows), 400)
        self.assertTrue(all(rows[f"G_{i}"] == fake_row(s) for i, s in enumerate(seqs)))


class Seed(Base):
    def test_seed_from_existing_output(self):
        pep, ann = self.tmp / "a.faa", self.tmp / "a.ann.gz"
        fasta(pep, [("A_1", "MKVLAAGG"), ("A_2", "ZZNOHIT"), ("A_3", "MPPQQRRS")])
        with gzip.open(ann, "wt") as fh:
            fh.write(HEADER + "\n")
            fh.write("A_1\t" + fake_row("MKVLAAGG") + "\n")
            fh.write("A_3\t" + fake_row("MPPQQRRS") + "\n")
        pairs = self.tmp / "pairs.tsv"
        pairs.write_text(f"AAAA\tSp one\t{pep}\t{ann}\n")
        cli("seed", "--cache-dir", self.cache, "--tag", "v1", "--args", "--itype proteins",
            "--pairs", pairs, "--compact")
        g = self.tmp / "g.faa"
        fasta(g, [("G_1", "MPPQQRRS"), ("G_2", "ZZNOHIT"), ("G_3", "MKVLAAGG")])
        wd, outs = self.run_batch([("GGGG", "Sp one", g)], emapper=False)
        self.assertEqual((wd / "misses.faa").stat().st_size, 0)
        _h, rows = self.read_out(outs["GGGG"])
        self.assertEqual(rows["G_1"], fake_row("MPPQQRRS"))
        self.assertEqual(set(rows), {"G_1", "G_3"})


class RowRule(unittest.TestCase):
    """The kept row must not depend on the order rows are seen."""
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(NF / "bin"))
        import eggnog_cache as ec
        cls.ec = ec

    def row(self, seed, ev, score):
        return (True, "%s\t%s\t%s\tOG\t" % (seed, ev, score))

    def test_order_independent(self):
        import itertools
        rows = [None, (False, None), self.row("A", "1e-5", "50"), self.row("B", "1e-7", "60"),
                self.row("C", "1e-7", "60"), self.row("A", "1e-9", "60")]
        rows = [r for r in rows if r is not None]
        for perm in itertools.permutations(rows):
            best = None
            for r in perm:
                if best is None or self.ec.better(r, best):
                    best = r
            self.assertEqual(best, self.row("A", "1e-9", "60"))

    def test_hit_beats_no_hit(self):
        self.assertTrue(self.ec.better(self.row("A", "1e-3", "40"), (False, None)))
        self.assertFalse(self.ec.better((False, None), self.row("A", "1e-3", "40")))

    def test_identical_row_is_not_better(self):
        r = self.row("A", "1e-5", "50")
        self.assertFalse(self.ec.better(r, r))


class Split(Base):
    def test_split_by_letters(self):
        fa = os.path.join(self.tmp, "m.faa")
        with open(fa, "w") as fh:
            for i in range(5):
                fh.write(">s%d\n%s\n" % (i, "M" * 40))
        r = subprocess.run([sys.executable, str(NF / "bin" / "eggnog_cache.py"), "split", "--fasta", fa,
                            "--prefix", os.path.join(self.tmp, "c"), "--max-letters", "100"],
                           capture_output=True, text=True)
        self.assertEqual(r.stdout.strip(), "3")           # 2 + 2 + 1 records
        self.assertEqual(sum(open(os.path.join(self.tmp, "c_%d.faa" % i)).read().count(">") for i in (1, 2, 3)), 5)


if __name__ == "__main__":
    unittest.main()
