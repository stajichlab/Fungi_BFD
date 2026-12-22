#!/usr/bin/env python3
"""Tests for bin/eggnog_cache_seed_all.py (seed the species caches from existing emapper output).

    python3 -m unittest -v tests/test_eggnog_seed_all.py     (from nextflow/)

A fake run directory holds samples.csv, input/pep and results/function/eggnog. Covers: a good
genome is seeded and a later genome of the species finds every sequence in the cache; skip
reasons (stale ids, empty annotations, bad column count, low annotated fraction, no proteome,
not in samples.csv); a proteome with no annotation file is ignored; broken symlinks; dry run
writes nothing; second run adds nothing; the defaults equal conf/profile_BFD.config.
"""
import gzip, os, re, subprocess, sys, tempfile, unittest
from pathlib import Path

NF = Path(__file__).resolve().parent.parent
SEED = NF / "bin" / "eggnog_cache_seed_all.py"
CACHE = NF / "bin" / "eggnog_cache.py"
PY = sys.executable
HEADER = "#query\t" + "\t".join(f"c{i}" for i in range(2, 22))


def row(tag):
    return "\t".join([f"seed.{tag}", "1e-10", "100.0"] + [f"v{tag}_{i}" for i in range(17)])


def run(script, *args, check=True):
    p = subprocess.run([PY, str(script), *map(str, args)], capture_output=True, text=True)
    if check and p.returncode:
        raise AssertionError(f"rc={p.returncode}\n{p.stderr}")
    return p


class Fixture(unittest.TestCase):
    def setUp(self):
        self._t = tempfile.TemporaryDirectory()
        self.root = Path(self._t.name)
        (self.root / "input" / "pep").mkdir(parents=True)
        (self.root / "results" / "function" / "eggnog").mkdir(parents=True)
        # a fake eggNOG data dir: LATEST -> 5.0.2, as on the cluster
        (self.root / "db" / "5.0.2").mkdir(parents=True)
        (self.root / "db" / "LATEST").symlink_to("5.0.2")
        self.db = self.root / "db" / "LATEST"
        self.samples = []

    def tearDown(self):
        self._t.cleanup()

    def genome(self, lt, species, seqs, annotated, in_samples=True, with_pep=True,
               ann_rows=None, ann_text=None):
        """seqs: protein sequences; annotated: indices that get a row. Names are LT_000001-T1 ..."""
        names = [f"{lt}_{i + 1:06d}-T1" for i in range(len(seqs))]
        if in_samples:
            self.samples.append((lt, species))
        if with_pep:
            with gzip.open(self.root / "input" / "pep" / f"{species.replace(' ', '_')}_{lt}.proteins.fa.gz", "wt") as fh:
                for n, s in zip(names, seqs):
                    fh.write(f">{n} {lt}_x\n{s}\n")
        b = self.root / "results" / "function" / "eggnog" / lt[:2]
        b.mkdir(exist_ok=True)
        if ann_text is None:
            lines = [HEADER] + [f"{names[i]}\t{row(seqs[i][:6])}" for i in annotated]
            if ann_rows is not None:
                lines = [HEADER] + ann_rows
            ann_text = "\n".join(lines) + "\n"
        with gzip.open(b / f"{lt}.emapper.annotations.gz", "wt") as fh:
            fh.write(ann_text)
        return names

    def finish_samples(self):
        with open(self.root / "samples.csv", "w") as fh:
            fh.write("ASMID,SPECIES,LOCUSTAG\n")
            for lt, sp in self.samples:
                fh.write(f"asm_{lt},{sp},{lt}\n")

    def seed(self, *extra, check=True):
        self.finish_samples()
        return run(SEED, "--root", self.root, "--jobs", "1", "--eggnog-data-dir", self.db, *extra, check=check)

    @property
    def cache_dir(self):
        return self.root / "results" / "function" / "eggnog_cache"


SP = "Aspergillus fumigatus"
S = ["MKVLAAGGAA", "MPPQQRRSSS", "MQQQQQQQQQ", "MCCCCCCCCC", "MDDDDDDDDD", "MEEEEEEEEE"]


class Seeding(Fixture):
    def test_good_genomes_seed_and_a_later_genome_hits_the_cache(self):
        self.genome("AAAA0001", SP, S[:4], [0, 1, 2])           # protein 3 has no hit
        self.genome("BBBB0002", SP, S[1:5], [0, 1, 2, 3])
        p = self.seed("--report", self.root / "rep.tsv")
        self.assertIn("2 seeded", p.stderr)
        stats = run(CACHE, "stats", "--cache-dir", self.cache_dir).stdout
        self.assertIn("snapshot_rows=5", stats)                  # 5 distinct sequences
        self.assertIn("no_hit=1", stats)
        # a new genome of the species: plan against the seeded cache with the module's tag and args
        m = self.root / "m.tsv"
        new = self.root / "new.faa"
        new.write_text(">N_1\n" + S[0] + "\n>N_2\n" + S[3] + "\n>N_3\n" + S[4] + "\n>N_4\nMZZZZZZZZZZ\n")
        m.write_text(f"NNNN0003\t{SP}\t{new}\t{self.root}/out.gz\n")
        # derive tag/args the way the seeder does by default
        sys.path.insert(0, str(NF / "bin"))
        import eggnog_cache_seed_all as sa
        run(CACHE, "plan", "--cache-dir", self.cache_dir, "--tag", sa.cache_tag(sa.DEFAULT_TAG, self.db),
            "--args", sa.module_args("", sa.DEFAULT_SIF), "--manifest", m, "--out-dir", self.root / "plan")
        misses = (self.root / "plan" / "misses.faa").read_text()
        self.assertEqual(misses.count(">"), 1)                   # only the invented sequence
        self.assertIn("MZZZZZZZZZZ", misses)

    def test_second_run_adds_nothing(self):
        self.genome("AAAA0001", SP, S[:4], [0, 1, 2])
        self.seed()
        p = self.seed()
        self.assertIn("\t0\n", p.stdout.splitlines()[1] + "\n")   # rows_added column is 0
        self.assertEqual(p.stdout.splitlines()[1].split("\t")[-1], "0")

    def test_dry_run_writes_nothing(self):
        self.genome("AAAA0001", SP, S[:4], [0, 1, 2])
        p = self.seed("--dry-run")
        self.assertFalse(self.cache_dir.exists())
        self.assertEqual(p.stdout.splitlines()[1].split("\t")[:2], [SP, "1"])


class Versioning(Fixture):
    def test_repointing_latest_starts_a_new_cache(self):
        self.genome("AAAA0001", SP, S[:4], [0, 1, 2])
        self.seed()
        self.assertEqual(len(list(self.cache_dir.glob("*/emapper-2.1.15_db-5.0.2_*/snapshot.sqlite"))), 1)
        (self.root / "db" / "5.1.0").mkdir()
        (self.root / "db" / "LATEST").unlink()
        (self.root / "db" / "LATEST").symlink_to("5.1.0")
        self.seed()
        self.assertEqual(len(list(self.cache_dir.glob("*/emapper-2.1.15_db-5.1.0_*/snapshot.sqlite"))), 1)
        self.assertEqual(len(list(self.cache_dir.glob("*/*/snapshot.sqlite"))), 2)    # the old cache is left alone

    def test_missing_data_dir_is_unknown_db(self):
        sys.path.insert(0, str(NF / "bin"))
        import eggnog_cache_seed_all as sa
        self.assertEqual(sa.cache_tag("v", self.root / "nope"), "v_db-unknown-db")
        self.assertEqual(sa.cache_tag("v", self.db), "v_db-5.0.2")


class Skips(Fixture):
    def test_exclude_file_holds_genomes_out(self):
        self.genome("GOOD0001", SP, S, [0, 1, 2, 3])
        self.genome("HELD0002", SP, S, [0, 1, 2, 3])
        ex = self.root / "ex.txt"
        ex.write_text("HELD0002\n")
        self.seed("--exclude", ex, "--report", self.root / "rep.tsv")
        self.assertEqual(self.reasons(), {"GOOD0001": "ok", "HELD0002": "excluded"})

    def reasons(self, rep=None):
        rep = rep or self.root / "rep.tsv"
        return {l.split("\t")[0]: l.split("\t")[2] for l in rep.read_text().splitlines()[1:]}

    def test_each_skip_reason(self):
        self.genome("GOOD0001", SP, S, [0, 1, 2, 3])
        # annotation names a protein that is not in the proteome: proteome re-predicted later
        self.genome("STAL0002", SP, S, [0], ann_rows=[f"OLD_000009-T1\t{row('x')}"])
        self.genome("EMPT0003", SP, S, [], ann_rows=[])
        self.genome("COLS0004", SP, S, [], ann_text=HEADER + "\n" + "COLS0004_000001-T1\tshort\trow\n")
        self.genome("LOWF0005", SP, S * 5, [0])                  # 1 of 30 annotated
        self.genome("NOPE0006", SP, S, [0, 1], with_pep=False)
        self.genome("NOSM0007", SP, S, [0, 1], in_samples=False)
        self.seed("--report", self.root / "rep.tsv")
        r = self.reasons()
        self.assertEqual(r["GOOD0001"], "ok")
        self.assertEqual(r["STAL0002"], "stale_ids")
        self.assertEqual(r["EMPT0003"], "empty_annotations")
        self.assertEqual(r["COLS0004"], "bad_columns")
        self.assertEqual(r["LOWF0005"], "low_annotated_fraction")
        self.assertEqual(r["NOPE0006"], "no_proteome")
        self.assertEqual(r["NOSM0007"], "not_in_samples_or_no_species")
        # only the good genome reached the cache
        self.assertIn("snapshot_rows=6", run(CACHE, "stats", "--cache-dir", self.cache_dir).stdout)

    def test_proteome_without_annotations_is_ignored_and_broken_link_is_skipped(self):
        self.genome("GOOD0001", SP, S, [0, 1, 2])
        pep = self.root / "input" / "pep"
        with gzip.open(pep / "Aspergillus_fumigatus_NOANN.proteins.fa.gz", "wt") as fh:
            fh.write(">ZZZZ0009_000001-T1\nMAAAAAAAAA\n")
        os.symlink(self.root / "gone.fa.gz", pep / "Aspergillus_fumigatus_BROKEN.proteins.fa.gz")
        p = self.seed("--report", self.root / "rep.tsv")
        self.assertEqual(self.reasons(), {"GOOD0001": "ok"})
        self.assertIn("1 seeded", p.stderr)

    def test_nothing_to_seed_fails(self):
        self.genome("EMPT0003", SP, S, [], ann_rows=[])
        p = self.seed(check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("no genome passed", p.stderr)


class Defaults(unittest.TestCase):
    def test_defaults_match_the_module_config(self):
        cfg = (NF / "conf" / "profile_BFD.config").read_text()
        sif = re.search(r'eggnog_sif\s*=\s*"([^"]+)"', cfg).group(1)
        tag = re.search(r'eggnog_cache_version\s*=\s*"([^"]+)"', cfg).group(1)
        extra = re.search(r'eggnog_extra_args\s*=\s*"([^"]*)"', cfg).group(1)
        data = re.search(r'eggnog_data_dir\s*=\s*"([^"]+)"', cfg).group(1)
        sys.path.insert(0, str(NF / "bin"))
        import eggnog_cache_seed_all as sa
        self.assertEqual(sa.DEFAULT_SIF, sif)
        self.assertEqual(sa.DEFAULT_TAG, tag)
        self.assertEqual(sa.DEFAULT_DATA_DIR, data)
        self.assertEqual(extra, "")
        mod = (NF / "modules" / "BFD" / "EGGNOG" / "main.nf").read_text()
        self.assertIn('"--itype proteins -m diamond --no_file_comments ${params.eggnog_extra_args ?: \'\'}".trim()', mod)
        self.assertIn('hashText    = "${emapperArgs} sif=${params.eggnog_sif}"', mod)
        self.assertIn('cacheTag    = "${params.eggnog_cache_version}_db-${dbReal}"', mod)
        # --dmnd_algo is passed to emapper but must stay out of the cache hash text
        self.assertIn("${emapperArgs} ${algoArg}", mod)
        self.assertNotIn("algoArg}\"", mod.split("hashText")[1].split("\n")[0])
        self.assertIn('eggnog_dmnd_algo', cfg)


class ConfigParams(unittest.TestCase):
    def test_new_params_are_in_config_and_schema(self):
        import json
        cfg = (NF / "conf" / "profile_BFD.config").read_text()
        schema = json.loads((NF / "nextflow_schema.json").read_text())
        props = {}
        for g in schema.get("$defs", schema.get("definitions", {})).values():
            props.update(g.get("properties", {}))
        props.update(schema.get("properties", {}))
        for name in ("eggnog_scratch_min_seqs", "eggnog_compact", "eggnog_cache_version", "eggnog_dmnd_algo"):
            self.assertIn(name, cfg)
            self.assertIn(name, props, name + " missing from nextflow_schema.json")
        self.assertEqual(props["eggnog_scratch_min_seqs"]["default"], 3000)
        self.assertIn("COMPACT_EGGNOG", (NF / "subworkflows" / "local" / "BFD_FUNCTIONAL.nf").read_text())


if __name__ == "__main__":
    unittest.main()
