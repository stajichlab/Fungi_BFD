#!/usr/bin/env python3
"""Seed the per-species eggNOG-mapper caches (bin/eggnog_cache.py) from emapper output that
already exists, so a first RUN_EGGNOG wave starts with warm caches.

A genome is seeded only if its existing annotation file passes these checks:
  - the proteome (input/pep) is found and readable
  - the annotation file has rows, and every row has 21 tab-separated columns
  - every query name in the annotation file is a protein of the current proteome
    (a proteome predicted again after the annotation was made fails here: seeding it
     would record the whole proteome as "no hit")
  - the share of proteins with a row is at least --min-annotated-frac (default 0.10)
A skipped genome is listed in the report with the reason. Nothing is deleted or changed
in the existing outputs. The cache is written to a new directory.

A protein with no row in a passing annotation file is stored as "no hit". That is right
only for complete emapper output; the checks above reject the usual incomplete cases but
cannot prove completeness. The cache tag and emapper arguments must match what RUN_EGGNOG
uses, or the module will not find the rows (a different path, never a wrong hit). The
defaults below are the RUN_EGGNOG defaults; tests/test_eggnog_seed_all.py compares them
with conf/profile_BFD.config.

Usage, from the run directory (the one that holds samples.csv, input/ and results/):
    python3 nextflow/bin/eggnog_cache_seed_all.py --dry-run --report seed_report.tsv
    python3 nextflow/bin/eggnog_cache_seed_all.py --jobs 4 --report seed_report.tsv
"""

import argparse
import csv
import glob
import gzip
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eggnog_cache as ec  # noqa: E402

DEFAULT_TAG = "emapper-2.1.15"
DEFAULT_DATA_DIR = "/srv/projects/db/eggNOG/LATEST"
DEFAULT_SIF = "docker://quay.io/biocontainers/eggnog-mapper:2.1.15--pyhdfd78af_0"
BASE_ARGS = "--itype proteins -m diamond --no_file_comments"
N_COLUMNS = 21


def cache_tag(tag, data_dir):
    """The tag RUN_EGGNOG puts in the cache path: <version>_db-<resolved name of the data dir>."""
    real = os.path.basename(os.path.realpath(data_dir)) if os.path.isdir(data_dir) else "unknown-db"
    return "%s_db-%s" % (tag, real)


def module_args(extra_args, sif):
    """The text RUN_EGGNOG hashes into the cache path (hashText in the module)."""
    return ("%s %s" % (BASE_ARGS, extra_args or "")).strip() + " sif=%s" % sif


def locustag_of(pep_path):
    """LOCUSTAG = text before the first '_' of the first protein name."""
    try:
        with ec.opn(pep_path) as fh:
            first = fh.readline()
    except (OSError, EOFError):
        return None
    if not first.startswith(">"):
        return None
    return first[1:].split()[0].split("_")[0] if first[1:].split() else None


def find_annotations(eggnog_dir):
    out = {}
    for p in glob.glob(os.path.join(eggnog_dir, "*", "*.emapper.annotations.gz")):
        out[os.path.basename(p).split(".")[0]] = p
    return out


def find_proteomes(pep_dir, wanted, threads=16):
    """locustag -> path, for the proteomes of the wanted locustags. Reads the first line of
    every proteome file: file names are SPECIES_STRAIN, the locustag is only in the header."""
    files = sorted(glob.glob(os.path.join(pep_dir, "*.proteins.fa.gz")) +
                   glob.glob(os.path.join(pep_dir, "*.proteins.fa")))
    files = [f for f in files if os.path.exists(f)]          # skips broken symlinks
    with ThreadPoolExecutor(threads) as ex:
        tags = list(ex.map(locustag_of, files))
    out, dup = {}, []
    for f, t in zip(files, tags):
        if t is None or t not in wanted:
            continue
        if t in out:
            dup.append((t, f))
        else:
            out[t] = f
    return out, dup


def check_pair(lt, pep, ann, min_frac):
    """Read both files. Returns (status, info, rows) where rows maps protein id -> row text
    (only for status 'ok')."""
    try:
        seqs = dict(ec.read_fasta(pep))
    except (OSError, EOFError) as exc:
        return "proteome_unreadable", str(exc), None
    rows = {}
    try:
        with ec.opn(ann) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t", 1)
                if len(parts) < 2 or line.count("\t") + 1 != N_COLUMNS:
                    return "bad_columns", "row with %d columns" % (line.count("\t") + 1), None
                rows[parts[0]] = parts[1]
    except (OSError, EOFError) as exc:
        return "annotations_unreadable", str(exc), None
    if not rows:
        return "empty_annotations", "", None
    unknown = [q for q in rows if q not in seqs]
    if unknown:
        return "stale_ids", "%d of %d annotated names not in the proteome (e.g. %s)" % (
            len(unknown), len(rows), unknown[0]), None
    frac = len(rows) / max(1, len(seqs))
    if frac < min_frac:
        return "low_annotated_fraction", "%.3f" % frac, None
    return "ok", "%d proteins, %d annotated" % (len(seqs), len(rows)), (seqs, rows)


def seed_species(job):
    """One species: validate its genomes, build one delta, compact. Runs in a worker process."""
    sp, pairs, cache_dir, tag, args, min_frac, dry_run = job
    report, entries, conflicts, header = [], {}, 0, None
    n_ok = n_prot = 0
    for lt, pep, ann in pairs:
        status, info, data = check_pair(lt, pep, ann, min_frac)
        report.append((lt, sp, status, info))
        if status != "ok":
            continue
        seqs, rows = data
        n_ok += 1
        n_prot += len(seqs)
        if header is None:
            with ec.opn(ann) as fh:
                first = fh.readline().rstrip("\n")
            header = first if first.startswith("#query") else None
        for pid, seq in seqs.items():
            s = ec.norm(seq)
            if not s:
                continue
            hx = ec.digest(seq).hex()
            row = rows.get(pid)
            new = (row is not None, row)
            old = entries.get(hx)
            if old is None:
                entries[hx] = (len(s),) + new
            elif old[1:] != new:
                conflicts += 1                       # first row kept
    added = 0
    if entries and not dry_run:
        sdir = ec.cache_path(cache_dir, sp, tag, args)
        ec.write_delta(sdir, header, [(hx, ln, has, row) for hx, (ln, has, row) in entries.items()])
        added, _c = ec.compact_one(sdir)
    stats = {"species": sp, "genomes_ok": n_ok, "genomes_skipped": len(pairs) - n_ok,
             "proteins": n_prot, "unique": len(entries),
             "no_hit": sum(1 for e in entries.values() if not e[1]),
             "conflicting_repeats": conflicts, "rows_added": added}
    return stats, report


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", default=".", help="run directory (default: current directory)")
    ap.add_argument("--samples", help="samples.csv (default: <root>/samples.csv)")
    ap.add_argument("--pep-dir", help="proteomes (default: <root>/input/pep)")
    ap.add_argument("--eggnog-dir", help="existing outputs (default: <root>/results/function/eggnog)")
    ap.add_argument("--cache-dir", help="cache root (default: <root>/results/function/eggnog_cache)")
    ap.add_argument("--tag", default=DEFAULT_TAG, help="eggnog_cache_version; the DB name is added")
    ap.add_argument("--eggnog-data-dir", default=DEFAULT_DATA_DIR,
                    help="eggnog_data_dir of the module; its resolved name is part of the cache path")
    ap.add_argument("--exclude", help="file with one LOCUSTAG per line to leave out (held-out test genomes)")
    ap.add_argument("--sif", default=DEFAULT_SIF)
    ap.add_argument("--extra-args", default="", help="the eggnog_extra_args used for the existing outputs")
    ap.add_argument("--args", help="override the whole emapper argument text (normally leave unset)")
    ap.add_argument("--species", action="append", help="only this species (repeatable)")
    ap.add_argument("--min-annotated-frac", type=float, default=0.10)
    ap.add_argument("--jobs", type=int, default=2, help="species processed at the same time")
    ap.add_argument("--dry-run", action="store_true", help="check and count; write no cache")
    ap.add_argument("--report", help="write a per-genome TSV here")
    a = ap.parse_args(argv)

    root = os.path.abspath(a.root)
    samples = a.samples or os.path.join(root, "samples.csv")
    pep_dir = a.pep_dir or os.path.join(root, "input", "pep")
    egg_dir = a.eggnog_dir or os.path.join(root, "results", "function", "eggnog")
    cache_dir = a.cache_dir or os.path.join(root, "results", "function", "eggnog_cache")
    args_text = a.args if a.args is not None else module_args(a.extra_args, a.sif)
    tag = cache_tag(a.tag, a.eggnog_data_dir)
    excluded = set()
    if a.exclude:
        with open(a.exclude) as fh:
            excluded = {l.strip() for l in fh if l.strip()}

    species_of = {}
    with open(samples, newline="") as fh:
        for r in csv.DictReader(fh):
            species_of[(r.get("LOCUSTAG") or "").strip()] = (r.get("SPECIES") or "").strip()
    ann = find_annotations(egg_dir)
    print("existing annotation files: %d" % len(ann), file=sys.stderr)
    peps, dup = find_proteomes(pep_dir, set(ann))
    print("proteomes found for them: %d" % len(peps), file=sys.stderr)

    report = []
    by_sp = {}
    for lt, path in sorted(ann.items()):
        sp = species_of.get(lt, "")
        if lt in excluded:
            report.append((lt, sp, "excluded", ""))
        elif not sp:
            report.append((lt, "", "not_in_samples_or_no_species", ""))
        elif a.species and sp not in a.species:
            continue
        elif lt not in peps:
            report.append((lt, sp, "no_proteome", ""))
        else:
            by_sp.setdefault(sp, []).append((lt, peps[lt], path))
    for lt, f in dup:
        report.append((lt, species_of.get(lt, ""), "duplicate_proteome_ignored", f))

    jobs = [(sp, prs, cache_dir, tag, args_text, a.min_annotated_frac, a.dry_run)
            for sp, prs in sorted(by_sp.items(), key=lambda kv: -len(kv[1]))]   # big species first
    print("species to process: %d (cache %s, tag %s, %s)" % (
        len(jobs), cache_dir, tag, "DRY RUN" if a.dry_run else "writing"), file=sys.stderr)
    t0 = time.time()
    all_stats = []
    if a.jobs > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(a.jobs) as ex:
            results = list(ex.map(seed_species, jobs))
    else:
        results = [seed_species(j) for j in jobs]
    for st, rep in results:
        all_stats.append(st)
        report.extend(rep)

    if a.report:
        with open(a.report, "w") as fh:
            fh.write("locustag\tspecies\tstatus\tinfo\n")
            for r in sorted(report):
                fh.write("\t".join(r) + "\n")
    print("species\tgenomes_ok\tskipped\tproteins\tunique\tno_hit\tconflicts\trows_added")
    for st in sorted(all_stats, key=lambda s: -s["proteins"]):
        print("%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d" % (
            st["species"], st["genomes_ok"], st["genomes_skipped"], st["proteins"], st["unique"],
            st["no_hit"], st["conflicting_repeats"], st["rows_added"]))
    counts = {}
    for _lt, _sp, status, _i in report:
        counts[status] = counts.get(status, 0) + 1
    ok = sum(s["genomes_ok"] for s in all_stats)
    print("genomes: %d seeded, %s; %.0f s" % (
        ok, ", ".join("%d %s" % (n, k) for k, n in sorted(counts.items()) if k != "ok") or "none skipped",
        time.time() - t0), file=sys.stderr)
    if not ok:
        sys.exit("no genome passed the checks")


if __name__ == "__main__":
    main()
