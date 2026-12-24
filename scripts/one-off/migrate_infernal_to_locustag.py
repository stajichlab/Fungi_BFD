#!/usr/bin/env python3
"""One-time migration: rename results/function/infernal/ from the `out` tag to
LOCUSTAG, the key every other BFD table joins on.

    before  results/function/infernal/<hash2 of out>/<out>.rfam.tblout.gz
    after   results/function/infernal/<hash2 of LOCUSTAG>/<LOCUSTAG>.rfam.tblout.gz

Why
---
`out` is makeSampleTag(SPECIES, STRAIN). It is derived, not stable: a taxonomic
rename rebuilds it, so the next run writes to a NEW path and the old file is
left behind for ever. The merge glob ("infernal/**/*.rfam.tblout.gz") reads
whatever is on disk, so an orphan keeps being merged alongside its replacement
-- two copies of one genome in infernal_rfam.parquet. CAZY reached 24 such
pairs before it moved to LOCUSTAG buckets on 2026-11-21
(migrate_cazy_to_hash_buckets.py, which this script follows).

Infernal has not drifted yet: on 2026-12-22 all 4,747 stored files mapped 1:1
to a current LOCUSTAG, with no duplicates and no phantoms. That makes this
migration a plain rename today and a cleanup later. It is also what lets
sql/merge/infernal.sql drop its samples.csv lookup entirely and read
species_prefix off the file name like every other merge.

storeDir, not publishDir
------------------------
nextflow/modules/BFD/INFERNAL/main.nf declares storeDir, which is the cache:
Nextflow skips cmscan when the declared output already exists there. This
migration and that module must be applied TOGETHER. Either alone leaves
storeDir pointing at a path with no file and re-runs cmscan for every genome --
4,747 whole-genome Rfam scans.

Nothing is deleted
------------------
Files that must not become the LOCUSTAG copy are moved whole into a quarantine
sibling, `infernal.superseded_<DATE>/`, which no glob reads:

  DUPLICATE_LOSER  another file resolves to the same LOCUSTAG; the one carrying
                   the current `out` name wins, else the newest by mtime
  PHANTOM          the `out` name is not in samples.csv at all
  UNRESOLVED       the LOCUSTAG could not be determined -- never guessed
  TRUNCATED        cmscan never wrote its final `# [ok]` line, so the scan is
                   partial. Quarantining it empties the storeDir path for that
                   genome, which is what makes the next run redo the scan.

Why TRUNCATED is checked here
-----------------------------
A partial tblout does not look partial. Measured on the live store 2026-12-23:
14 of 4,747 files lacked `# [ok]`, 11 of them exactly 512K (a block boundary,
so a truncated write rather than cmscan dying), spread over the whole 2026-12-06
to 2026-12-11 run rather than clustered at its end. Three carried 1,604 rows
each, well above the 217-row median of a complete scan, so no row-count check
would flag them. They were already in infernal_rfam.parquet, contributing
partial ncRNA inventories with no marker. RUN_INFERNAL refuses to store such a
file since PR #152, but that guard cannot reach files already stored; this can.

Resuming
--------
The plan is rebuilt from what is on disk each run and every move is skipped
when its target already exists, so re-running after an interruption continues
rather than corrupting. --dry-run (the default) writes the manifest and changes
nothing.

Usage
-----
    migrate_infernal_to_locustag.py --runs-root /path/to/Fungi_BFD_runs --dry-run
    migrate_infernal_to_locustag.py --runs-root /path/to/Fungi_BFD_runs --apply
"""
import argparse
import csv
import datetime
import importlib.util
import os
import shutil
import sys

SUFFIX = ".rfam.tblout.gz"
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# Imported, never re-implemented. A second copy of the `out` rule drifting from
# this one is the exact failure this migration exists to end: on 2026-12-22 a
# hand-written regexp for it in BFD_dashboard silently dropped 155 genomes.
_samples = _load(os.path.join(REPO, "scripts", "create_samples_file.py"), "_inf_samples")
_paths = _load(os.path.join(REPO, "nextflow", "bin", "genome_stats_paths.py"), "_inf_paths")
make_sample_tag = _samples.make_sample_tag
hash_bucket_for_type = _paths.hash_bucket_for_type


def load_samples(samples_csv):
    """LOCUSTAG -> current `out`, for every row of samples.csv."""
    out_by_lt = {}
    with open(samples_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            lt = (row.get("LOCUSTAG") or "").strip()
            if lt:
                out_by_lt[lt] = make_sample_tag(row.get("SPECIES", ""), row.get("STRAIN", ""))
    return out_by_lt


def stored_files(infernal_dir):
    """Every <stem>.rfam.tblout.gz under the bucket directories."""
    found = []
    for bucket in sorted(os.listdir(infernal_dir)):
        bdir = os.path.join(infernal_dir, bucket)
        if not os.path.isdir(bdir) or bucket.startswith("."):
            continue
        for name in sorted(os.listdir(bdir)):
            if name.endswith(SUFFIX):
                found.append((bucket, name[:-len(SUFFIX)], os.path.join(bdir, name)))
    return found


def scan_complete(path):
    """True when the tblout ends with cmscan's `# [ok]`.

    cmscan writes that line last, so its absence means the file is partial.
    Reads the whole member because gzip has no seekable tail, keeping only the
    last line; the live store is 2.3 GB, a few minutes single-threaded.
    """
    import gzip
    import zlib
    try:
        last = ""
        with gzip.open(path, "rt", errors="replace") as fh:
            for line in fh:
                if line.strip():
                    last = line
        return last.startswith("# [ok]")
    except (OSError, EOFError, zlib.error):
        # An unreadable or corrupt member is not a complete scan either.
        # zlib.error is NOT an OSError, so it must be named: a corrupt member
        # would otherwise abort the whole migration instead of being
        # quarantined. gzip.BadGzipFile is already an OSError subclass.
        return False


def build_plan(infernal_dir, out_by_lt, check_ok=True):
    """One row per stored file: (stem, locustag, action, target_bucket, reason)."""
    lt_by_out = {out: lt for lt, out in out_by_lt.items()}
    files = stored_files(infernal_dir)

    # A partial scan must not be migrated, and must not win a duplicate claim
    # over a complete file, so this is decided before anything else.
    truncated = set()
    if check_ok:
        for _bucket, stem, path in files:
            if not scan_complete(path):
                truncated.add(stem)

    resolved = {}
    for _bucket, stem, path in files:
        # Already migrated? Then the stem IS a LOCUSTAG.
        resolved[stem] = lt_by_out.get(stem) or (stem if stem in out_by_lt else None)

    # One LOCUSTAG claimed by several files: the one carrying the current `out`
    # name wins, else the newest by mtime. A tie-break, not a judgement call.
    claims = {}
    for _bucket, stem, path in files:
        lt = resolved[stem]
        if lt and stem not in truncated:
            claims.setdefault(lt, []).append((stem, path))
    winner = {}
    for lt, items in claims.items():
        if len(items) == 1:
            winner[lt] = items[0][0]
            continue
        current = out_by_lt.get(lt)
        named = [s for s, _p in items if s == current or s == lt]
        winner[lt] = named[0] if named else max(items, key=lambda ip: os.path.getmtime(ip[1]))[0]

    plan = []
    for _bucket, stem, path in files:
        lt = resolved[stem]
        if stem in truncated:
            plan.append((stem, lt or "", "TRUNCATED", "",
                         "no final '# [ok]': partial scan, quarantine to force a re-run"))
        elif lt is None:
            plan.append((stem, "", "PHANTOM", "", "stem not in samples.csv"))
        elif winner[lt] != stem:
            plan.append((stem, lt, "DUPLICATE_LOSER", "",
                         f"{winner[lt]} also resolves to {lt}"))
        else:
            plan.append((stem, lt, "MIGRATE", hash_bucket_for_type("infernal", lt),
                         "already named by LOCUSTAG" if stem == lt else f"{stem} -> {lt}"))
    return plan, {s: p for _b, s, p in files}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs-root", required=True,
                    help="Fungi_BFD_runs (holds results/function/infernal)")
    ap.add_argument("--samples", help="samples.csv [<repo>/samples.csv]")
    ap.add_argument("--infernal-dir",
                    help="override results/function/infernal under --runs-root")
    ap.add_argument("--manifest", help="where to write the plan TSV [<infernal-dir>/../]")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--dry-run", action="store_true", default=True,
                   help="write the manifest and change nothing (default)")
    g.add_argument("--apply", action="store_true", help="actually move the files")
    ap.add_argument("--no-ok-check", action="store_true",
                    help="skip the '# [ok]' completeness check (it reads every "
                         "file, a few minutes over the live store)")
    a = ap.parse_args()

    infernal_dir = a.infernal_dir or os.path.join(a.runs_root, "results", "function", "infernal")
    samples = a.samples or os.path.join(REPO, "samples.csv")
    if not os.path.isdir(infernal_dir):
        sys.exit(f"ERROR: no such directory: {infernal_dir}")

    out_by_lt = load_samples(samples)
    plan, path_by_stem = build_plan(infernal_dir, out_by_lt,
                                    check_ok=not a.no_ok_check)

    counts = {}
    for _stem, _lt, action, _b, _why in plan:
        counts[action] = counts.get(action, 0) + 1
    stamp = datetime.datetime.now().strftime("%Y%m%d")
    manifest = a.manifest or os.path.join(os.path.dirname(infernal_dir.rstrip("/")),
                                          f"infernal_migration_{stamp}.tsv")
    with open(manifest, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["stem", "locustag", "action", "target_bucket", "reason"])
        w.writerows(plan)

    mode = "APPLY" if a.apply else "DRY-RUN"
    print(f"[{mode}] {infernal_dir}")
    print(f"  files: {len(plan)}")
    for action in sorted(counts):
        print(f"  {action:16s} {counts[action]}")
    print(f"  manifest: {manifest}")

    if not a.apply:
        print("\nNothing was changed. Re-run with --apply to move the files.")
        print("Apply this together with the matching modules/BFD/INFERNAL/main.nf,")
        print("or storeDir finds no file and cmscan re-runs for every genome.")
        return

    quarantine = os.path.join(os.path.dirname(infernal_dir.rstrip("/")),
                              f"infernal.superseded_{stamp}")
    moved = skipped = parked = 0
    for stem, lt, action, bucket, _why in plan:
        src = path_by_stem[stem]
        if action == "MIGRATE":
            dst_dir = os.path.join(infernal_dir, bucket)
            dst = os.path.join(dst_dir, lt + SUFFIX)
            if os.path.abspath(src) == os.path.abspath(dst):
                skipped += 1
                continue
            if os.path.exists(dst):            # resumable: already done
                skipped += 1
                continue
            os.makedirs(dst_dir, exist_ok=True)
            shutil.move(src, dst)
            moved += 1
        else:
            dst_dir = os.path.join(quarantine, action)
            dst = os.path.join(dst_dir, stem + SUFFIX)
            if os.path.exists(dst):
                skipped += 1
                continue
            os.makedirs(dst_dir, exist_ok=True)
            shutil.move(src, dst)
            parked += 1
    print(f"  moved: {moved}  quarantined: {parked}  skipped (already done): {skipped}")
    if parked:
        print(f"  quarantine: {quarantine}  (nothing deleted; no glob reads it)")


if __name__ == "__main__":
    main()
