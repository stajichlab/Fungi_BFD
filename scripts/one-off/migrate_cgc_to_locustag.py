#!/usr/bin/env python3
"""One-time migration: rename results/function/cazy_cgc/ from the `out` tag to LOCUSTAG.

    before  results/function/cazy_cgc/<hash2 of out>/<out>.cgc.tsv.gz
    after   results/function/cazy_cgc/<hash2 of LOCUSTAG>/<LOCUSTAG>.cgc.tsv.gz

Same reason and same rules as migrate_infernal_to_locustag.py, whose helpers this
script uses. RUN_CAZY_CGC skips a genome when its file exists, so run this together
with the module that names files by LOCUSTAG: either one alone re-runs every genome.
Do not run it while a BFD run is writing to the store.

Nothing is deleted. Files that must not take the LOCUSTAG name move to
`cazy_cgc.superseded_<DATE>/<ACTION>/`, which no glob reads:

  UNREADABLE       the gzip member is corrupt, or the file has no CGC header line;
                   the next run makes it again
  DUPLICATE_LOSER  a file with the LOCUSTAG name is already there; that one is kept
  PHANTOM          the name is not in samples.csv

A genome without CGCs has a header-only table. That is a result, not an error.
The plan is rebuilt from disk on each run, so an interrupted run can be repeated.

Usage
-----
    migrate_cgc_to_locustag.py --runs-root /path/to/Fungi_BFD_runs            (dry run)
    migrate_cgc_to_locustag.py --runs-root /path/to/Fungi_BFD_runs --apply
"""
import argparse
import collections
import csv
import datetime
import gzip
import os
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import migrate_infernal_to_locustag as base  # noqa: E402

SUFFIX = ".cgc.tsv.gz"


def stored_files(store):
    """(stem, path) of every <stem>.cgc.tsv.gz in the bucket directories"""
    return [(name[:-len(SUFFIX)], os.path.join(store, bucket, name))
            for bucket in sorted(os.listdir(store)) if os.path.isdir(os.path.join(store, bucket))
            for name in sorted(os.listdir(os.path.join(store, bucket)))
            if name.endswith(SUFFIX) and not name.startswith(".")]


def readable(path):
    """True when the whole gzip member can be read and the first line is a CGC header"""
    try:
        with gzip.open(path, "rb") as fh:
            head = fh.readline()
            while fh.read(1 << 20):
                pass
        return head.startswith(b"CGC")
    except (OSError, EOFError, zlib.error):
        return False


def build_plan(store, out_by_lt, threads=8):
    """rows of (stem, locustag, action, source, target); target is empty unless the action is MIGRATE or DONE"""
    lt_by_out = {out: lt for lt, out in out_by_lt.items()}
    if len(lt_by_out) != len(out_by_lt):
        sys.exit("ERROR: two rows of samples.csv have the same species and strain tag; fix that first")
    plan = []
    files = stored_files(store)
    with ThreadPoolExecutor(threads) as pool:
        good = {stem for (stem, _p), ok in zip(files, pool.map(readable, [p for _s, p in files])) if ok}
    for stem, path in files:
        lt = stem if stem in out_by_lt else lt_by_out.get(stem, "")
        target = os.path.join(store, base.hash_bucket_for_type("cazy_cgc", lt), lt + SUFFIX) if lt else ""
        if stem not in good:
            plan.append((stem, lt, "UNREADABLE", path, ""))
        elif not lt:
            plan.append((stem, lt, "PHANTOM", path, ""))
        elif path == target:
            plan.append((stem, lt, "DONE", path, target))
        elif stem != lt and lt in good:
            plan.append((stem, lt, "DUPLICATE_LOSER", path, ""))
        else:
            plan.append((stem, lt, "MIGRATE", path, target))
    return plan


def apply_plan(plan, quarantine):
    """Quarantine first, so that an unreadable file never blocks the target name. Returns counts."""
    n = collections.Counter()
    for stem, _lt, action, src, dst in sorted(plan, key=lambda r: r[2] == "MIGRATE"):
        if action == "DONE":
            continue
        dst = dst or os.path.join(quarantine, action, stem + SUFFIX)
        if os.path.exists(dst):
            sys.exit(f"ERROR: {dst} exists; {src} was not moved. {dict(n)} moved so far; a new run continues.")
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        os.rename(src, dst)
        n[action] += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs-root", required=True, help="Fungi_BFD_runs (holds results/function/cazy_cgc)")
    ap.add_argument("--samples", default=os.path.join(base.REPO, "samples.csv"))
    ap.add_argument("--manifest", help="plan TSV with old and new path [results/function/cazy_cgc_migration_<DATE>.tsv]")
    ap.add_argument("--threads", type=int, default=8, help="files to read at once for the gzip check [8]")
    ap.add_argument("--apply", action="store_true", help="move the files (default: dry run)")
    a = ap.parse_args()
    function = os.path.join(a.runs_root, "results", "function")
    store = os.path.join(function, "cazy_cgc")
    if not os.path.isdir(store):
        sys.exit(f"ERROR: no such directory: {store}")
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    plan = build_plan(store, base.load_samples(a.samples), a.threads)
    manifest = a.manifest or os.path.join(function, f"cazy_cgc_migration_{stamp}.tsv")
    with open(manifest, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["stem", "locustag", "action", "source", "target"])
        w.writerows(plan)
    print(f"[{'APPLY' if a.apply else 'DRY-RUN'}] {store}\n  files: {len(plan)}")
    for action, n in sorted(collections.Counter(r[2] for r in plan).items()):
        print(f"  {action:16s} {n}")
    print(f"  manifest: {manifest}")
    if a.apply:
        print("  moved:", dict(apply_plan(plan, os.path.join(function, f"cazy_cgc.superseded_{stamp}"))))
    else:
        print("Nothing was changed. Use --apply to move the files.")


if __name__ == "__main__":
    main()
