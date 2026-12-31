#!/usr/bin/env python3
"""Swap in better gene predictions and quarantine the results made from the old ones.

Usage (from the runs folder, e.g. Fungi_BFD_runs):
  promote_reannotation.py --set set.tsv --quarantine results/superseded_20261230_earlgrey            # dry run
  promote_reannotation.py --set set.tsv --quarantine results/superseded_20261230_earlgrey --apply
  promote_reannotation.py --set set.tsv --quarantine results/superseded_20261230_earlgrey --revert

set.tsv has three tab-separated columns and no header:
  name (genome_annotation folder)   run folder holding the new prediction   LOCUSTAG

For each genome:
  1. genome_annotation/<name>/predict_results -> predict_results.pre_reannot, new copy put in its place.
     The tRNA file in predict_misc is swapped the same way. input/ links keep their names.
  2. Every per-protein result <LOCUSTAG>.* moves to <quarantine>/<function|genome_stats>/<tool>/<bucket>/.
Nothing is deleted. Moves are logged in <quarantine>/moves.tsv and --revert undoes them.

Kept in place: results that depend on the assembly only (infernal, BUSCO_genome, asm_stats, telomeres)
and folders that are already archives. Refuses while a pipeline step that may read the proteins, CDS or GFF3
of these genomes is queued or running, because its result would mix old and new gene models. Steps named for
one other genome do not count; a step on many genomes does, unless you check it and pass --ok-job. Infernal reads only the
assembly, so it may run; the assembly sequence must be the same in the old and new prediction.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ASSEMBLY_ONLY = {"infernal", "BUSCO_genome", "asm_stats", "telomeres"}
ARCHIVE = re.compile(r"superseded|archive|results_old|_cache$|_store")
NEED = (".gff3.gz", ".proteins.fa.gz", ".cds-transcripts.fa.gz", ".scaffolds.fa.gz")
TRNA = "trnascan.no-overlaps.gff3"
OLD = ".pre_reannot"
TAG = re.compile(r"F[0-9A-F]{7}")


def read_set(path):
    rows = [l.rstrip("\n").split("\t")[:3] for l in open(path) if l.strip() and l[0] != "#"]
    for r in rows:
        if len(r) != 3 or not TAG.fullmatch(r[2]):
            sys.exit(f"bad row in {path}: {r}")
    if len({r[2] for r in rows}) != len(rows) or len({r[0] for r in rows}) != len(rows):
        sys.exit(f"{path}: a genome is listed twice")
    return rows


def tool_dirs(root):
    for kind in ("function", "genome_stats"):
        base = root / "results" / kind
        if base.is_dir():
            for d in sorted(base.iterdir()):
                if d.is_dir() and d.name not in ASSEMBLY_ONLY and not ARCHIVE.search(d.name):
                    yield kind, d


def find_results(root, tags):
    """(tag, tool, path) for every <tag>.* file, in the tool folder or one bucket below it."""
    def scan(item):
        d, tool = item
        with os.scandir(d) as it:
            return [(e.name[:8], tool, Path(e.path)) for e in it
                    if e.name[:8] in tags and e.name[8:9] in (".", "_", "")]
    jobs = []
    for kind, d in tool_dirs(root):
        jobs.append((d, f"{kind}/{d.name}"))
        jobs += [(Path(e.path), f"{kind}/{d.name}") for e in os.scandir(d)
                 if e.is_dir() and e.name[:8] not in tags]
    with ThreadPoolExecutor(16) as ex:
        return sorted(x for part in ex.map(scan, jobs) for x in part)


def busy_steps(tags, ok_jobs=()):
    """Queued steps that may read the gene models of these genomes. A job named for one other genome is no risk."""
    r = subprocess.run(["squeue", "-u", os.environ["USER"], "-h", "-o", "%i|%j"], capture_output=True, text=True)
    if r.returncode:
        sys.exit("cannot read the job queue: " + r.stderr)
    busy = []
    for line in r.stdout.splitlines():
        jid, _, job = line.partition("|")
        if not job.startswith("nf-BFD") or "INFERNAL" in job or jid in ok_jobs:
            continue
        one = re.search(r"_\((F[0-9A-F]{7})\)$", job)
        if not one or one.group(1) in tags:
            busy.append(f"{jid} {job}")
    return sorted(busy)


def check(root, name, run):
    new, old = root / run / "genome_annotation" / name, root / "genome_annotation" / name
    bad = [f"new {s} missing or empty" for s in NEED
           if not (p := new / "predict_results" / (name + s)).is_file() or not p.stat().st_size]
    if not (old / "predict_results").is_dir():
        bad.append("no current predict_results")
    if (old / ("predict_results" + OLD)).exists():
        bad.append("already promoted")
    return bad


def swap(root, name, run):
    new, old = root / run / "genome_annotation" / name, root / "genome_annotation" / name
    tmp = old / "predict_results.new"
    if tmp.exists():
        sys.exit(f"{tmp} is left from an interrupted run: look at it first")
    shutil.copytree(new / "predict_results", tmp)
    a, b = ({p.name: p.stat().st_size for p in d.iterdir()} for d in (new / "predict_results", tmp))
    if a != b:
        sys.exit(f"{name}: copy differs from the source")
    (old / "predict_results").rename(old / ("predict_results" + OLD))
    tmp.rename(old / "predict_results")
    src, dst = new / "predict_misc" / TRNA, old / "predict_misc" / TRNA
    if src.is_file():
        dst.parent.mkdir(exist_ok=True)
        if dst.exists():
            dst.rename(dst.with_name(TRNA + OLD))
        shutil.copy2(src, dst)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=".", type=Path)
    ap.add_argument("--set", required=True)
    ap.add_argument("--quarantine", required=True, type=Path)
    ap.add_argument("--ok-job", action="append", default=[], metavar="JOBID",
                    help="queued job you have checked does not read these genomes (repeatable)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--apply", action="store_true")
    g.add_argument("--revert", action="store_true")
    a = ap.parse_args()
    root, rows = a.root.resolve(), read_set(a.set)
    q = a.quarantine if a.quarantine.is_absolute() else root / a.quarantine
    log = q / "moves.tsv"

    busy = busy_steps({t for _, _, t in rows}, a.ok_job)
    if busy:
        print("pipeline steps that read gene models are in the queue:\n  " + "\n  ".join(busy[:10]))
        if a.apply or a.revert:
            sys.exit("REFUSING while they run")

    if a.revert:
        moves = [l.rstrip("\n").split("\t") for l in open(log)]
        clash = [s for s, d in moves if (root / s).exists()]
        if clash:
            sys.exit(f"{len(clash)} newer results are in the way, for example {clash[0]}: move them first")
        for s, d in moves:
            (root / d).rename(root / s)
        for name, _, _ in rows:
            old = root / "genome_annotation" / name
            if (old / ("predict_results" + OLD)).exists():
                (old / "predict_results").rename(old / "predict_results.reverted")
                (old / ("predict_results" + OLD)).rename(old / "predict_results")
            t = old / "predict_misc" / TRNA
            if t.with_name(TRNA + OLD).exists():
                t.rename(t.with_name(TRNA + ".reverted"))
                t.with_name(TRNA + OLD).rename(t)
        log.rename(log.with_name("moves.reverted.tsv"))
        print(f"reverted {len(rows)} genomes, {len(moves)} result files")
        return

    bad = {n: b for n, r, _ in rows if (b := check(root, n, r))}
    for n, b in bad.items():
        print(f"PROBLEM {n}: {'; '.join(b)}")
    found = find_results(root, {t for _, _, t in rows})
    per = {}
    for t, tool, _ in found:
        per.setdefault(tool, set()).add(t)
    for tool in sorted(per):
        print(f"  {tool}: {len(per[tool])} genomes, {sum(x[1] == tool for x in found)} files")
    print(f"{len(rows)} genomes, {len(found)} result files to quarantine")
    if bad:
        sys.exit("nothing changed: fix the problems above")
    if not a.apply:
        print("dry run: nothing changed")
        return
    q.mkdir(parents=True, exist_ok=True)
    if log.exists():
        sys.exit(f"{log} exists: use a new quarantine folder")
    # Results first: if this stops halfway, a missing result is remade, a stale one would be kept.
    with open(log, "w") as f:
        for _, _, p in found:
            d = q / p.relative_to(root / "results")
            d.parent.mkdir(parents=True, exist_ok=True)
            f.write(f"{p.relative_to(root)}\t{os.path.relpath(d, root)}\n")
            f.flush()
            p.rename(d)
    for i, (name, run, _) in enumerate(rows, 1):
        swap(root, name, run)
        print(f"promoted {i}/{len(rows)} {name}", flush=True)


if __name__ == "__main__":
    main()
