#!/usr/bin/env python3
"""Freeze the primary data (proteins, CDS, GFF3, genome, tRNA GFF3) of every released genome in one folder.

The genome list is samples.csv minus suppress.txt. Files come from genome_annotation/<SPECIES_STRAIN>/,
not from input/, so leftover links of suppressed or relabelled genomes cannot enter a release.

  make_release_freeze.py --root RUNS --out releases/2027-01 --dry-run
  make_release_freeze.py --root RUNS --out releases/2027-01                 # symlinks (default)
  make_release_freeze.py --root RUNS --out releases/2027-01 --mode copy --md5   # self-contained; run as a job

Symlinks follow later changes of the annotation; use --mode copy for a fixed or public release.

Written to --out: pep/ cds/ gff3/ dna/ trna/ (named as in input/), samples.csv (released rows),
manifest.tsv (one line per file: LOCUSTAG, ASMID, name, type, file, bytes, md5, source),
not_annotated.tsv (rows without gene prediction, not released), suppressed.tsv.

Nothing is written if a genome has only part of its files, holds another genome's genes, shares its
name or LOCUSTAG with another row, or has results but no annotation under its current name.
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from link_renamed_genomes import sample_tag  # noqa: E402

FILES = {"pep": ("predict_results", "{n}.proteins.fa", "{n}.proteins.fa"),
         "cds": ("predict_results", "{n}.cds-transcripts.fa", "{n}.cds-transcripts.fa"),
         "gff3": ("predict_results", "{n}.gff3", "{n}.gff3"),
         "dna": ("predict_results", "{n}.scaffolds.fa", "{n}.scaffolds.fa"),
         "trna": ("predict_misc", "trnascan.no-overlaps.gff3", "{n}.trna.gff3")}
OPTIONAL = {"trna"}


def suppressed(path):
    out = {}
    for line in open(path):
        if line.strip() and line[0] != "#":
            asmid, _, why = line.rstrip("\n").partition(",")
            out[asmid.strip()] = why
    return out


def first_id(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        return f.readline()[1:].split("_")[0].strip()


def find(root, row):
    """(files {type: (source, release name)}, problem or None) of one genome."""
    name, base, got = row["_name"], root / "genome_annotation" / row["_name"], {}
    for kind, (sub, src, dst) in FILES.items():
        for ext in ("", ".gz"):
            p = base / sub / (src.format(n=name) + ext)
            if p.exists():
                got[kind] = (p, dst.format(n=name) + ext)
                break
    need = [k for k in FILES if k not in OPTIONAL]
    missing = [k for k in need if k not in got]
    if len(missing) == len(need):
        return {}, None
    if missing:
        return got, f"no {', '.join(missing)}"
    empty = [k for k in need if got[k][0].stat().st_size == 0]
    if empty:
        return got, f"empty {', '.join(empty)}"
    tag = first_id(got["pep"][0])
    return got, None if tag == row["LOCUSTAG"] else f"protein file holds genes of {tag}"


def with_results(root):
    """LOCUSTAGs that have Pfam results (result folders hold one level of hash buckets)."""
    store, tags = root / "results/function/pfam_hmmscan", set()
    if store.is_dir():
        for e in os.scandir(store):
            tags.update(n.split(".")[0] for n in (os.listdir(e.path) if e.is_dir() else [e.name]))
    return tags


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while b := f.read(1 << 22):
            h.update(b)
    return h.hexdigest()


def write_tsv(path, header, rows):
    with open(path, "w") as f:
        f.writelines("\t".join(map(str, r)) + "\n" for r in [header, *rows])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path("."))
    ap.add_argument("--samples", type=Path, help="default ROOT/samples.csv")
    ap.add_argument("--suppress", type=Path, help="default ROOT/suppress.txt")
    ap.add_argument("--out", type=Path, required=True, help="new folder")
    ap.add_argument("--mode", choices=("symlink", "copy"), default="symlink")
    ap.add_argument("--md5", action="store_true", help="add checksums to the manifest (reads every file)")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    root = a.root.resolve()
    if a.out.exists():
        sys.exit(f"{a.out} exists; a freeze is never changed, use a new name")
    sup = suppressed(a.suppress or root / "suppress.txt")
    with open(a.samples or root / "samples.csv", newline="") as f:
        rd = csv.DictReader(f)
        fields, rows = rd.fieldnames, list(rd)
    for r in rows:
        r["LOCUSTAG"], r["ASMID"] = r["LOCUSTAG"].strip(), r["ASMID"].strip()
        r["_name"] = sample_tag(r["SPECIES"], r["STRAIN"])
    keep = [r for r in rows if r["ASMID"] not in sup]
    with ThreadPoolExecutor(a.threads) as ex:
        found = list(ex.map(lambda r: find(root, r), keep))
        done = with_results(root)
        problems, released, none = [], [], []
        for r, (files, bad) in zip(keep, found):
            if not files and r["LOCUSTAG"] in done:
                bad = "has results but no annotation under this name (relabelled?)"
            if bad:
                problems.append((r["LOCUSTAG"], r["_name"], bad))
            elif files:
                released.append((r, files))
            else:
                none.append(r)
        for key in ("_name", "LOCUSTAG"):
            seen = {}
            for r, _ in released:
                if r[key] in seen:
                    problems.append((r["LOCUSTAG"], r["_name"], f"same {key.strip('_')} as {seen[r[key]]}"))
                seen[r[key]] = r["ASMID"]
        print(f"{len(rows)} rows: {len(rows) - len(keep)} suppressed, {len(none)} not annotated, "
              f"{len(released)} to release, {len(problems)} problems")
        for p in problems:
            print("PROBLEM", *p, sep="\t")
        if problems:
            sys.exit("nothing written")
        if a.dry_run:
            print("dry run: nothing written")
            return
        tmp = a.out.with_name(a.out.name + ".partial")
        for kind in FILES:
            (tmp / kind).mkdir(parents=True)

        def place(job):
            r, kind, src, dst = job
            real, to = src.resolve(), tmp / kind / dst
            if a.mode == "copy":
                shutil.copy2(real, to)
            else:
                to.symlink_to(real)
            return (r["LOCUSTAG"], r["ASMID"], r["_name"], kind, f"{kind}/{dst}", to.stat().st_size,
                    md5(to) if a.md5 else "", real)

        lines = list(ex.map(place, [(r, k, *files[k]) for r, files in released for k in FILES if k in files]))
    write_tsv(tmp / "manifest.tsv", ("LOCUSTAG", "ASMID", "NAME", "TYPE", "FILE", "BYTES", "MD5", "SOURCE"), lines)
    write_tsv(tmp / "not_annotated.tsv", ("LOCUSTAG", "ASMID", "NAME"),
              [(r["LOCUSTAG"], r["ASMID"], r["_name"]) for r in none])
    write_tsv(tmp / "suppressed.tsv", ("LOCUSTAG", "ASMID", "NAME", "REASON"),
              [(r["LOCUSTAG"], r["ASMID"], r["_name"], sup[r["ASMID"]]) for r in rows if r["ASMID"] in sup])
    with open(tmp / "samples.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(r for r, _ in released)
    tmp.rename(a.out)
    print(f"wrote {a.out}: {len(released)} genomes, {len(lines)} files, "
          f"{sum(x[5] for x in lines) / 1e9:.1f} GB ({a.mode})")


if __name__ == "__main__":
    main()
