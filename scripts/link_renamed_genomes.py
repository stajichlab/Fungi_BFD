#!/usr/bin/env python3
"""Make genome_annotation/<new name>/ for genomes whose SPECIES or STRAIN changed in samples.csv.

Annotation folders and files are named SPECIES_STRAIN; results are named by LOCUSTAG. After a relabel the
pipeline looks for the new name, finds nothing, and skips the genome without an error. This makes a folder
under the new name that holds relative links to the old files, renamed to match. Nothing is moved or copied.

  link_renamed_genomes.py --map renamed.tsv            # dry run
  link_renamed_genomes.py --map renamed.tsv --apply

renamed.tsv: LOCUSTAG <tab> old folder name (no header). The new name comes from samples.csv.
Afterwards run the pipeline's setup_symlinks step to link input/.
"""
import argparse
import csv
import gzip
import os
import re
import sys
from pathlib import Path


def sample_tag(species, strain):
    """Same rule as makeSampleTag()/cleanStrain() in nextflow/modules/common/utils.nf."""
    sp = re.sub(r"['\"]", "", (species or "").strip())
    st = re.sub(r"['\"]", "", (strain or "").strip()).split(";")[0].strip().replace(":", " ")
    st = re.sub(r"^\s*\*+", "", st)
    st = re.sub(r"\*+\s*$", "", st)
    st = re.sub(r"\s*\*+\s*", "-", st)
    st = re.sub(r"[&`$|<>()]+", " ", st).strip()
    return re.sub(r"[\s/#\[\]?{}]+", "_", "_".join(x for x in (sp, st) if x))


def new_file_name(name, old, new):
    if name.startswith(old + "."):
        return new + name[len(old):]
    if name.startswith(old.lower() + "."):
        return new.lower() + name[len(old):]
    return name


def gff_tag(folder, old):
    for p in (folder / "predict_results" / f"{old}.gff3.gz", folder / "predict_results" / f"{old}.gff3"):
        if p.exists():
            with (gzip.open if p.suffix == ".gz" else open)(p, "rt") as f:
                for line in f:
                    m = re.search(r"\tID=([^_;]+)_", line)
                    if m:
                        return m.group(1)
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path("."))
    ap.add_argument("--map", required=True)
    ap.add_argument("--apply", action="store_true")
    a = ap.parse_args()
    with open(a.root / "samples.csv", newline="") as f:
        rows = {r["LOCUSTAG"].strip(): r for r in csv.DictReader(f)}
    ga, plan, bad = a.root / "genome_annotation", [], []
    for line in open(a.map):
        if not line.strip() or line[0] == "#":
            continue
        tag, old = line.rstrip("\n").split("\t")[:2]
        if tag not in rows:
            bad.append(f"{tag}: not in samples.csv")
            continue
        new, src = sample_tag(rows[tag]["SPECIES"], rows[tag]["STRAIN"]), ga / old
        if not (src / "predict_results").is_dir():
            bad.append(f"{tag}: no {src}/predict_results")
        elif gff_tag(src, old) != tag:
            bad.append(f"{tag}: {old} holds genes of {gff_tag(src, old)}")
        elif os.path.lexists(ga / new):
            bad.append(f"{tag}: {ga / new} exists")
        else:
            plan.append((tag, old, new))
    for b in bad:
        print("PROBLEM", b)
    for tag, old, new in plan:
        print(f"{tag}\t{old} -> {new}")
    if bad:
        sys.exit("nothing changed")
    if not a.apply:
        print("dry run: nothing changed")
        return
    for _, old, new in plan:
        tmp = ga / f".{new}.tmp"
        (tmp / "predict_results").mkdir(parents=True)
        for p in sorted((ga / old / "predict_results").iterdir()):
            (tmp / "predict_results" / new_file_name(p.name, old, new)).symlink_to(
                f"../../{old}/predict_results/{p.name}")
        for d in ("predict_misc", "logfiles"):
            if (ga / old / d).exists():
                (tmp / d).symlink_to(f"../{old}/{d}")
        tmp.rename(ga / new)
    print(f"linked {len(plan)} genomes")


if __name__ == "__main__":
    main()
