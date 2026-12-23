#!/usr/bin/env python3
"""List what is left to scan with Infernal, and pick one genome per genus for an all-model ('full') scan.

RUN_INFERNAL in 'fungal' mode searches only Rfam families already seen in fungi (assets/rfam_fungal_models.tsv).
A genus in which no genome has had an all-model scan could hold a family that is not on that list. This script finds
those genera and writes a samples CSV with one genome for each: run it with `infernal_models: full` first.

Each finished tblout names the model file it was searched with, in the '# Target file:' line of its footer:
  .../Rfam.cm                     all models
  .../Rfam.fungal-<md5>.cm        the fungal list
A file without the final '# [ok]' line is a truncated scan and is reported, not counted as done.

The genome picked has the highest BUSCO completeness; ties go to the smaller genome, then to LOCUSTAG.

Usage: plan_infernal_scan.py --samples samples.csv --results results/function/infernal --out samples_infernal_full.csv
           [--busco tables/busco_genome.parquet] [--asm-stats tables/asm_stats.parquet] [--suppress suppress.txt]
"""
import argparse
import csv
import gzip
import os
import sys
from concurrent.futures import ThreadPoolExecutor

SUFFIX = ".rfam.tblout.gz"


def scan_mode(path):
    """'full', 'fungal', or 'incomplete', from the footer of a cmscan tblout"""
    target, ok = None, False
    try:
        with gzip.open(path, "rt") as fh:
            for line in fh:
                if line.startswith("# Target file:"):
                    target = os.path.basename(line.split(":", 1)[1].strip())
                elif line.startswith("# [ok]"):
                    ok = True
    except (EOFError, OSError):
        return "incomplete"
    if not ok or target is None:
        return "incomplete"
    return "full" if target == "Rfam.cm" else "fungal"


def finished(results):
    files = [os.path.join(d, f) for d, _, fs in os.walk(results) for f in fs if f.endswith(SUFFIX)]
    with ThreadPoolExecutor(8) as ex:
        modes = list(ex.map(scan_mode, files))
    return {os.path.basename(f)[:-len(SUFFIX)]: m for f, m in zip(files, modes)}


def genus(row):
    return (row.get("GENUS") or "").strip() or (row.get("SPECIES") or "").split(" ")[0]


def pick(rows, done, busco, size):
    """one row per genus in which no genome has a complete all-model scan"""
    groups = {}
    for r in rows:
        groups.setdefault(genus(r), []).append(r)
    out = []
    for g in sorted(groups):
        rs = groups[g]
        if any(done.get(r["LOCUSTAG"]) == "full" for r in rs):
            continue
        out.append(min(rs, key=lambda r: (-(busco.get(r["ASMID"]) or 0), size.get(r["ASMID"]) or float("inf"),
                                          r["LOCUSTAG"])))
    return out


def column(path, name):
    if not path:
        return {}
    import duckdb
    return dict(duckdb.connect().execute(f"SELECT ASMID, {name} FROM read_parquet('{path}')").fetchall())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--busco")
    ap.add_argument("--asm-stats")
    ap.add_argument("--suppress", help="ASMIDs to leave out, one per line")
    a = ap.parse_args()
    with open(a.samples, newline="") as fh:
        rd = csv.DictReader(fh)
        rows, fields = list(rd), rd.fieldnames
    if a.suppress:
        with open(a.suppress) as fh:
            skip = {ln.split("#")[0].strip() for ln in fh}
        rows = [r for r in rows if r["ASMID"] not in skip]
    done = finished(a.results)
    known = {r["LOCUSTAG"] for r in rows}
    stray = [k for k in done if k not in known]
    if len(stray) > len(done) / 2:
        sys.exit(f"ERROR: {len(stray)} of {len(done)} result files are not named by a LOCUSTAG in the samples table "
                 f"(e.g. {stray[0]}). Run scripts/one-off/migrate_infernal_to_locustag.py first.")
    busco, size = column(a.busco, "complete_pct"), column(a.asm_stats, "total_length_bp")
    chosen = pick(rows, done, busco, size)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(chosen)
    n = {m: sum(done.get(r["LOCUSTAG"]) == m for r in rows) for m in ("full", "fungal", "incomplete")}
    print(f"genomes {len(rows)}: full {n['full']}, fungal {n['fungal']}, incomplete {n['incomplete']}, "
          f"not scanned {len(rows) - sum(n.values())}; result files with no sample row {len(stray)}")
    if size:
        left = sum(size.get(r["ASMID"]) or 0 for r in rows if done.get(r["LOCUSTAG"]) in (None, "incomplete"))
        print(f"left to scan {left / 1e9:.1f} Gb, of which chosen here {sum(size.get(r['ASMID']) or 0 for r in chosen) / 1e9:.1f} Gb")
    print(f"genera without an all-model scan {len(chosen)} -> {a.out}")


if __name__ == "__main__":
    main()
