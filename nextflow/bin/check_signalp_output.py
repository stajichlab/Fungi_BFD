#!/usr/bin/env python3
"""Check one genome's SignalP 6 output before RUN_SIGNALP stores it.

RUN_SIGNALP writes to storeDir, and storeDir skips a genome when its files exist, whatever is in them.
So a bad file that gets stored is never redone. In Nov/Dec 2026 every task on gpu05 (P100, a card the
SignalP torch build cannot use) stored two 0-byte files and ended with exit 0: 276 genomes, 552 files.

The output is accepted only if
  - prediction_results.txt has the SignalP header and exactly one row per input protein
  - output.gff3 has its header and one line per protein not predicted OTHER
Both files may be plain or .gz; a damaged .gz fails. Exit 0 when good, 1 with the reason when not.
"""
import argparse
import gzip
import sys
import zlib


def lines(path):
    with (gzip.open if path.endswith(".gz") else open)(path, "rt") as fh:
        for line in fh:
            yield line.rstrip("\n")


def check(fasta, results, gff3):
    """Return a list of problems (empty = good)."""
    try:
        n_prot = sum(1 for x in lines(fasta) if x.startswith(">"))
        res = list(lines(results))
        gff = list(lines(gff3))
    except (OSError, EOFError, zlib.error, UnicodeDecodeError) as e:
        return [f"cannot read: {e}"]
    bad = []
    if n_prot == 0:
        bad.append("the input has no proteins")
    if not res or not res[0].startswith("# SignalP"):
        bad.append("results file is empty or has no SignalP header")
    if not gff or not gff[0].startswith("##"):
        bad.append("gff3 file is empty or has no header")
    rows = [x.split("\t") for x in res if x and not x.startswith("#")]
    if len(rows) != n_prot:
        bad.append(f"{len(rows)} result rows for {n_prot} proteins")
    if any(len(r) < 3 for r in rows):
        bad.append("results file has a cut row")
    n_sp = sum(1 for r in rows if len(r) > 1 and r[1] != "OTHER")
    n_gff = sum(1 for x in gff if x and not x.startswith("#"))
    if n_gff != n_sp:
        bad.append(f"{n_gff} gff3 lines for {n_sp} predicted signal peptides")
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--gff3", required=True)
    a = ap.parse_args()
    bad = check(a.fasta, a.results, a.gff3)
    for b in bad:
        print(f"ERROR: SignalP output: {b}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
