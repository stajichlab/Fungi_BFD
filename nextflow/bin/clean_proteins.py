#!/usr/bin/env python3
"""Make a protein FASTA safe for tools that cannot read '*' (stop codon).

- '*' at the end of a protein is removed (the normal stop, not a residue).
- '*' inside a protein is recoded to X (default) or removed (--internal remove).
  X keeps the length, so residue positions in the tool's output still match the original protein.
  With 'remove', positions after the stop shift.

Headers, record order and record count do not change. The script fails if the input has no records,
has text before the first header, or has a protein that is empty after cleaning.
Counts go to stderr; --report writes one line per changed protein (id, trailing, internal).

Tools known to need this (measured on BFD, 2026-12-21):
  Phobius  exits 100 for the whole file if one protein has a '*'
  PredGPI  stops at the first protein with a '*' in its last 40 residues

Standard library only, Python 3.6+, so it runs in any tool's environment.

Usage: clean_proteins.py -i proteins.fa[.gz] -o clean.faa [--internal X|remove] [--report changed.tsv]
"""
import argparse
import gzip
import sys


def clean(seq, internal="X"):
    """Return (clean sequence, trailing stops removed, internal stops changed)."""
    body = seq.rstrip("*")
    return body.replace("*", "X" if internal == "X" else ""), len(seq) - len(body), body.count("*")


def read_fasta(handle):
    header, parts = None, []
    for line in handle:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(parts)
            header, parts = line, []
        elif line.strip():
            if header is None:
                raise ValueError("text before the first FASTA header")
            parts.append("".join(line.split()))
    if header is not None:
        yield header, "".join(parts)


def open_in(path):
    if path == "-":
        return sys.stdin
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="protein FASTA, plain or gzip; - for stdin")
    ap.add_argument("-o", "--output", default="-", help="clean FASTA, plain text; - for stdout (default)")
    ap.add_argument("--internal", choices=["X", "remove"], default="X", help="what to do with an internal '*'")
    ap.add_argument("--report", help="TSV of the changed proteins")
    ap.add_argument("--width", type=int, default=60, help="residues per line")
    a = ap.parse_args(argv)

    n = 0
    changed = []
    out = sys.stdout if a.output == "-" else open(a.output, "w")
    try:
        for header, seq in read_fasta(open_in(a.input)):
            n += 1
            new, trailing, internal = clean(seq, a.internal)
            name = (header[1:].split() or [""])[0]
            if not new:
                raise ValueError("protein '%s' is empty after cleaning" % name)
            if trailing or internal:
                changed.append((name, trailing, internal))
            out.write(header + "\n")
            for i in range(0, len(new), a.width):
                out.write(new[i:i + a.width] + "\n")
        if n == 0:
            raise ValueError("no FASTA records in the input")
    except ValueError as e:
        sys.exit("[clean_proteins] ERROR: %s" % e)
    finally:
        if out is not sys.stdout:
            out.close()
    if a.report:
        with open(a.report, "w") as r:
            r.write("protein\ttrailing_stops\tinternal_stops\n")
            r.writelines("%s\t%d\t%d\n" % c for c in changed)
    sys.stderr.write("[clean_proteins] %d proteins; '*' removed from the end of %d; internal '*' %s in %d\n" % (
        n, sum(1 for c in changed if c[1]), "recoded to X" if a.internal == "X" else "removed",
        sum(1 for c in changed if c[2])))


if __name__ == "__main__":
    main()
