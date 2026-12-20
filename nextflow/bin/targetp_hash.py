#!/usr/bin/env python3
"""TargetP store, step 1: hash the N-terminal prefix of every protein in a slice of genomes.

TargetP 2.0 reads only the first 200 residues of a protein (docs/TARGETP_SPEEDUP.md), so two
proteins with the same first 200 residues get the same result. This script gives every
protein a key = blake2b-128 (hex) of its prefix, so one TargetP run can serve all of them.

Input : --genomes  TSV, one line per genome: <locustag> TAB <protein FASTA (.gz ok)>
Output (all prefixed with --out-prefix):
  .map.tsv.gz      locustag, ord, protein_id, key        (key '-' = empty sequence, no result)
  .prefix.tsv.gz   key, prefix                           (unique within the slice)
  .genomes.tsv     locustag, status, n_proteins, n_empty (status: ok | unreadable | no_proteins)
  .empty.tsv       locustag, protein_id                  (proteins skipped for an empty sequence)

A genome that cannot be read or has no proteins is reported and left out of the map; it does
not stop the other genomes. Empty sequences are skipped and listed in .empty.tsv. A direct
`targetp` run would stop on them, so the list is how to find the genomes that have them.
"""
import argparse
import gzip
import hashlib
import sys
import zlib


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def read_fasta(path):
    """Yield (protein_id, sequence); protein_id is the first header token, as TargetP uses."""
    pid, parts = None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(parts)
                tok = line[1:].split(None, 1)
                pid, parts = (tok[0] if tok else ""), []
            else:
                parts.append(line.strip())
    if pid is not None:
        yield pid, "".join(parts)


def prefix_key(prefix):
    return hashlib.blake2b(prefix.encode(), digest_size=16).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--prefix-len", type=int, default=200)
    a = ap.parse_args()
    if a.prefix_len < 1:
        sys.exit("prefix-len must be positive")

    genomes = []
    for line in open(a.genomes):
        if line.strip():
            lt, path = line.rstrip("\n").split("\t")
            genomes.append((lt, path))
    lts = [g[0] for g in genomes]
    if len(set(lts)) != len(lts):
        dup = sorted({x for x in lts if lts.count(x) > 1})
        sys.exit(f"[ERROR] duplicate locustag in the genome list: {dup[:5]}")

    uniq = {}  # key -> prefix
    with gzip.open(f"{a.out_prefix}.map.tsv.gz", "wt") as mp, \
            open(f"{a.out_prefix}.genomes.tsv", "w") as gs, \
            open(f"{a.out_prefix}.empty.tsv", "w") as em:
        for lt, path in genomes:
            rows, n, n_empty = [], 0, 0
            try:
                for pid, seq in read_fasta(path):
                    pre = seq[: a.prefix_len]
                    if not pre:
                        n_empty += 1
                        em.write(f"{lt}\t{pid}\n")
                        key = "-"
                    else:
                        key = prefix_key(pre)
                        uniq.setdefault(key, pre)
                    rows.append(f"{lt}\t{n}\t{pid}\t{key}\n")
                    n += 1
            except (OSError, EOFError, zlib.error) as e:
                gs.write(f"{lt}\tunreadable\t0\t0\n")
                print(f"[WARN] {lt}: cannot read {path}: {e}", file=sys.stderr)
                continue
            if n == 0:
                gs.write(f"{lt}\tno_proteins\t0\t0\n")
                print(f"[WARN] {lt}: no proteins in {path}", file=sys.stderr)
                continue
            mp.writelines(rows)
            gs.write(f"{lt}\tok\t{n}\t{n_empty}\n")

    with gzip.open(f"{a.out_prefix}.prefix.tsv.gz", "wt") as pf:
        for k, pre in uniq.items():
            pf.write(f"{k}\t{pre}\n")
    print(f"genomes={len(genomes)} unique_prefixes={len(uniq)}", file=sys.stderr)


if __name__ == "__main__":
    main()
