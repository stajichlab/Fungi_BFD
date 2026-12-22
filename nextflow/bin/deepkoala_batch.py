#!/usr/bin/env python3
"""DeepKOALA KO assignment for a batch of genomes, with sequence deduplication.

Runs the `deepkoala` command once on the distinct protein sequences of the batch, then writes one
table per genome. The prediction depends only on the sequence, not on the batch (checked
2026-12-21: 27,648 proteins, two batch settings, same KO and same call for each), so pooling and
deduplicating do not change a result.

Sequence identity: upper case, whitespace removed, trailing '*' removed (as in kofam_batch.py and
eggnog_cache.py). DeepKOALA reads '*' as an unknown residue, so a trailing '*' must go. An
internal '*' needs no recoding: DeepKOALA maps '*', X, U and any other letter to the same token.

Input manifest (TSV, no header): LOCUSTAG  PROTEINS_FASTA[.gz]  OUTPUT_PATH
Output per genome (gzip TSV, header line), one row per protein, in input order:
    id_protein  id_ko  probability  threshold  above_threshold  definition  enzyme_commission
id_ko is the best KO. Only rows with above_threshold = 1 are KO assignments; the others are kept so
that a different cut-off does not need a new run. An empty protein has an empty id_ko.
Each output is written to a temp name and renamed, so a file that exists is complete.
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
import subprocess
import sys
import tempfile
import time

HEADER = "id_protein\tid_ko\tprobability\tthreshold\tabove_threshold\tdefinition\tenzyme_commission\n"
EC = re.compile(r"\s*\[EC:([^\]]+)\]\s*$")


def log(msg):
    print(f"[deepkoala_batch {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def norm(seq):
    return "".join(seq.split()).upper().rstrip("*")


def read_fasta(path):
    """Yield (id, sequence). The id is the header up to the first whitespace."""
    name, buf = None, []
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = (line[1:].split(None, 1) or [""])[0], []
            else:
                buf.append(line.strip())
        if name is not None:
            yield name, "".join(buf)


def split_ec(description):
    """'alcohol dehydrogenase [EC:1.1.1.1 1.1.1.2]' -> ('alcohol dehydrogenase', '1.1.1.1,1.1.1.2')"""
    m = EC.search(description)
    return (description[:m.start()], ",".join(m[1].split())) if m else (description, "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True, help="TSV: LOCUSTAG PROTEINS OUTPUT_PATH")
    ap.add_argument("--release", required=True, help="model release, YYYYMM")
    ap.add_argument("--device", default="cuda", choices=["cuda", "cpu"])
    ap.add_argument("--tmp", help="directory for the pooled FASTA and CSV (default: system temp)")
    ap.add_argument("--deepkoala", default="deepkoala", help="deepkoala command")
    ap.add_argument("--stats", help="write per-batch statistics (TSV) here")
    a = ap.parse_args()

    t0 = time.time()
    with open(a.manifest) as fh:
        genomes = [line.rstrip("\n").split("\t")[:3] for line in fh if line.strip()]
    if not genomes:
        sys.exit("empty manifest")

    with tempfile.TemporaryDirectory(dir=a.tmp, prefix="deepkoala.") as tmp:
        faa, res = os.path.join(tmp, "unique.faa"), os.path.join(tmp, "unique.csv")
        index, per_genome, total = {}, [], 0
        with open(faa, "w") as fo:
            for lt, prot, out in genomes:
                rows, seen = [], set()
                for pid, seq in read_fasta(prot):
                    if not pid:
                        sys.exit(f"{lt}: unnamed protein in {prot}")
                    if pid in seen:
                        sys.exit(f"{lt}: duplicate protein id {pid} in {prot}")
                    seen.add(pid)
                    s = norm(seq)
                    i = None
                    if s:
                        d = hashlib.sha256(s.encode()).digest()
                        i = index.get(d)
                        if i is None:
                            i = index[d] = len(index)
                            fo.write(f">{i}\n{s}\n")
                    rows.append((pid, i))
                if not rows:
                    sys.exit(f"{lt}: no proteins in {prot}")
                per_genome.append((lt, out, rows))
                total += len(rows)
        n = len(index)
        del index
        log(f"{len(genomes)} genomes, {total} proteins, {n} distinct sequences, read in {time.time() - t0:.0f} s")

        t1 = time.time()
        subprocess.run([a.deepkoala, "-i", faa, "-o", res, "-m", "full", "-d", a.release,
                        "--device", a.device, "--detail", "--description"], check=True)
        predict_s = time.time() - t1
        log(f"predicted in {predict_s:.0f} s")

        result = [None] * n
        text = {}
        with open(res, newline="") as fh:
            for r in csv.DictReader(fh):
                desc = r["description"]
                if desc not in text:
                    text[desc] = "\t".join(split_ec(desc))
                result[int(r["name"])] = (f"{r['predict_label']}\t{r['probability']}\t{r['threshold']}\t"
                                          f"{1 if r['annotate'] == '*' else 0}\t{text[desc]}\n")
    missing = sum(r is None for r in result)
    if missing:
        sys.exit(f"deepkoala returned no row for {missing} of {n} sequences")

    for lt, out, rows in per_genome:
        d = os.path.dirname(out) or "."
        os.makedirs(d, exist_ok=True)
        part = os.path.join(d, f".{os.path.basename(out)}.tmp.{os.getpid()}")
        with gzip.open(part, "wt", compresslevel=6) as fo:
            fo.write(HEADER)
            for pid, i in rows:
                fo.write(f"{pid}\t" + (result[i] if i is not None else "\t\t\t0\t\t\n"))
        os.replace(part, out)

    wall = time.time() - t0
    log(f"total {wall:.0f} s")
    if a.stats:
        with open(a.stats, "w") as fs:
            fs.write("genomes\tproteins\tunique\trelease\tdevice\tpredict_s\ttotal_s\n")
            fs.write(f"{len(genomes)}\t{total}\t{n}\t{a.release}\t{a.device}\t{predict_s:.1f}\t{wall:.1f}\n")


if __name__ == "__main__":
    main()
