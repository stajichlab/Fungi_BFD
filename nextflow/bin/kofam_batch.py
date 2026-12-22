#!/usr/bin/env python3
"""KOfam annotation of a batch of genomes in one pyhmmer search, with sequence deduplication.

Gives the KofamScan 1.3.0 result (KOs at or above their curated bit-score threshold) for each
genome of a batch, but searches every distinct protein sequence of the batch only once.

How it matches KofamScan (exec_annotation, which runs `hmmsearch -T 0` per profile):
  * A hit is any target with full-sequence score >= 0 (pyhmmer T=0), as in `hmmsearch -T 0`.
  * The score compared to the threshold is the full-sequence score for score_type 'full' and
    the best-domain score for 'domain'. It is rounded to 1 decimal first, because KofamScan
    reads it from hmmsearch's --tblout, which prints scores with one decimal.
  * Pass if rounded score >= round(threshold * threshold_scale, 5), as in KofamScan.
  * No E-value filter is applied (KofamScan applies one only with -E). pykofamsearch, by
    contrast, drops hits with E > 0.01 before the threshold test (pyhmmer 'included'); with
    169 KOs below 30 bits that can lose real hits.
  * E-values are computed per genome: P-value * Z, where Z is the number of sequences in that
    genome (the Z hmmsearch uses on a one-genome file). For 'domain' KOs the P-value of the
    best domain is used, which is how --tblout computes its best-domain E-value column.
    P-values and scores depend only on the HMM and the sequence, so pooling genomes and
    deduplicating sequences does not change them.
  * KOs with no threshold in ko_list (score_type '-') are skipped: KofamScan never marks them
    as above threshold, so they cannot appear in this output.

Sequence identity for deduplication: upper case, whitespace removed, trailing '*' removed
(the same normalization as bin/eggnog_cache.py). The normalized sequence is what is searched.

Input manifest (TSV, no header): LOCUSTAG  PROTEINS_FASTA[.gz]  OUTPUT_PATH
Output per genome (gzip TSV, header line, rows above threshold, in input protein order and
then by score, highest first):
    id_protein  id_ko  threshold  score  evalue  score_type  definition  enzyme_commission
Each output is written to a temp name and renamed, so a file that exists is complete.

Database: the pickle written by pykofamsearch's `serialize_kofam_models` (ko_list data and
pyhmmer HMM objects). It must be loaded with the pyhmmer version that wrote it.
"""

import argparse
import gzip
import hashlib
import os
import pickle
import sys
import time

import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence


def log(msg):
    print(f"[kofam_batch {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def opn(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def norm(seq):
    return "".join(seq.split()).upper().rstrip("*")


def read_fasta(path):
    """Yield (id, sequence). The id is the header up to the first whitespace."""
    name, buf = None, []
    with opn(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split(None, 1)[0] if line[1:].strip() else "", []
            else:
                buf.append(line.strip())
        if name is not None:
            yield name, "".join(buf)


def load_db(path):
    t = time.time()
    with opn(path, "rb") as fh:
        ko_to_data, name_to_hmm = pickle.load(fh)
    log(f"loaded {len(name_to_hmm)} HMMs, {len(ko_to_data)} KOs from {path} in {time.time() - t:.1f} s")
    return ko_to_data, name_to_hmm


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True, help="serialized KOfam database (.pkl or .pkl.gz)")
    ap.add_argument("--manifest", required=True, help="TSV: LOCUSTAG PROTEINS OUTPUT_PATH")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--threshold-scale", type=float, default=1.0)
    ap.add_argument("--stats", help="write per-batch statistics (TSV) here")
    args = ap.parse_args()

    t0 = time.time()
    genomes = []
    with open(args.manifest) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                lt, prot, out = line.rstrip("\n").split("\t")[:3]
                genomes.append((lt, prot, out))
    if not genomes:
        sys.exit("empty manifest")

    # Read every genome; map each normalized sequence to one unique index.
    seq_index = {}          # sha256 digest -> unique index
    unique_seqs = []        # index -> normalized sequence
    per_genome = []         # (locustag, out, Z, [(protein_id, unique index or None)])
    n_total = 0
    for lt, prot, out in genomes:
        rows, seen_ids = [], set()
        for pid, seq in read_fasta(prot):
            if not pid:
                sys.exit(f"{lt}: unnamed protein in {prot}")
            if pid in seen_ids:
                sys.exit(f"{lt}: duplicate protein id {pid} in {prot}")
            seen_ids.add(pid)
            s = norm(seq)
            if not s:
                rows.append((pid, None))   # counted in Z, never searched
                continue
            d = hashlib.sha256(s.encode()).digest()
            idx = seq_index.get(d)
            if idx is None:
                idx = seq_index[d] = len(unique_seqs)
                unique_seqs.append(s)
            rows.append((pid, idx))
        per_genome.append((lt, out, len(rows), rows))
        n_total += len(rows)
    n_unique = len(unique_seqs)
    log(f"{len(genomes)} genomes, {n_total} proteins, {n_unique} unique sequences "
        f"({100.0 * (1 - n_unique / max(n_total, 1)):.1f}% duplicates)")

    ko_to_data, name_to_hmm = load_db(args.db)
    hmms = []
    for ko, hmm in name_to_hmm.items():
        d = ko_to_data.get(ko, {})
        if d.get("threshold") is not None and d.get("score_type") in ("full", "domain"):
            hmms.append(hmm)
    log(f"searching {len(hmms)} HMMs with a threshold (skipped {len(name_to_hmm) - len(hmms)} without)")

    alphabet = Alphabet.amino()
    block = DigitalSequenceBlock(alphabet, [
        TextSequence(name=str(i).encode(), sequence=s).digitize(alphabet)
        for i, s in enumerate(unique_seqs)
    ])
    del unique_seqs

    # hits[unique index] -> list of (ko, score_1dp, pvalue)
    hits = {}
    t_search = time.time()
    n_hmm = 0
    for top in pyhmmer.hmmsearch(hmms, block, cpus=args.threads, T=0.0):
        ko = top.query.name.decode()
        d = ko_to_data[ko]
        thr = round(d["threshold"] * args.threshold_scale, 5)
        domain = d["score_type"] == "domain"
        for h in top:
            if not h.reported:
                continue
            if domain:
                score, pval = h.best_domain.score, h.best_domain.pvalue
            else:
                score, pval = h.score, h.pvalue
            score = round(score, 1)
            if score >= thr:
                hits.setdefault(int(h.name), []).append((ko, score, pval))
        n_hmm += 1
        if n_hmm % 2500 == 0:
            log(f"  {n_hmm}/{len(hmms)} HMMs, {time.time() - t_search:.0f} s")
    search_s = time.time() - t_search
    log(f"search done in {search_s:.1f} s; {len(hits)} unique sequences with >=1 KO")

    for v in hits.values():
        v.sort(key=lambda x: (-x[1], x[0]))

    for lt, out, z, rows in per_genome:
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        tmp = f"{os.path.dirname(out) or '.'}/.{os.path.basename(out)}.tmp.{os.getpid()}"
        n = 0
        with gzip.open(tmp, "wt") as fo:
            fo.write("id_protein\tid_ko\tthreshold\tscore\tevalue\tscore_type\tdefinition\tenzyme_commission\n")
            for pid, idx in rows:
                for ko, score, pval in hits.get(idx, ()) if idx is not None else ():
                    d = ko_to_data[ko]
                    thr = round(d["threshold"] * args.threshold_scale, 5)
                    ec = d.get("enzyme_commission") or ""
                    if isinstance(ec, (set, list, tuple)):
                        ec = ",".join(sorted(ec))
                    fo.write(f"{pid}\t{ko}\t{thr:g}\t{score:.1f}\t{pval * z:.2e}\t{d['score_type']}\t"
                             f"{d.get('definition') or ''}\t{ec}\n")
                    n += 1
        os.replace(tmp, out)
        log(f"{lt}: {z} proteins, {n} KO rows -> {out}")

    if args.stats:
        with open(args.stats, "w") as fs:
            fs.write("genomes\tproteins\tunique\thmms\tthreads\tsearch_s\ttotal_s\tpyhmmer\n")
            fs.write(f"{len(genomes)}\t{n_total}\t{n_unique}\t{len(hmms)}\t{args.threads}\t"
                     f"{search_s:.1f}\t{time.time() - t0:.1f}\t{pyhmmer.__version__}\n")
    log(f"total {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
