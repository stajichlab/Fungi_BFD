#!/usr/bin/env python3
"""test_kofam_batch.py -- tests for nextflow/bin/kofam_batch.py.

Usage: <python with pyhmmer 0.10> nextflow/tests/test_kofam_batch.py
  e.g. apptainer exec <pykofamsearch SIF> python nextflow/tests/test_kofam_batch.py

Builds a small HMM with pyhmmer (no KOfam files needed) and checks:
  1. a genome's output is the same alone and in a batch with shared sequences (dedup);
  2. E-values equal pyhmmer's own for that genome alone (P-value * Z of the genome);
  3. the threshold is applied to the score rounded to 1 decimal (as KofamScan reads tblout);
  4. KOs without a threshold are not searched;
  5. a duplicate protein id in one genome is an error.
"""
import gzip
import pickle
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import pyhmmer
from pyhmmer.easel import Alphabet, DigitalMSA, DigitalSequenceBlock, TextSequence
from pyhmmer.plan7 import Background, Builder

SCRIPT = Path(__file__).resolve().parent.parent / "bin" / "kofam_batch.py"
AA = "ACDEFGHIKLMNPQRSTVWY"
ALPHA = Alphabet.amino()


def mutate(seq, rate, rng):
    return "".join(rng.choice(AA) if rng.random() < rate else c for c in seq)


def build_hmm(name, core, rng):
    seqs = [TextSequence(name=f"s{i}".encode(), sequence=mutate(core, 0.15, rng)).digitize(ALPHA)
            for i in range(12)]
    msa = DigitalMSA(ALPHA, name=name.encode(), sequences=seqs)
    hmm, _, _ = Builder(ALPHA).build_msa(msa, Background(ALPHA))
    return hmm


def write_fasta(path, recs):
    with open(path, "w") as fh:
        for n, s in recs:
            fh.write(f">{n} desc\n{s}\n")


def read_out(path):
    with gzip.open(path, "rt") as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh]
    assert rows[0][0] == "id_protein", rows[0]
    return rows[1:]


def run(tmp, manifest_rows, db, extra=(), check=True):
    m = tmp / f"m{random.random()}.tsv"
    m.write_text("".join("\t".join(r) + "\n" for r in manifest_rows))
    return subprocess.run([sys.executable, str(SCRIPT), "--db", str(db), "--manifest", str(m),
                           "--threads", "2", *extra], capture_output=True, text=True, check=check)


def main():
    rng = random.Random(7)
    core1 = "".join(rng.choice(AA) for _ in range(120))
    core2 = "".join(rng.choice(AA) for _ in range(90))
    hmm1, hmm2, hmm3 = build_hmm("K90001", core1, rng), build_hmm("K90002", core2, rng), build_hmm("K90003", core1, rng)

    shared = [mutate(core1, 0.25, rng) for _ in range(5)] + [mutate(core2, 0.3, rng) for _ in range(3)]
    noise = lambda: "".join(rng.choice(AA) for _ in range(rng.randint(60, 300)))
    gA = [(f"AAAA_{i:06d}-T1", s) for i, s in enumerate(shared + [noise() for _ in range(30)])]
    gB = [(f"BBBB_{i:06d}-T1", s.lower() + "*") for i, s in enumerate(shared)] + \
         [(f"BBBB_{i:06d}-T1", noise()) for i in range(100, 160)]

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        write_fasta(tmp / "A.faa", gA)
        write_fasta(tmp / "B.faa", gB)

        # Scores of genome A alone, straight from pyhmmer, to place thresholds.
        blockA = DigitalSequenceBlock(ALPHA, [TextSequence(name=n.encode(), sequence=s).digitize(ALPHA) for n, s in gA])
        direct = {}
        for top in pyhmmer.hmmsearch([hmm1, hmm2], blockA, cpus=1, T=0.0):
            for h in top:
                direct[(h.name.decode(), top.query.name.decode())] = (h.score, h.evalue,
                                                                     h.best_domain.score, h.best_domain.pvalue * len(gA))
        s1 = sorted(v[0] for k, v in direct.items() if k[1] == "K90001")
        assert len(s1) >= 3, s1
        # Threshold equal to the 1-decimal rounding of a hit score: it must pass, as in KofamScan.
        pick = s1[len(s1) // 2]
        thr1 = round(pick, 1)
        ko = {
            "K90001": {"threshold": thr1, "score_type": "full", "definition": "test one [EC:1.1.1.1]", "enzyme_commission": "1.1.1.1"},
            "K90002": {"threshold": 5.0, "score_type": "domain", "definition": "test two", "enzyme_commission": None},
            "K90003": {"threshold": None, "score_type": None, "definition": "no threshold", "enzyme_commission": None},
        }
        db = tmp / "db.pkl.gz"
        with gzip.open(db, "wb") as fh:
            pickle.dump((ko, {"K90001": hmm1, "K90002": hmm2, "K90003": hmm3}), fh)

        run(tmp, [("A", str(tmp / "A.faa"), str(tmp / "alone" / "A.kofam.tsv.gz"))], db)
        r = run(tmp, [("A", str(tmp / "A.faa"), str(tmp / "batch" / "A.kofam.tsv.gz")),
                      ("B", str(tmp / "B.faa"), str(tmp / "batch" / "B.kofam.tsv.gz"))], db)
        alone, batch = read_out(tmp / "alone" / "A.kofam.tsv.gz"), read_out(tmp / "batch" / "A.kofam.tsv.gz")

        # 1. dedup: same rows alone and in a batch, and B's shared sequences were not searched twice
        assert alone == batch, (alone, batch)
        assert "unique sequences" in r.stderr and f"{len(gA) + 60} unique" in r.stderr, r.stderr
        # 4. K90003 has no threshold: never searched, never output
        assert "skipped 1 without" in r.stderr, r.stderr
        assert not any(row[1] == "K90003" for row in alone)

        for row in alone:
            pid, k, thr, score, evalue, stype = row[:6]
            full, e_full, dom, e_dom = direct[(pid, k)]
            if stype == "full":
                # 3. rounded score compared with the threshold
                assert round(full, 1) >= ko[k]["threshold"], row
                assert float(score) == round(full, 1)
                ref_e = e_full
            else:
                assert float(score) == round(dom, 1)
                ref_e = e_dom
            # 2. E-value = pyhmmer's for genome A alone (printed with 3 significant digits)
            assert abs(float(evalue) - ref_e) <= 0.006 * max(ref_e, 1e-300), (row, ref_e)
        n_full = sum(1 for row in alone if row[1] == "K90001")
        assert n_full == sum(1 for s in s1 if round(s, 1) >= thr1), (n_full, s1, thr1)
        # B's rows for the shared sequences carry B's own E-values (its Z differs from A's)
        b_rows = {(row[0].split("_")[1], row[1]): float(row[4]) for row in read_out(tmp / "batch" / "B.kofam.tsv.gz")}
        a_rows = {(row[0].split("_")[1], row[1]): float(row[4]) for row in alone}
        common = a_rows.keys() & b_rows.keys()
        assert common, "no shared hits between A and B"
        for c in common:
            if a_rows[c] > 0:
                ratio = b_rows[c] / a_rows[c]
                assert abs(ratio - len(gB) / len(gA)) < 0.01 * len(gB) / len(gA), (c, ratio)

        # 5. duplicate protein id
        write_fasta(tmp / "dup.faa", [("X_1", "MKV"), ("X_1", "MKL")])
        p = run(tmp, [("D", str(tmp / "dup.faa"), str(tmp / "d.tsv.gz"))], db, check=False)
        assert p.returncode != 0 and "duplicate protein id" in (p.stderr + p.stdout), p
    print("test_kofam_batch: all checks passed")


if __name__ == "__main__":
    main()
