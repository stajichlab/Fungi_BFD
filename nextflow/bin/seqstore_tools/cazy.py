#!/usr/bin/env python3
"""CAZY adapter for bin/seqstore.py: dbcanlight-equivalent dbCAN HMM + dbCAN-sub search.

Run with the dbcanlight environment's python. dbcanlight 1.1.0 searches one genome with
HMMER's default Z, so its E-value is p-value x (number of proteins in the genome). The store
keeps the raw p-value (search with Z=1). write() multiplies by the genome's protein count,
applies the 1e-15 cutoff, then calls dbcanlight's own overlap filter, substrate map, writer
and conclude. Keeping p <= 1e-15 loses nothing, because Z >= 1.

  cazy.py search --fasta chunk.fa --db <CAZyDB release dir> --cpus N --out PREFIX
      writes PREFIX.payload.tsv and PREFIX.ident.json
"""
import argparse
import csv
import glob
import gzip
import hashlib
import json
import os
import shutil
import sys
import tempfile

EVALUE = 1e-15
COVERAGE = 0.35
MODES = ("cazyme", "sub")
PRESSED = (".h3m", ".h3i", ".h3f", ".h3p")


def db_files(db):
    cazyme = sorted(glob.glob(f"{db}/dbCAN-HMMdb-V*.txt"))
    mapping = sorted(glob.glob(f"{db}/fam-substrate-mapping*.tsv"))
    if not cazyme or not mapping:
        sys.exit(f"[ERROR] {db}: dbCAN-HMMdb-V*.txt or fam-substrate-mapping*.tsv not found")
    return {"cazyme": cazyme[-1], "sub": f"{db}/dbCAN-sub.hmm", "map": mapping[-1]}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while b := f.read(1 << 22):
            h.update(b)
    return h.hexdigest()


def search(a):
    import pyhmmer
    db = db_files(a.db)
    ident = {"tool": "dbcanlight-1.1.0-equivalent", "pyhmmer": pyhmmer.__version__,
             "max_pvalue": EVALUE, "min_coverage": COVERAGE}
    abc = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(a.fasta, digital=True, alphabet=abc) as f:
        seqs = f.read_block()
    out = {}
    for mode in MODES:
        path = db[mode]
        hf = pyhmmer.plan7.HMMFile(path)
        if not hf.is_pressed():
            sys.exit(f"[ERROR] {path} is not pressed (hmmpress): loading the text file takes over 1 min")
        hmms = list(hf.optimized_profiles())
        ident[mode] = {"file": os.path.basename(path), "hmms": len(hmms), "h3i_sha256": sha(path + ".h3i"),
                       "h3m_bytes": os.path.getsize(path + ".h3m")}
        for hits in pyhmmer.hmmsearch(hmms, seqs, cpus=a.cpus, Z=1):
            name, qlen = hits.query_name.decode(), hits.query_length
            for hit in hits:
                for d in hit.domains:
                    al = d.alignment
                    cov = (al.hmm_to - al.hmm_from) / qlen
                    if d.i_evalue > EVALUE or cov < COVERAGE:
                        continue
                    out.setdefault(hit.name.decode(), {}).setdefault(mode, []).append(
                        [name, qlen, hit.length, d.i_evalue, al.hmm_from, al.hmm_to, al.target_from, al.target_to, cov])
    with open(f"{a.out}.payload.tsv", "w") as f:
        for k, v in out.items():
            f.write(f"{k}\t{json.dumps(v, separators=(',', ':'))}\n")
    with open(f"{a.out}.ident.json", "w") as f:
        json.dump(ident, f, indent=1)


class Renderer:
    """Writes <locustag>.{cazymes,substrates,overview}.tsv.gz."""

    def __init__(self, args):
        # dbcanlight finds the substrate map only at $HOME/.dbcanlight, read at import.
        db = db_files(args["db"])
        home = tempfile.mkdtemp(prefix="dbcanhome_", dir=os.getcwd())
        os.mkdir(f"{home}/.dbcanlight")
        os.symlink(os.path.realpath(db["map"]), f"{home}/.dbcanlight/substrate_mapping.tsv")
        old = os.environ.get("HOME")
        os.environ["HOME"] = home
        from dbcanlight import _config, logger, pipeline
        from dbcanlight._utils import writer
        from dbcanlight.hmmsearch_parser import overlap_filter
        from dbcanlight.substrate_parser import substrate_mapping
        if old is not None:
            os.environ["HOME"] = old
        logger.setLevel("ERROR")
        self.cfg, self.conclude, self.writer = _config, pipeline.conclude, writer
        self.overlap, self.substrates = overlap_filter, substrate_mapping
        if not os.path.samefile(_config.db_path.subs_mapper, db["map"]):
            sys.exit(f"[ERROR] dbcanlight uses {_config.db_path.subs_mapper}, not {db['map']}")

    def write(self, locustag, prots, out_dir):
        from pathlib import Path
        z = len(prots)
        work = Path(tempfile.mkdtemp(prefix=f"g_{locustag}_", dir=out_dir))
        hits = {m: {} for m in MODES}
        for pid, payload in prots:
            if not payload:
                continue
            for mode, rows in json.loads(payload).items():
                keep = [[r[0], r[1], pid, r[2], r[3] * z, *r[4:]] for r in rows if r[3] * z <= EVALUE]
                if keep:
                    hits[mode][pid] = keep
        for mode in MODES:
            res = self.overlap([hits[mode]])
            if mode == "sub":
                res = self.substrates(res)
            self.writer(res, work / self.cfg.avail_modes[mode], header=getattr(self.cfg.headers, mode))
        self.conclude(work)
        # overview last: it marks a finished genome (BFD_FUNCTIONAL checks the three files)
        for t in ("cazymes", "substrates", "overview"):
            with open(work / f"{t}.tsv", "rb") as i, gzip.open(f"{out_dir}/{locustag}.{t}.tsv.gz", "wb") as o:
                shutil.copyfileobj(i, o)
        shutil.rmtree(work)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = ap.add_subparsers(dest="cmd", required=True).add_parser("search")
    s.add_argument("--fasta", required=True)
    s.add_argument("--db", required=True)
    s.add_argument("--cpus", type=int, default=1)
    s.add_argument("--out", required=True)
    search(ap.parse_args())
