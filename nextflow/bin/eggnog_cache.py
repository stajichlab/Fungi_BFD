#!/usr/bin/env python3
"""Per-species cache of eggNOG-mapper results, keyed by the sha256 of the protein sequence.

Why: strains of one species share most protein sequences. In a 60-genome sample of
Aspergillus fumigatus, 88% of proteins were already seen in an earlier genome. A
cached sequence needs no diamond search and no eggnog.db lookup.

Layout (one directory per species and per version tag):

    <cache_dir>/<species>/<tag>_<args-hash>/snapshot.sqlite   read-only snapshot
    <cache_dir>/<species>/<tag>_<args-hash>/deltas/*.tsv.gz   new rows, one file per task
    <cache_dir>/<species>/<tag>_<args-hash>/merged/*.tsv.gz   deltas already in the snapshot

Tasks never write the snapshot. Each task writes its own delta file (atomic rename), so
there is no locking on shared storage. `compact` merges deltas into the snapshot.

Sub-commands:
    plan     hash the proteins of a batch of genomes, look each sequence up, and write
             the sequences that are not cached to misses.faa
    assemble merge cached rows with the emapper output for the misses, write one
             <locustag>.emapper.annotations.gz per genome, and write the delta files
    compact  merge delta files into the snapshot
    seed     build deltas (and optionally compact) from existing proteins + emapper output
    stats    print the size of each cache

Only the Python standard library is used (Python 3.8+), so it runs on a compute node
with the default python3 and no environment.

Not cached: a protein with an empty sequence (it gets no annotation row).
A sequence with no emapper hit IS cached, flagged has_hit=0, so it is not searched again.
The cache key is the sequence only. The version tag and a hash of the emapper arguments
are part of the directory name, so a new eggNOG DB or new arguments never reuse old rows.
"""

import argparse
import glob
import gzip
import hashlib
import json
import os
import random
import re
import shutil
import sqlite3
import sys
import time
import uuid
import zlib

DEFAULT_HEADER = ("#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\t"
                  "Description\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\t"
                  "KEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs")
# Fewer misses than this and zero emapper hits is plausible. At or above it, zero hits means
# emapper failed, and writing "no hit" rows would poison the cache.
EMPTY_RESULT_GUARD = 20


def log(msg):
    print("[eggnog_cache] " + msg, file=sys.stderr, flush=True)


def opn(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def norm(seq):
    """Normalized sequence: upper case, no whitespace, no trailing stop."""
    return "".join(seq.split()).upper().rstrip("*")


def digest(seq):
    return hashlib.sha256(norm(seq).encode()).digest()


def read_fasta(path):
    name, buf = None, []
    with opn(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                parts = line[1:].split()
                name, buf = (parts[0] if parts else ""), []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def species_slug(species):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", species or "").strip("_") or "unknown_species"


def cache_path(cache_dir, species, tag, args_text):
    h = hashlib.sha1((args_text or "").encode()).hexdigest()[:8]
    return os.path.join(cache_dir, species_slug(species), "%s_%s" % (tag, h))


def read_manifest(path):
    """Rows of LOCUSTAG, SPECIES, PROTEINS, OUT (OUT optional), tab-separated."""
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            p = line.split("\t")
            if len(p) < 3:
                sys.exit("manifest line needs LOCUSTAG, SPECIES, PROTEINS: %r" % line)
            rows.append({"locustag": p[0], "species": p[1], "proteins": p[2],
                         "out": p[3] if len(p) > 3 else None})
    return rows


def parse_delta(path):
    """Yield ('header', text) or ('row', hex, length, has_hit, row) from one delta file."""
    try:
        with gzip.open(path, "rt") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                if line.startswith("#header\t"):
                    yield ("header", line.split("\t", 1)[1])
                    continue
                p = line.split("\t", 3)
                if len(p) < 3:
                    continue
                yield ("row", p[0], int(p[1]), p[2] == "1", p[3] if len(p) > 3 else None)
    except (EOFError, OSError) as exc:
        log("WARNING: skipping unreadable delta %s (%s)" % (path, exc))


def pack_row(row, zdict):
    """Rows are stored zlib-compressed with a per-cache dictionary: eggNOG rows share most of
    their OG, KEGG and PFAM text. 66,587 A. fumigatus rows: 41.5 MB raw, 11.2 MB packed."""
    z = zlib.compressobj(6, zdict=zdict) if zdict else zlib.compressobj(6)
    return z.compress(row.encode()) + z.flush()


def unpack_row(blob, zdict):
    d = zlib.decompressobj(zdict=zdict) if zdict else zlib.decompressobj()
    return (d.decompress(bytes(blob)) + d.flush()).decode()


def make_zdict(rows, n=3000):
    rows = list(rows)
    if len(rows) < 200:
        return b""
    random.Random(1).shuffle(rows)
    return "".join(rows[:n]).encode()[-32768:]


def _rank(has, row):
    """Sort key of a row: a hit beats no hit, then higher bit score, then lower e-value.
    eggNOG columns: query (removed), seed_ortholog, evalue, score, ..."""
    if not has or not row:
        return (0, 0.0, 0.0)
    f = row.split("\t")
    try:
        return (1, float(f[2]), -float(f[1]))
    except (IndexError, ValueError):
        return (1, 0.0, 0.0)


def better(new, old):
    """True if row `new` should replace row `old`. Each is (has_hit, row) or None. The rule is
    a strict total order on distinct rows, so the row that is kept does not depend on the
    order in which rows are seen (seeding order, delta order, task order)."""
    if old is None:
        return True
    if new is None or tuple(new) == tuple(old):
        return False
    rn, ro = _rank(*new), _rank(*old)
    if rn != ro:
        return rn > ro
    kn = ((new[1] or "").split("\t")[0], new[1] or "")      # seed ortholog id, then whole row
    ko = ((old[1] or "").split("\t")[0], old[1] or "")
    return kn < ko


class SpeciesCache:
    """Read side of one species cache. The snapshot is copied to the work dir first, so the
    shared file is read once, sequentially, and sqlite never locks a network file."""

    def __init__(self, path, workdir):
        self.path = path
        self.conn = None
        self.header = None
        self.zdict = None
        self.deltas = {}
        self.n_snapshot = 0
        snap = os.path.join(path, "snapshot.sqlite")
        if os.path.exists(snap):
            local = os.path.join(workdir, "snapshot.%s.sqlite" % uuid.uuid4().hex[:8])
            shutil.copyfile(snap, local)
            self.conn = sqlite3.connect("file:%s?mode=ro&immutable=1" % local, uri=True)
            row = self.conn.execute("select v from meta where k='header'").fetchone()
            self.header = row[0] if row else None
            zd = self.conn.execute("select v from meta where k='zdict'").fetchone()
            self.zdict = bytes(zd[0]) if zd and zd[0] else None
            self.n_snapshot = self.conn.execute("select count(*) from entries").fetchone()[0]
        for f in sorted(glob.glob(os.path.join(path, "deltas", "*.tsv.gz"))):
            for rec in parse_delta(f):
                if rec[0] == "header":
                    self.header = self.header or rec[1]
                else:
                    cur = self.deltas.get(rec[1])
                    new = (rec[3], rec[4])
                    if cur is None or better(new, cur):
                        self.deltas[rec[1]] = new

    def get(self, dig):
        """Return (has_hit, row) or None."""
        best = self.deltas.get(dig.hex())
        if self.conn is not None:
            r = self.conn.execute("select has_hit, row from entries where sha=?", (dig,)).fetchone()
            if r is not None:
                snap = (bool(r[0]), unpack_row(r[1], self.zdict) if r[0] else None)
                if best is None or better(snap, best):
                    best = snap
        return best


def atomic_write_gz(path, lines):
    d = os.path.dirname(path) or "."
    os.makedirs(d, exist_ok=True)
    tmp = os.path.join(d, ".tmp.%s.%s" % (uuid.uuid4().hex, os.path.basename(path)))
    with gzip.open(tmp, "wt") as fh:
        for line in lines:
            fh.write(line + "\n")
    os.replace(tmp, path)


def write_delta(species_dir, header, entries):
    """entries: list of (hex, length, has_hit, row). One file; returns its path."""
    name = "%s_%s.tsv.gz" % (time.strftime("%Y%m%dT%H%M%S"), uuid.uuid4().hex[:10])
    path = os.path.join(species_dir, "deltas", name)

    def gen():
        if header:
            yield "#header\t" + header
        for hx, ln, has, row in entries:
            yield "%s\t%d\t%d\t%s" % (hx, ln, 1 if has else 0, row if has else "")
    atomic_write_gz(path, gen())
    return path


# ---------------------------------------------------------------------------- plan

def cmd_plan(a):
    rows = read_manifest(a.manifest)
    os.makedirs(a.out_dir, exist_ok=True)
    caches = {}
    per_species = {}          # species -> {hex: (digest, length, sequence)}
    n_prot = 0
    for r in rows:
        sp = r["species"]
        ids_path = os.path.join(a.out_dir, "%s.ids.tsv" % r["locustag"])
        d = per_species.setdefault(sp, {})
        with open(ids_path, "w") as out:
            for pid, seq in read_fasta(r["proteins"]):
                dg = digest(seq)
                hx = dg.hex()
                out.write("%s\t%s\n" % (pid, hx))
                n_prot += 1
                if hx not in d:
                    d[hx] = (dg, len(norm(seq)), norm(seq))
    n_unique_total = sum(len(d) for d in per_species.values())
    cached_lines, miss_lines, miss_seq = [], [], {}
    n_cached = n_miss = n_hit_cached = 0
    header = None
    for sp, d in sorted(per_species.items()):
        if a.cache_dir:
            sc = SpeciesCache(cache_path(a.cache_dir, sp, a.tag, a.args), a.out_dir)
            caches[sp] = sc
            header = header or sc.header
        for hx, (dg, ln, seq) in d.items():
            if ln == 0:
                cached_lines.append("%s\t%s\t0\t" % (sp, hx))
                continue
            got = sc.get(dg) if a.cache_dir else None
            if got is not None:
                has, row = got
                cached_lines.append("%s\t%s\t%d\t%s" % (sp, hx, 1 if has else 0, row if has else ""))
                n_cached += 1
                n_hit_cached += 1 if has else 0
            else:
                miss_lines.append("%s\t%s\t%d" % (sp, hx, ln))
                miss_seq[hx] = seq
                n_miss += 1
    with open(os.path.join(a.out_dir, "cached.tsv"), "w") as fh:
        fh.write("\n".join(cached_lines) + ("\n" if cached_lines else ""))
    with open(os.path.join(a.out_dir, "misses.tsv"), "w") as fh:
        fh.write("\n".join(miss_lines) + ("\n" if miss_lines else ""))
    with open(os.path.join(a.out_dir, "misses.faa"), "w") as fh:
        for hx, seq in miss_seq.items():
            fh.write(">%s\n%s\n" % (hx, seq))
    if header:
        with open(os.path.join(a.out_dir, "header.txt"), "w") as fh:
            fh.write(header + "\n")
    stats = {"genomes": len(rows), "proteins": n_prot, "unique_per_species_total": n_unique_total,
             "cached": n_cached, "cached_with_hit": n_hit_cached, "to_search_per_species": n_miss,
             "to_search_unique": len(miss_seq),
             "cache_enabled": bool(a.cache_dir),
             "snapshot_rows": {sp: c.n_snapshot for sp, c in caches.items()},
             "delta_rows": {sp: len(c.deltas) for sp, c in caches.items()}}
    with open(os.path.join(a.out_dir, "plan.json"), "w") as fh:
        json.dump(stats, fh, indent=1)
    log("plan: %s" % json.dumps(stats))
    for sp, c in caches.items():
        if c.n_snapshot == 0 and not c.deltas:
            log("WARNING: cache for species %s is COLD (no snapshot, no deltas): %s" % (sp, c.path))
    log("cache dir: %s" % (a.cache_dir or "(cache disabled)"))
    pct = 100.0 * n_cached / max(1, n_cached + n_miss)
    log("plan: %d of %d unique sequences cached (%.1f%%); %d go to emapper"
        % (n_cached, n_cached + n_miss, pct, len(miss_seq)))


# ------------------------------------------------------------------------ assemble

def cmd_assemble(a):
    rows = read_manifest(a.manifest)
    cached = {}
    with open(os.path.join(a.plan_dir, "cached.tsv")) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t", 3)
            cached[(p[0], p[1])] = (p[2] == "1", p[3] if len(p) > 3 else None)
    misses = []
    with open(os.path.join(a.plan_dir, "misses.tsv")) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            misses.append((p[0], p[1], int(p[2])))
    unique_miss = {hx for _sp, hx, _ln in misses}

    emap, header = {}, None
    if unique_miss:
        if not a.emapper or not os.path.exists(a.emapper):
            sys.exit("ERROR: %d sequences were sent to emapper but %s does not exist"
                     % (len(unique_miss), a.emapper))
        with open(a.emapper) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                if line.startswith("#"):
                    if line.startswith("#query"):
                        header = line
                    continue
                q, rest = line.split("\t", 1)
                if q in unique_miss:
                    emap.setdefault(q, rest)
        if len(unique_miss) >= EMPTY_RESULT_GUARD and not emap:
            sys.exit("ERROR: emapper returned no annotation rows for %d sequences; refusing to "
                     "cache them as 'no hit'" % len(unique_miss))
    if header is None:
        hp = os.path.join(a.plan_dir, "header.txt")
        header = open(hp).read().rstrip("\n") if os.path.exists(hp) else DEFAULT_HEADER

    for sp, hx, _ln in misses:
        row = emap.get(hx)
        cached[(sp, hx)] = (row is not None, row)

    n_hits = 0
    for r in rows:
        sp = r["species"]
        out = r["out"]
        if not out:
            sys.exit("assemble needs an OUT column in the manifest")
        lines = [header]
        n = 0
        with open(os.path.join(a.plan_dir, "%s.ids.tsv" % r["locustag"])) as fh:
            for line in fh:
                pid, hx = line.rstrip("\n").split("\t")
                has, row = cached.get((sp, hx), (False, None))
                if has:
                    lines.append("%s\t%s" % (pid, row))
                    n += 1
        atomic_write_gz(out, lines)
        n_hits += n
        log("assemble: %s %d annotated proteins -> %s" % (r["locustag"], n, out))

    if a.cache_dir and not a.no_write and misses:
        by_sp = {}
        for sp, hx, ln in misses:
            has, row = cached[(sp, hx)]
            by_sp.setdefault(sp, []).append((hx, ln, has, row))
        for sp, entries in sorted(by_sp.items()):
            path = write_delta(cache_path(a.cache_dir, sp, a.tag, a.args), header, entries)
            log("assemble: wrote %d new cache rows for %s -> %s" % (len(entries), sp, path))
    log("assemble: %d genomes, %d annotation rows" % (len(rows), n_hits))


# --------------------------------------------------------------------------- split

def cmd_split(a):
    """Split a FASTA into chunks of at most --max-letters residues (a record is never cut).
    Writes PREFIX_1.faa, PREFIX_2.faa, ... and prints the number of chunks. Diamond 2.0.x
    changes from query-indexed to double-indexed search above about 33.5 M query letters, and
    the two modes can return different hits (docs/EGGNOG_SPEEDUP.md)."""
    chunks, cur, letters = [], [], 0
    for name, seq in read_fasta(a.fasta):
        if cur and a.max_letters and letters + len(seq) > a.max_letters:
            chunks.append(cur); cur, letters = [], 0
        cur.append((name, seq)); letters += len(seq)
    if cur:
        chunks.append(cur)
    for i, ch in enumerate(chunks, 1):
        with open("%s_%d.faa" % (a.prefix, i), "w") as fh:
            for name, seq in ch:
                fh.write(">%s\n%s\n" % (name, seq))
    print(len(chunks))


# ------------------------------------------------------------------------- compact

def _open_snapshot_rw(species_dir):
    snap = os.path.join(species_dir, "snapshot.sqlite")
    tmp = os.path.join(species_dir, ".tmp.%s.snapshot.sqlite" % uuid.uuid4().hex[:8])
    if os.path.exists(snap):
        shutil.copyfile(snap, tmp)
    conn = sqlite3.connect(tmp)
    conn.execute("pragma journal_mode=off")
    conn.execute("pragma synchronous=off")
    conn.execute("create table if not exists entries (sha blob primary key, len integer, "
                 "has_hit integer, row blob) without rowid")
    conn.execute("create table if not exists meta (k text primary key, v)")
    return conn, tmp, snap


def compact_one(species_dir, keep_deltas=False):
    deltas = sorted(glob.glob(os.path.join(species_dir, "deltas", "*.tsv.gz")))
    if not deltas:
        return 0, 0
    lock = os.path.join(species_dir, "compact.lock")
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        os.write(fd, ("%s %d\n" % (time.strftime("%FT%T"), os.getpid())).encode())
        os.close(fd)
    except FileExistsError:
        sys.exit("ERROR: %s exists; another compaction is running (remove it if it is stale)" % lock)
    try:
        conn, tmp, snap = _open_snapshot_rw(species_dir)
        zrow = conn.execute("select v from meta where k='zdict'").fetchone()
        if zrow is None:
            # first compaction of this cache: train the row dictionary on the new rows
            sample = [rec[4] for f in deltas for rec in parse_delta(f) if rec[0] == "row" and rec[3]]
            zdict = make_zdict(sample)
            conn.execute("insert into meta values ('zdict', ?)", (zdict,))
            del sample
        else:
            zdict = bytes(zrow[0]) if zrow[0] else b""
        added = conflicts = replaced = 0
        for f in deltas:
            for rec in parse_delta(f):
                if rec[0] == "header":
                    conn.execute("insert or ignore into meta values ('header', ?)", (rec[1],))
                    continue
                _t, hx, ln, has, row = rec
                dg = bytes.fromhex(hx)
                old = conn.execute("select has_hit, row from entries where sha=?", (dg,)).fetchone()
                if old is None:
                    conn.execute("insert into entries values (?,?,?,?)",
                                 (dg, ln, 1 if has else 0, pack_row(row, zdict) if has else None))
                    added += 1
                else:
                    old_row = unpack_row(old[1], zdict) if old[0] else None
                    cur = (bool(old[0]), old_row)
                    if cur != (has, row if has else None):
                        conflicts += 1
                        if better((has, row if has else None), cur):
                            conn.execute("update entries set len=?, has_hit=?, row=? where sha=?",
                                         (ln, 1 if has else 0, pack_row(row, zdict) if has else None, dg))
                            replaced += 1
        n = conn.execute("select count(*) from entries").fetchone()[0]
        conn.execute("insert or replace into meta values ('rows', ?)", (str(n),))
        conn.execute("insert or replace into meta values ('compacted', ?)", (time.strftime("%FT%T"),))
        conn.commit()
        conn.execute("vacuum")          # rows were inserted in delta order: drop the page slack
        conn.close()
        os.replace(tmp, snap)
        if not keep_deltas:
            os.makedirs(os.path.join(species_dir, "merged"), exist_ok=True)
            for f in deltas:
                os.replace(f, os.path.join(species_dir, "merged", os.path.basename(f)))
        log("compact %s: %d delta files, %d rows added, %d conflicting repeats (%d replaced by a "
            "better row), %d rows total" % (species_dir, len(deltas), added, conflicts, replaced, n))
        return added, conflicts
    finally:
        os.unlink(lock)


def cmd_compact(a):
    if a.all:
        dirs = sorted({os.path.dirname(p) for p in glob.glob(os.path.join(a.cache_dir, "*", "*", "deltas"))})
    else:
        dirs = [cache_path(a.cache_dir, a.species, a.tag, a.args)]
    for d in dirs:
        compact_one(d, a.keep_deltas)


# ---------------------------------------------------------------------------- seed

def cmd_seed(a):
    """Build deltas from genomes that already have emapper output. A protein that is in the
    FASTA but has no row in the annotations file is recorded as no hit, so only seed from
    complete emapper outputs."""
    pairs = []
    with open(a.pairs) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                pairs.append(p[:4])           # locustag, species, proteins, annotations
    per_sp = {}
    headers = {}
    conflicts = 0
    for lt, sp, pep, ann in pairs:
        rows = {}
        with opn(ann) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith("#query"):
                    headers[sp] = line
                if not line or line.startswith("#"):
                    continue
                q, rest = line.split("\t", 1)
                rows[q] = rest
        d = per_sp.setdefault(sp, {})
        for pid, seq in read_fasta(pep):
            s = norm(seq)
            if not s:
                continue
            hx = digest(seq).hex()
            row = rows.get(pid)
            new = (row is not None, row)
            if hx not in d:
                d[hx] = (len(s),) + new
            elif d[hx][1:] != new:
                conflicts += 1
                if better(new, d[hx][1:]):
                    d[hx] = (len(s),) + new
        log("seed: %s %s %d proteins" % (sp, lt, len(rows)))
    for sp, d in sorted(per_sp.items()):
        sdir = cache_path(a.cache_dir, sp, a.tag, a.args)
        entries = [(hx, ln, has, row) for hx, (ln, has, row) in d.items()]
        path = write_delta(sdir, headers.get(sp), entries)
        log("seed: %s: %d unique sequences -> %s" % (sp, len(entries), path))
        if a.compact:
            compact_one(sdir)
    log("seed: %d repeat sequences had a different row (the best row by score is kept)" % conflicts)


# --------------------------------------------------------------------------- stats

def cmd_stats(a):
    for d in sorted(glob.glob(os.path.join(a.cache_dir, "*", "*"))):
        if not os.path.isdir(d):
            continue
        n = nohit = 0
        snap = os.path.join(d, "snapshot.sqlite")
        if os.path.exists(snap):
            c = sqlite3.connect("file:%s?mode=ro&immutable=1" % snap, uri=True)
            n, nohit = c.execute("select count(*), coalesce(sum(1-has_hit),0) from entries").fetchone()
            c.close()
        nd = len(glob.glob(os.path.join(d, "deltas", "*.tsv.gz")))
        size = os.path.getsize(snap) / 1e6 if os.path.exists(snap) else 0
        print("%s\tsnapshot_rows=%d\tno_hit=%d\tpending_deltas=%d\tsnapshot_MB=%.1f" %
              (os.path.relpath(d, a.cache_dir), n, nohit, nd, size))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, need_cache=False):
        p.add_argument("--cache-dir", required=need_cache, default="",
                       help="cache root; empty disables reading and writing the cache")
        p.add_argument("--tag", default="untagged", help="version tag (emapper + eggNOG DB version)")
        p.add_argument("--args", default="", help="emapper argument text; its hash is part of the path")

    p = sub.add_parser("plan"); common(p)
    p.add_argument("--manifest", required=True); p.add_argument("--out-dir", default=".")
    p.set_defaults(fn=cmd_plan)

    p = sub.add_parser("assemble"); common(p)
    p.add_argument("--manifest", required=True); p.add_argument("--plan-dir", default=".")
    p.add_argument("--emapper", default="", help="emapper .annotations file for the misses")
    p.add_argument("--no-write", action="store_true", help="do not write delta files")
    p.set_defaults(fn=cmd_assemble)

    p = sub.add_parser("compact"); common(p, True)
    p.add_argument("--species", default=""); p.add_argument("--all", action="store_true")
    p.add_argument("--keep-deltas", action="store_true")
    p.set_defaults(fn=cmd_compact)

    p = sub.add_parser("seed"); common(p, True)
    p.add_argument("--pairs", required=True, help="TSV: LOCUSTAG, SPECIES, PROTEINS, ANNOTATIONS")
    p.add_argument("--compact", action="store_true")
    p.set_defaults(fn=cmd_seed)

    p = sub.add_parser("split")
    p.add_argument("--fasta", required=True); p.add_argument("--prefix", required=True)
    p.add_argument("--max-letters", type=int, default=0)
    p.set_defaults(fn=cmd_split)

    p = sub.add_parser("stats"); common(p, True); p.set_defaults(fn=cmd_stats)

    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
