#!/usr/bin/env python3
"""Sequence-keyed result store: run a per-protein tool once per distinct sequence.

Same steps as the TargetP store (docs/TARGETP_STORE_PIPELINE.md), without anything tool
specific. What differs per tool lives in bin/seqstore_tools/<tool>.py (see the README there).

  hash    slice of genomes -> protein map + distinct sequences
  plan    distinct sequences not in the store -> FASTA chunks (FASTA id = key)
  (the tool searches a chunk and writes key TAB payload for the sequences that have a result)
  pack    check a chunk's result; add an empty payload for every sequence without a result
  commit  add packed chunks to the store as one immutable part
  expand  write the per-genome files of a slice from the store

key = blake2b-128 (hex) of the exact residue string, cut to --key-len when the tool reads only
the N-terminus. Nothing else is normalised, so a key never joins two inputs a tool could treat
differently. An empty payload means "searched, no result", so it is not searched again.

Store: manifest.json (tool identity: versions, database, options), parts.json, parts/*.parquet
(key, payload, part). One store holds one identity; a commit with another identity is refused.
"""
import argparse
import csv
import datetime
import fcntl
import gzip
import hashlib
import importlib
import json
import math
import os
import sys
import zlib


def q(s):
    return "'" + str(s).replace("'", "''") + "'"


def qlist(xs):
    return "[" + ",".join(q(x) for x in xs) + "]"


def seq_key(s):
    return hashlib.blake2b(s.encode(), digest_size=16).hexdigest()


def read_fasta(path):
    """Yield (first header token, sequence)."""
    pid, parts = None, []
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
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


def connect(a):
    import duckdb
    con = duckdb.connect()
    con.execute(f"SET threads={a.threads}")
    con.execute(f"SET memory_limit={q(a.memory_limit)}")
    con.execute("SET preserve_insertion_order=false")
    if a.temp_dir:
        con.execute(f"SET temp_directory={q(a.temp_dir)}")
    return con


def store_parts(store):
    pj = os.path.join(store, "parts.json")
    if not os.path.exists(pj):
        return []
    with open(pj) as f:
        return json.load(f)["parts"]


def atomic_json(path, obj):
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def cmd_hash(a):
    with open(a.genomes) as f:
        genomes = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    lts = [g[0] for g in genomes]
    if len(set(lts)) != len(lts):
        sys.exit("[ERROR] duplicate locustag in the genome list")
    seen = set()
    with gzip.open(f"{a.out_prefix}.map.tsv.gz", "wt", compresslevel=3) as mp, \
            gzip.open(f"{a.out_prefix}.seq.tsv.gz", "wt", compresslevel=3) as sq, \
            open(f"{a.out_prefix}.genomes.tsv", "w") as gs:
        for lt, path in genomes:
            try:
                prots = list(read_fasta(path))
            except (OSError, EOFError, zlib.error) as e:
                print(f"[WARN] {lt}: cannot read {path}: {e}", file=sys.stderr)
                gs.write(f"{lt}\tunreadable\t0\n")
                continue
            ids = [p for p, _ in prots]
            if len(set(ids)) != len(ids):
                sys.exit(f"[ERROR] {lt}: duplicate protein ids")
            for i, (pid, s) in enumerate(prots):
                s = s[:a.key_len] if a.key_len else s
                k = seq_key(s) if s else "-"
                mp.write(f"{lt}\t{i}\t{pid}\t{k}\n")
                if s and k not in seen:
                    seen.add(k)
                    sq.write(f"{k}\t{s}\n")
            gs.write(f"{lt}\t{'ok' if prots else 'no_proteins'}\t{len(prots)}\n")
    print(f"genomes={len(genomes)} distinct={len(seen)}", file=sys.stderr)


def cmd_plan(a):
    con = connect(a)
    files = sorted(a.seq_files)
    src = (f"read_csv({qlist(files)}, delim='\t', header=false, quote='', escape='', filename=true, "
           "max_line_size=20000000, columns={'key':'VARCHAR','seq':'VARCHAR'}, compression='gzip')")
    # Pick one source file per key first, so the sequence text is streamed and never aggregated.
    parts = [os.path.join(a.store, p["file"]) for p in store_parts(a.store)]
    con.execute(f"CREATE TABLE pick AS SELECT key, min(filename) AS f FROM {src} GROUP BY key")
    total = con.execute("SELECT count(*) FROM pick").fetchone()[0]
    if parts:
        con.execute(f"DELETE FROM pick WHERE key IN (SELECT key FROM read_parquet({qlist(parts)}))")
    need = con.execute("SELECT count(*) FROM pick").fetchone()[0]
    n = math.ceil(need / a.chunk_size)
    written = 0
    if n:
        cur = con.execute(f"SELECT hash(s.key) % {n}, s.key, s.seq FROM {src} s "
                          "JOIN pick p ON s.key = p.key AND s.filename = p.f")
        buf, size = {}, 0

        def flush():
            for c, rows in buf.items():
                with open(os.path.join(a.out_dir, f"chunk_{c:05d}.fa"), "a") as fh:
                    fh.write("".join(rows))
            buf.clear()
        while rows := cur.fetchmany(50000):
            for c, k, s in rows:
                buf.setdefault(c, []).append(f">{k}\n{s}\n")
                size += len(s)
            written += len(rows)
            if size > 1_000_000_000:
                flush()
                size = 0
        flush()
    if written != need:
        sys.exit(f"[ERROR] wrote {written} sequences, expected {need}")
    plan = {"distinct": total, "in_store": total - need, "to_compute": need, "chunks": n}
    atomic_json(os.path.join(a.out_dir, "plan.json"), plan)
    print(json.dumps(plan), file=sys.stderr)


def cmd_pack(a):
    import pyarrow as pa
    import pyarrow.parquet as pq
    keys = []
    for k, s in read_fasta(a.fasta):
        if seq_key(s) != k:
            sys.exit(f"[ERROR] sequence does not match its key {k}")
        keys.append(k)
    pay = {}
    with open(a.payload) as f:
        for line in f:
            k, _, p = line.rstrip("\n").partition("\t")
            if k in pay or not p:
                sys.exit(f"[ERROR] duplicate or empty payload for {k}")
            pay[k] = p
    extra = set(pay) - set(keys)
    if extra or len(set(keys)) != len(keys):
        sys.exit(f"[ERROR] {len(extra)} results for sequences that are not in the chunk, or duplicate keys")
    if a.require_all and len(pay) != len(keys):
        sys.exit(f"[ERROR] {len(keys) - len(pay)} sequences have no result, but this tool reports every sequence")
    # A silent tool failure would be stored as "no result" for good.
    if len(keys) >= a.min_seqs_with_hits and not pay:
        sys.exit(f"[ERROR] no result at all for {len(keys)} sequences: refusing to store this chunk")
    keys.sort()
    pq.write_table(pa.table({"key": keys, "payload": [pay.get(k, "") for k in keys]}),
                   f"{a.out}.rows.parquet", compression="zstd")
    print(f"sequences={len(keys)} with_result={len(pay)}", file=sys.stderr)


def cmd_commit(a):
    os.makedirs(os.path.join(a.store, "parts"), exist_ok=True)
    with open(os.path.join(a.store, ".lock"), "w") as lock:
        # lockf, not flock: flock does not exclude other nodes on /bigdata (tested 2026-12-19).
        fcntl.lockf(lock, fcntl.LOCK_EX)
        idents = []
        for f in a.idents:
            with open(f) as fh:
                idents.append(json.load(fh))
        if not a.rows or not idents or any(i != idents[0] for i in idents):
            sys.exit("[ERROR] no chunks, no identity, or chunks with different identities")
        mpath = os.path.join(a.store, "manifest.json")
        parts = store_parts(a.store)
        if os.path.exists(mpath):
            with open(mpath) as fh:
                have = json.load(fh)["identity"]
            if have != idents[0]:
                sys.exit(f"[ERROR] the store holds {have}, this run used {idents[0]}: use a new store directory")
        elif parts:
            sys.exit("[ERROR] store has parts but no manifest.json")
        else:
            atomic_json(mpath, {"schema": 1, "identity": idents[0]})
        con = connect(a)
        src = f"read_parquet({qlist(sorted(a.rows))})"
        # Content digest: a retry after a completed commit must not add the rows twice.
        n, nd, dig = con.execute(f"SELECT count(*), count(DISTINCT key), "
                                 f"md5(CAST(bit_xor(hash(key, payload)) AS VARCHAR)) FROM {src}").fetchone()
        if n != nd:
            sys.exit(f"[ERROR] {n - nd} duplicate keys in this commit")
        if any(p["digest"] == dig and p["rows"] == n for p in parts):
            print("[INFO] already committed", file=sys.stderr)
        else:
            num = max((p["n"] for p in parts), default=0) + 1
            name = f"parts/part_{num:06d}.parquet"
            tmp = os.path.join(a.store, f"parts/.tmp_{num:06d}.{os.getpid()}")
            con.execute(f"COPY (SELECT key, payload, {num} AS part FROM {src} ORDER BY key) "
                        f"TO {q(tmp)} (FORMAT parquet, COMPRESSION zstd)")
            got = con.execute(f"SELECT count(*) FROM read_parquet({q(tmp)})").fetchone()[0]
            if got != n:
                os.remove(tmp)
                sys.exit(f"[ERROR] wrote {got} rows, expected {n}")
            os.replace(tmp, os.path.join(a.store, name))
            parts.append({"n": num, "file": name, "rows": n, "digest": dig,
                          "date": datetime.datetime.now().isoformat(timespec="seconds")})
            atomic_json(os.path.join(a.store, "parts.json"), {"parts": parts})
        with open(a.out, "w") as f:
            f.write(hashlib.sha256(json.dumps(parts, sort_keys=True).encode()).hexdigest()[:16] + "\n")
        print(f"parts={len(parts)} rows={sum(p['rows'] for p in parts)}", file=sys.stderr)


def cmd_expand(a):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    tool = importlib.import_module(f"seqstore_tools.{a.tool}")
    renderer = tool.Renderer(json.loads(a.tool_args))
    con = connect(a)
    con.execute(f"""CREATE TABLE m AS SELECT * FROM read_csv({q(a.map)}, delim='\t', header=false, quote='',
        escape='', compression='gzip',
        columns={{'lt':'VARCHAR','ord':'BIGINT','pid':'VARCHAR','key':'VARCHAR'}})""")
    parts = [os.path.join(a.store, p["file"]) for p in store_parts(a.store)]
    if parts:
        con.execute(f"""CREATE TABLE st AS SELECT key, arg_min(payload, part) AS payload
            FROM read_parquet({qlist(parts)}) WHERE key IN (SELECT key FROM m) GROUP BY key""")
    else:
        con.execute("CREATE TABLE st (key VARCHAR, payload VARCHAR)")
    con.execute("CREATE TABLE j AS SELECT m.*, st.payload FROM m LEFT JOIN st USING (key)")
    missing = dict(con.execute(
        "SELECT lt, count(*) FILTER (WHERE key <> '-' AND payload IS NULL) FROM j GROUP BY lt").fetchall())
    with open(a.genomes) as f:
        declared = list(csv.reader(f, delimiter="\t"))
    incomplete = 0
    with open(a.report, "w") as rp:
        rp.write("locustag\tstatus\tproteins\tmissing\n")
        for lt, status, n in declared:
            if status != "ok":
                rp.write(f"{lt}\tno_output_{status}\t{n}\t0\n")
            elif missing[lt]:
                incomplete += 1
                rp.write(f"{lt}\tincomplete\t{n}\t{missing[lt]}\n")
            else:
                # payload: None = empty sequence (never searched), '' = searched without a result
                prots = con.execute("SELECT pid, payload FROM j WHERE lt = ? ORDER BY ord", [lt]).fetchall()
                if len(prots) != int(n):
                    sys.exit(f"[ERROR] {lt}: {len(prots)} proteins in the map, {n} declared")
                renderer.write(lt, prots, a.out_dir)
                rp.write(f"{lt}\twritten\t{n}\t0\n")
    print(f"genomes={len(declared)} incomplete={incomplete}", file=sys.stderr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, fn, duck=False):
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        if duck:
            p.add_argument("--store", required=True)
            p.add_argument("--threads", type=int, default=4)
            p.add_argument("--memory-limit", default="8GB")
            p.add_argument("--temp-dir")
        return p
    p = add("hash", cmd_hash)
    p.add_argument("--genomes", required=True, help="TSV: locustag, protein FASTA")
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--key-len", type=int, default=0, help="residues the tool reads; 0 = whole protein")
    p = add("plan", cmd_plan, True)
    p.add_argument("--seq-files", nargs="+", required=True)
    p.add_argument("--chunk-size", type=int, required=True)
    p.add_argument("--out-dir", default=".")
    p = add("pack", cmd_pack)
    p.add_argument("--fasta", required=True)
    p.add_argument("--payload", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--require-all", action="store_true", help="the tool reports every sequence")
    p.add_argument("--min-seqs-with-hits", type=int, default=5000)
    p = add("commit", cmd_commit, True)
    p.add_argument("--rows", nargs="+", required=True)
    p.add_argument("--idents", nargs="+", required=True)
    p.add_argument("--out", default="generation.txt")
    p = add("expand", cmd_expand, True)
    p.add_argument("--tool", required=True)
    p.add_argument("--tool-args", default="{}", help="JSON object for the tool's Renderer")
    p.add_argument("--map", required=True)
    p.add_argument("--genomes", required=True)
    p.add_argument("--out-dir", default=".")
    p.add_argument("--report", required=True)
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
