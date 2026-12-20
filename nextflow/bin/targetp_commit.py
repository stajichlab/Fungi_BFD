#!/usr/bin/env python3
"""TargetP store, step 4: add the validated results of one run to the persistent store.

Store layout (all under --store):
  manifest.json              what the results mean: TargetP version, mode, prefix length, and the
                             exact libtensorflow / targetp binary checksums. One store = one library.
  parts.json                 the list of result parts, replaced by rename so readers never see a
                             half-written list.
  parts/part_NNNNNN.parquet  key, call, rest, part       (immutable)
  prefixes/part_NNNNNN.parquet  key, prefix              (immutable; allows audits and a recompute
                             under another library without re-reading 24k proteomes)
  .lock                      held while committing.

Rules: a part is written under a temporary name and renamed; it is never modified. If a key is
in two parts (two runs computed it) readers use the lowest part number. The run stops if the
chunks disagree on the library, or if the manifest names a different library than the chunks.
"""
import argparse
import datetime
import fcntl
import glob
import hashlib
import json
import os
import sys

import duckdb

MANIFEST_KEYS = ("tf_version", "libtensorflow_sha256", "libtensorflow_framework_sha256", "targetp_sha256")


def q(s):
    return "'" + s.replace("'", "''") + "'"


def atomic_json(path, obj):
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True)
    ap.add_argument("--rows", nargs="*", default=[], help="<chunk>.rows.parquet files")
    ap.add_argument("--prefixes", nargs="*", default=[], help="<chunk>.prefix.parquet files")
    ap.add_argument("--libs", nargs="*", default=[], help="<chunk>.lib.json files")
    ap.add_argument("--prefix-len", type=int, default=200)
    ap.add_argument("--run-id", default="run")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--memory-limit", default="16GB")
    ap.add_argument("--temp-dir", default=None)
    ap.add_argument("--out", default="commit.json")
    a = ap.parse_args()

    os.makedirs(os.path.join(a.store, "parts"), exist_ok=True)
    os.makedirs(os.path.join(a.store, "prefixes"), exist_ok=True)
    lock = open(os.path.join(a.store, ".lock"), "w")
    # POSIX lock (lockf), not flock: on the shared GPFS (/bigdata), flock did not exclude processes on other
    # nodes (tested 2026-12-19, r44/r45/r47 all held it for the same 45 s); lockf did. The OS drops it if we die.
    fcntl.lockf(lock, fcntl.LOCK_EX)

    mpath = os.path.join(a.store, "manifest.json")
    pjson = os.path.join(a.store, "parts.json")
    parts = json.load(open(pjson))["parts"] if os.path.exists(pjson) else []

    # Idempotent: a retry of this task, after parts.json was already replaced, must not add the same rows again.
    # The digest covers the names and sizes of this task's input files; a different chunk set gives a new digest.
    digest = hashlib.sha256(json.dumps(sorted((os.path.basename(f), os.path.getsize(f)) for f in a.rows + a.prefixes)).encode()).hexdigest()[:16]
    done = [p for p in parts if p.get("run") == a.run_id and p.get("inputs") == digest]

    result = {"run_id": a.run_id, "new_rows": 0, "part": None}
    if a.rows and done:
        print(f"[INFO] run {a.run_id} inputs {digest} already committed as part {done[0]['n']}; nothing to add", file=sys.stderr)
        result.update(part=done[0]["n"], already_committed=True)
    elif a.rows:
        libs = [json.load(open(f)) for f in a.libs]
        if not libs:
            sys.exit("[ERROR] chunk results come without library identity (*.lib.json)")
        ident = {k: libs[0].get(k) for k in MANIFEST_KEYS}
        for lj in libs[1:]:
            if {k: lj.get(k) for k in MANIFEST_KEYS} != ident:
                sys.exit(f"[ERROR] chunks of this run used different libraries: {ident} vs "
                         f"{ {k: lj.get(k) for k in MANIFEST_KEYS} }")
        if any(v is None for v in ident.values()):
            sys.exit(f"[ERROR] incomplete library identity {ident}")
        manifest = json.load(open(mpath)) if os.path.exists(mpath) else None
        if manifest is None:
            if parts:
                sys.exit("[ERROR] store has parts but no manifest.json")
            manifest = {"schema": 1, "targetp": "2.0", "organism": "non-pl", "prefix_len": a.prefix_len,
                        "created": datetime.datetime.now().isoformat(timespec="seconds"), **ident}
            atomic_json(mpath, manifest)
        else:
            for k, v in ident.items():
                if manifest.get(k) != v:
                    sys.exit(f"[ERROR] store manifest {k}={manifest.get(k)} but this run used {v}. "
                             "One store holds one library; use a new store directory.")
            if manifest.get("prefix_len") != a.prefix_len:
                sys.exit(f"[ERROR] store prefix_len {manifest.get('prefix_len')} != {a.prefix_len}")

        n = max([p["n"] for p in parts], default=0) + 1
        name = f"part_{n:06d}.parquet"
        con = duckdb.connect()
        con.execute(f"SET threads={a.threads}")
        con.execute(f"SET memory_limit={q(a.memory_limit)}")
        if a.temp_dir:
            con.execute(f"SET temp_directory={q(a.temp_dir)}")
        rl = "[" + ",".join(q(f) for f in sorted(a.rows)) + "]"
        pl = "[" + ",".join(q(f) for f in sorted(a.prefixes)) + "]"
        expect = con.execute(f"SELECT count(*), count(DISTINCT key) FROM read_parquet({rl})").fetchone()
        if expect[0] != expect[1]:
            sys.exit(f"[ERROR] {expect[0] - expect[1]} duplicate keys inside this run's results")
        for sub, sql in (("parts", f"SELECT key, call, rest, {n} AS part FROM read_parquet({rl}) ORDER BY key"),
                         ("prefixes", f"SELECT key, prefix FROM read_parquet({pl}) ORDER BY key")):
            final = os.path.join(a.store, sub, name)
            tmp = os.path.join(a.store, sub, f".tmp_{name}.{os.getpid()}")
            con.execute(f"COPY ({sql}) TO {q(tmp)} (FORMAT parquet, COMPRESSION zstd)")
            got = con.execute(f"SELECT count(*) FROM read_parquet({q(tmp)})").fetchone()[0]
            if got != expect[0]:
                os.remove(tmp)
                sys.exit(f"[ERROR] wrote {got} rows to {sub}/{name}, expected {expect[0]}")
            os.replace(tmp, final)
        parts.append({"n": n, "file": f"parts/{name}", "prefixes": f"prefixes/{name}", "rows": expect[0],
                      "run": a.run_id, "inputs": digest, "date": datetime.datetime.now().isoformat(timespec="seconds")})
        atomic_json(pjson, {"parts": parts})
        result.update(new_rows=expect[0], part=n)

    gen = hashlib.sha256(json.dumps(parts, sort_keys=True).encode()).hexdigest()[:16]
    result.update(generation=gen, store_parts=len(parts),
                  store_rows=sum(p["rows"] for p in parts))
    json.dump(result, open(a.out, "w"), indent=1)
    print(json.dumps(result), file=sys.stderr)
    fcntl.lockf(lock, fcntl.LOCK_UN)


if __name__ == "__main__":
    main()
