#!/usr/bin/env python3
"""TargetP store, step 2: decide which prefixes still need a TargetP run.

Reads the unique prefixes of every slice (targetp_hash.py .prefix.tsv.gz), removes the keys
already in the store, and writes the rest as balanced FASTA chunks. A FASTA id is the key,
so every result row carries its own key and no positional map is needed.

Output: chunk_NNNNN.fa (none when nothing is missing) and plan.json.
"""
import argparse
import json
import math
import os
import sys

import duckdb


def store_parts(store):
    pj = os.path.join(store, "parts.json")
    if not os.path.exists(pj):
        return []
    return [os.path.join(store, p["file"]) for p in json.load(open(pj))["parts"]]


def q(s):
    return "'" + s.replace("'", "''") + "'"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix-files", nargs="+", required=True)
    ap.add_argument("--store", required=True)
    ap.add_argument("--chunk-size", type=int, default=30000)
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--memory-limit", default="16GB")
    ap.add_argument("--temp-dir", default=None)
    a = ap.parse_args()
    if a.chunk_size < 1:
        sys.exit("chunk-size must be positive")

    con = duckdb.connect()
    con.execute(f"SET threads={a.threads}")
    con.execute(f"SET memory_limit={q(a.memory_limit)}")
    if a.temp_dir:
        con.execute(f"SET temp_directory={q(a.temp_dir)}")

    files = "[" + ",".join(q(f) for f in sorted(a.prefix_files)) + "]"
    src = (f"read_csv({files}, delim='\t', header=false, quote='', escape='', "
           f"columns={{'key':'VARCHAR','prefix':'VARCHAR'}}, compression='gzip')")
    # Keys only first (small), so the 200-residue text is held once, for the keys still to compute.
    n_total = con.execute(f"SELECT count(DISTINCT key) FROM {src}").fetchone()[0]

    parts = store_parts(a.store)
    if parts:
        plist = "[" + ",".join(q(p) for p in parts) + "]"
        con.execute(f"CREATE TABLE have AS SELECT DISTINCT key FROM read_parquet({plist})")
        where = "WHERE key NOT IN (SELECT key FROM have)"
    else:
        where = ""
    con.execute(f"CREATE TABLE need AS SELECT key, any_value(prefix) AS prefix FROM {src} {where} GROUP BY key")
    n_need = con.execute("SELECT count(*) FROM need").fetchone()[0]
    n_chunks = math.ceil(n_need / a.chunk_size) if n_need else 0

    if n_chunks:
        # chunk = hash(key) mod n: no window function, no second copy; sizes vary by about 1/sqrt(chunk size)
        cur = con.execute(f"SELECT hash(key) % {n_chunks} AS chunk, key, prefix FROM need ORDER BY chunk, key")
        fh, cur_chunk = None, None
        while True:
            rows = cur.fetchmany(200000)
            if not rows:
                break
            for chunk, key, prefix in rows:
                if chunk != cur_chunk:
                    if fh:
                        fh.close()
                    fh = open(os.path.join(a.out_dir, f"chunk_{chunk:05d}.fa"), "w")
                    cur_chunk = chunk
                fh.write(f">{key}\n{prefix}\n")
        if fh:
            fh.close()

    plan = {"unique_prefixes": n_total, "in_store": n_total - n_need, "to_compute": n_need,
            "chunks": n_chunks, "chunk_size": a.chunk_size, "store_parts": len(parts)}
    json.dump(plan, open(os.path.join(a.out_dir, "plan.json"), "w"), indent=1)
    print(json.dumps(plan), file=sys.stderr)


if __name__ == "__main__":
    main()
