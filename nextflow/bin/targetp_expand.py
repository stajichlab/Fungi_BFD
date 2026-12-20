#!/usr/bin/env python3
"""TargetP store, step 5: write one <locustag>_summary.targetp2.gz per genome from the store.

The file has the same layout as a direct `targetp -fasta <proteome>` run: two '#' header lines,
then one row per protein (ID, Prediction, noTP, SP, mTP, CS Position) in protein order. The row
text is what TargetP printed for the prefix. Only the Timestamp in the first header line
differs from a direct run (it is the time of expansion).

All-or-nothing per genome: if any protein of a genome has no result in the store, no file is
written for it and it is listed as 'incomplete'. A later run computes only the missing
prefixes and then completes the genome. Proteins with an empty sequence have no row (listed
by targetp_hash.py in .empty.tsv).

Output: <locustag>_summary.targetp2.gz and <out-prefix>.expand.tsv
        (locustag, status, rows, empty, missing).
"""
import argparse
import csv
import datetime
import gzip
import json
import os
import sys

import duckdb

HEADER2 = "# ID\tPrediction\tnoTP\tSP\tmTP\tCS Position"


def q(s):
    return "'" + s.replace("'", "''") + "'"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True, help="slice .map.tsv.gz from targetp_hash.py")
    ap.add_argument("--genomes", required=True, help="slice .genomes.tsv from targetp_hash.py")
    ap.add_argument("--store", required=True)
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--report", required=True)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--memory-limit", default="8GB")
    ap.add_argument("--temp-dir", default=None)
    a = ap.parse_args()

    pj = os.path.join(a.store, "parts.json")
    parts = [os.path.join(a.store, p["file"]) for p in json.load(open(pj))["parts"]] if os.path.exists(pj) else []

    con = duckdb.connect()
    con.execute(f"SET threads={a.threads}")
    con.execute(f"SET memory_limit={q(a.memory_limit)}")
    if a.temp_dir:
        con.execute(f"SET temp_directory={q(a.temp_dir)}")
    con.execute(f"""CREATE TABLE m AS SELECT * FROM read_csv({q(a.map)}, delim='\t', header=false,
        quote='', escape='', compression='gzip',
        columns={{'lt':'VARCHAR','ord':'BIGINT','pid':'VARCHAR','key':'VARCHAR'}})""")
    if parts:
        pl = "[" + ",".join(q(p) for p in parts) + "]"
        con.execute(f"""CREATE TABLE st AS SELECT key, arg_min(rest, part) AS rest
            FROM read_parquet({pl}) WHERE key IN (SELECT DISTINCT key FROM m) GROUP BY key""")
    else:
        con.execute("CREATE TABLE st (key VARCHAR, rest VARCHAR)")
    con.execute("""CREATE TABLE j AS SELECT m.lt, m.ord, m.pid, m.key, st.rest
                   FROM m LEFT JOIN st ON m.key = st.key""")
    stat = {r[0]: r[1:] for r in con.execute("""SELECT lt,
            count(*) FILTER (WHERE key = '-') AS empty,
            count(*) FILTER (WHERE key <> '-' AND rest IS NULL) AS missing,
            count(*) FILTER (WHERE key <> '-' AND rest IS NOT NULL) AS rows FROM j GROUP BY lt""").fetchall()}
    declared = {r[0]: r for r in csv.reader(open(a.genomes), delimiter="\t")}

    stamp = datetime.datetime.now().strftime("%Y%m%d%H%M%S")
    header = f"# TargetP-2.0\tOrganism: Non-Plant\tTimestamp: {stamp}\n{HEADER2}\n"
    complete = {lt for lt, (e, mis, r) in stat.items() if mis == 0}
    cur = con.execute("SELECT lt, pid, rest FROM j WHERE key <> '-' ORDER BY lt, ord")
    fh, cur_lt, written = None, None, {}
    while True:
        batch = cur.fetchmany(200000)
        if not batch:
            break
        for lt, pid, rest in batch:
            if lt not in complete:
                continue
            if lt != cur_lt:
                if fh:
                    fh.close()
                fh = gzip.open(os.path.join(a.out_dir, f"{lt}_summary.targetp2.gz"), "wt")
                fh.write(header)
                cur_lt, written[lt] = lt, 0
            fh.write(f"{pid}\t{rest}\n")
            written[lt] += 1
    if fh:
        fh.close()

    n_inc = 0
    with open(a.report, "w") as rp:
        rp.write("locustag\tstatus\trows\tempty\tmissing\n")
        for lt in sorted(set(stat) | set(declared)):
            e, mis, r = stat.get(lt, (0, 0, 0))
            d = declared.get(lt)
            if lt in complete and r > 0:
                if written.get(lt, 0) != r or (d and int(d[2]) - int(d[3]) != r):
                    sys.exit(f"[ERROR] {lt}: wrote {written.get(lt, 0)} rows, expected {r} "
                             f"(proteins {d[2] if d else '?'} minus {d[3] if d else '?'} empty)")
                rp.write(f"{lt}\twritten\t{r}\t{e}\t0\n")
            elif lt in stat and mis > 0:
                n_inc += 1
                rp.write(f"{lt}\tincomplete\t0\t{e}\t{mis}\n")
            else:
                # no file written and nothing to compute: no proteins, unreadable, or only empty sequences
                why = d[1] if d and d[1] != "ok" else "all_empty"
                rp.write(f"{lt}\tno_output_{why}\t0\t{e}\t0\n")
    print(f"genomes={len(stat)} written={len(complete)} incomplete={n_inc}", file=sys.stderr)
    if n_inc:
        print(f"[WARN] {n_inc} genomes are incomplete: a chunk failed or is missing; run again to finish them",
              file=sys.stderr)


if __name__ == "__main__":
    main()
