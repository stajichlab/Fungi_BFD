#!/usr/bin/env python3
"""Acceptance check after the telomere rerun: merged telomere_call against the predicted call.

Usage:
  module load duckdb
  duckdb -c "COPY (SELECT ASMID, telomere_call, telomere_denovo_unit, telomere_denovo_n_ends
             FROM read_parquet('tables/telomere_summary.parquet')) TO 'new_summary.tsv' (DELIMITER '\t', HEADER)"
  /usr/bin/python3.12 compare_after_rerun.py new_summary.tsv outputs/call_rule3.tsv.gz

The prediction (analyze_rule3.py) used the fixed finder for 9,671 genomes and the stored tables for the rest.
Expected differences: the 35 genomes that had no FASTA at prediction time, genomes added or removed since,
and genomes whose motif call changed (the motif search is not part of the prediction).
"""
import collections
import csv
import gzip
import sys

new = {r["ASMID"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
with gzip.open(sys.argv[2], "rt") as fh:
    exp = {r["asmid"]: r for r in csv.DictReader(fh, delimiter="\t")}
both = sorted(set(new) & set(exp))
print("genomes: new table", len(new), "| predicted", len(exp), "| in both", len(both))
print("only in new table:", len(set(new) - set(exp)), "| only in prediction:", len(set(exp) - set(new)))
same_call = [a for a in both if new[a]["telomere_call"] == exp[a]["rule3_call"]]
print("same telomere_call:", len(same_call), "of", len(both))
diff = collections.Counter((exp[a]["rule3_call"], new[a]["telomere_call"]) for a in both if a not in set(same_call))
for (e, n), c in sorted(diff.items(), key=lambda q: -q[1]):
    print(f"  predicted {e}\tnew {n}\t{c}")
unit = sum(1 for a in same_call if exp[a]["rule3_call"] != "motif_found"
           and (new[a]["telomere_denovo_unit"] or "", str(new[a]["telomere_denovo_n_ends"] or 0)) != (exp[a]["unit"], exp[a]["ends"]))
print("same call but another de novo unit or end count (non-motif genomes):", unit)
print("new table calls:", sorted(collections.Counter(r["telomere_call"] for r in new.values()).items(), key=lambda q: -q[1]))
