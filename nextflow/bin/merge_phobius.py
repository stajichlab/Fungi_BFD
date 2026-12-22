#!/usr/bin/env python3
"""Merge per-species phobius.pl -short output into a tables-loadable CSV.

-short format columns: SEQENCE ID  TM  SP  PREDICTION (phobius.pl spells it that way,
with a space, so the header line splits into "SEQENCE" and "ID").
"""

import csv
import gzip
import sys
import argparse

from merge_manifest import add_input_args, input_paths


def main():
    parser = argparse.ArgumentParser(description="Merge Phobius -short results")
    add_input_args(parser, "short_txts", "*.phobius.short.txt.gz files")
    parser.add_argument("-o", "--outfile", default="phobius.csv")
    args = parser.parse_args()
    files = input_paths(parser, args, "short_txts")

    with open(args.outfile, "w", newline="") as of:
        w = csv.writer(of)
        w.writerow(['species_prefix', 'protein_id', 'tm_count', 'sp_predicted', 'prediction'])
        for f in files:
            with gzip.open(f, "rt") as fh:
                for line in fh:
                    fields = line.split()
                    if len(fields) < 4 or fields[0] in ("SEQENCE", "SEQENCE_ID"):
                        continue
                    protein_id, tm_count, sp, prediction = fields[0], fields[1], fields[2], fields[3]
                    if tm_count == "0" and sp == "0":
                        continue
                    w.writerow([protein_id.split("_")[0], protein_id, tm_count,
                                "Y" if sp != "0" else "N", prediction])

    print(f"Written: {args.outfile}", file=sys.stderr)


if __name__ == "__main__":
    main()
