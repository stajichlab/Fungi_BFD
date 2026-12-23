#!/usr/bin/env python3
"""Merge per-genome tRNAscan-SE (overlap-filtered) GFF3 into a tables-loadable CSV.

The input files are <LOCUSTAG>.trnascan.no-overlaps.gff3.gz, so species_prefix
comes straight off the file name. Until 2026-12-22 RUN_TRNASCAN named them after
meta.id -- the `<out>` tag -- and this merge wrote `name.split(".")[0]` into a
column called species_prefix. That was the `<out>` tag cut at its first dot
(Absidia_glauca_CBS_101.48... -> Absidia_glauca_CBS_101), the same truncation
fixed in the Infernal merge on 2026-11-06, under a column name claiming to be
the standard key. trnascan.parquet had never been built, so no shipped table
carried it.

How often that bit, measured on the 348 files in Fungi_BFD_runs/trnascan_archive:
44 (12.6%) have a dot in the `<out>` name, and split('.')[0] collapses the 348
into 341 keys -- 5 collisions merging 12 distinct genomes. It is not a corner
case, because the dot usually comes from the species name, not the strain:
"Absidia sp. YW-2025b", "Acarospora aff. strigata", "Agmasoma carcini nom. nud."
are ordinary fungal taxonomy. Strip the whole known suffix; never split on '.'.
"""

import csv
import gzip
import os
import sys
import argparse

from merge_manifest import add_input_args, input_paths

SUFFIX = ".trnascan.no-overlaps.gff3.gz"


def main():
    parser = argparse.ArgumentParser(description="Merge tRNAscan-SE no-overlaps GFF3 results")
    add_input_args(parser, "gff3s", "*.trnascan.no-overlaps.gff3.gz files")
    parser.add_argument("-o", "--outfile", default="trnascan.csv")
    args = parser.parse_args()
    files = input_paths(parser, args, "gff3s")

    with open(args.outfile, "w", newline="") as of:
        w = csv.writer(of)
        w.writerow(['species_prefix', 'contig', 'start', 'end', 'strand', 'product', 'note'])
        for f in files:
            name = os.path.basename(f)
            species_prefix = name[:-len(SUFFIX)] if name.endswith(SUFFIX) else name.split(".")[0]
            with gzip.open(f, "rt") as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 9 or cols[2] != "tRNA":
                        continue
                    attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
                    w.writerow([species_prefix, cols[0], cols[3], cols[4], cols[6],
                                attrs.get("product", ""), attrs.get("note", "")])

    print(f"Written: {args.outfile}", file=sys.stderr)


if __name__ == "__main__":
    main()
