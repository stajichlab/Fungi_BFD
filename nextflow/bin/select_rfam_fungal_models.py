#!/usr/bin/env python3
"""Build assets/rfam_fungal_models.tsv: the Rfam families that RUN_INFERNAL searches in 'fungal' mode.

A family is listed when it wins (cmscan `inc` = '!' and `olp` = '*' or '^') at least once in any BFD genome.
The list is ONE list for all fungi. It is not split by phylum or class: a family seen in any fungus is searched
in every fungus. Lists per lineage were tested and lose more hits (assets/rfam_fungal_models.NOTES.md).

Only genomes scanned with ALL Rfam models can add a family. A 'fungal' mode scan cannot find anything new, so
run plan_infernal_scan.py and a 'full' scan of one genome per new genus before rebuilding the list.

Usage: select_rfam_fungal_models.py --infernal tables/infernal_rfam.parquet --species tables/species.parquet \\
           --out nextflow/assets/rfam_fungal_models.tsv
Output is sorted by accession, so a rebuild gives a readable diff.
"""
import argparse
import csv
import sys

import duckdb

COLUMNS = ["accession", "name", "clan", "n_genomes", "n_genera", "n_phyla", "n_hits"]


def key_sql(columns):
    """Join key of the hit table: LOCUSTAG (species_prefix), or the <out> name in tables merged before PR #150."""
    if "species_prefix" in columns:
        return "h.species_prefix = s.LOCUSTAG"
    if "genome_out" in columns:
        tag = "s.SPECIES || coalesce('_' || nullif(s.STRAIN, ''), '')"
        return f"h.genome_out = replace(replace({tag}, ' ', '_'), '/', '_')"
    sys.exit("ERROR: the Infernal table has neither species_prefix nor genome_out")


def select(infernal, species):
    con = duckdb.connect()
    con.execute("SET memory_limit='4GB'")
    hits, sp = f"read_parquet('{infernal}')", f"read_parquet('{species}')"
    cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM {hits}").fetchall()]
    key = "species_prefix" if "species_prefix" in cols else "genome_out"
    con.execute(f"""
        CREATE TEMP TABLE j AS
        SELECT h.target_acc, h.target_name, h.clan, h.{key} AS genome, s.LOCUSTAG, s.PHYLUM,
               coalesce(nullif(s.GENUS, ''), split_part(s.SPECIES, ' ', 1)) AS genus
        FROM {hits} h LEFT JOIN {sp} s ON {key_sql(cols)}
        WHERE h.inc = '!' AND h.olp IN ('*', '^')""")
    total, lost = con.execute(
        "SELECT count(DISTINCT genome), count(DISTINCT genome) FILTER (LOCUSTAG IS NULL) FROM j").fetchone()
    if not total:
        sys.exit("ERROR: no winning hits in the Infernal table")
    if lost:
        sys.exit(f"ERROR: {lost} of {total} genomes in the Infernal table are not in the species table")
    rows = con.execute("""
        SELECT target_acc, any_value(target_name), coalesce(any_value(clan), '-'), count(DISTINCT genome),
               count(DISTINCT genus), count(DISTINCT PHYLUM), count(*)
        FROM j GROUP BY 1 ORDER BY 1""").fetchall()
    return total, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--infernal", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    total, rows = select(a.infernal, a.species)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)
    print(f"{len(rows)} Rfam families from {total} genomes -> {a.out}")


if __name__ == "__main__":
    main()
