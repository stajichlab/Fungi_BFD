#!/usr/bin/env python3
"""sample_tag.py -- the `<out>` genome tag, in Python.

Most BFD result files are named after LOCUSTAG. A few genome-level tools name
their output after `meta.id` instead -- the `<out>` tag, built from samples.csv
SPECIES and STRAIN (e.g. Schizosaccharomyces_japonicus_CBS5679). Infernal is
one of them (modules/BFD/INFERNAL/main.nf writes ${meta.id}.rfam.tblout.gz).

A merge step only sees the file names, so a table keyed on `<out>` cannot be
joined to anything else in BFD without rebuilding the tag from samples.csv.
This module is the one place that rebuilds it. It is a direct port of
makeSampleTag()/cleanStrain() in modules/common/utils.nf -- keep the two in
step, and see tests/test_sample_tag.py, which checks this port against every
`<out>` name the pipeline has actually written.

Why a port and not a reimplementation at the point of use: on 2026-12-22 a
downstream consumer (BFD_dashboard v_infernal_rfam_tagged) wrote its own
regexp for this tag. It required a non-empty STRAIN and replaced every
non-alphanumeric character, so it silently dropped the 155 of 4,745 scanned
genomes whose `<out>` is the species name alone. Rebuilding the tag by eye is
the failure mode; this file exists so nobody has to.

Use:
    from sample_tag import make_sample_tag, out_to_locustag
    make_sample_tag(row["SPECIES"], row["STRAIN"])

or as a command, writing a two-column `<out>\\tLOCUSTAG` TSV:
    sample_tag.py --samples samples.csv -o out_locustag.tsv
"""
import argparse
import csv
import re
import sys

# cleanStrain(), utils.nf: quotes out, first ';' token, ':' -> ' ', '*' rules,
# shell metacharacters -> ' '.
_QUOTES = re.compile(r"['\"]")
_STAR_LEAD = re.compile(r"^\s*\*+")
_STAR_TRAIL = re.compile(r"\*+\s*$")
_STAR_MID = re.compile(r"\s*\*+\s*")
_SHELL_META = re.compile(r"[&`$|<>()]+")
# makeSampleTag(), utils.nf: runs of these collapse to one '_'.
_TAG_SEP = re.compile(r"[\s/#\[\]?{}]+")


def clean_strain(raw_strain):
    """Port of cleanStrain() in nextflow/modules/common/utils.nf."""
    s = (raw_strain or "").strip()
    s = _QUOTES.sub("", s)
    s = s.split(";")[0].strip()
    s = s.replace(":", " ")
    s = _STAR_LEAD.sub("", s)
    s = _STAR_TRAIL.sub("", s)
    s = _STAR_MID.sub("-", s)
    s = _SHELL_META.sub(" ", s)
    return s.strip()


def make_sample_tag(raw_species, raw_strain):
    """Port of makeSampleTag() in nextflow/modules/common/utils.nf.

    An empty STRAIN is not an error: the tag is then the species alone.
    """
    sp = _QUOTES.sub("", (raw_species or "").strip())
    st = clean_strain(raw_strain)
    return _TAG_SEP.sub("_", "_".join([p for p in (sp, st) if p]))


def out_to_locustag(samples_csv):
    """Map every samples.csv row to (<out> tag -> LOCUSTAG).

    Raises on two rows that produce one tag: such a pair cannot be told apart
    in a table keyed on `<out>`, so guessing is worse than stopping. This is not
    hypothetical -- Fusarium_graminearum_PH-1 had two samples.csv rows with
    identical SPECIES and STRAIN (.living/learnings.md, 2026-09-10). Those rows
    also collide in `storeDir`, where one genome's result overwrites the other's,
    so a merge that stopped here has found a real problem upstream of itself.
    """
    mapping = {}
    collisions = {}
    with open(samples_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            locustag = (row.get("LOCUSTAG") or "").strip()
            if not locustag:
                continue
            tag = make_sample_tag(row.get("SPECIES"), row.get("STRAIN"))
            if not tag:
                continue
            if tag in mapping and mapping[tag] != locustag:
                collisions.setdefault(tag, {mapping[tag]}).add(locustag)
            mapping[tag] = locustag
    if collisions:
        detail = "; ".join(f"{t} <- {sorted(v)}" for t, v in sorted(collisions.items())[:10])
        raise SystemExit(
            f"ERROR: {len(collisions)} <out> tag(s) in {samples_csv} match more than one "
            f"LOCUSTAG, so the genome key is ambiguous: {detail}")
    return mapping


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--samples", required=True, help="samples.csv (with header)")
    ap.add_argument("-o", "--outfile", default="-",
                    help="two-column <out>\\tLOCUSTAG TSV, no header ['-' = stdout]")
    a = ap.parse_args()

    mapping = out_to_locustag(a.samples)
    fh = sys.stdout if a.outfile == "-" else open(a.outfile, "w", newline="")
    try:
        for tag in sorted(mapping):
            fh.write(f"{tag}\t{mapping[tag]}\n")
    finally:
        if fh is not sys.stdout:
            fh.close()
    print(f"Wrote {len(mapping)} <out> -> LOCUSTAG rows to {a.outfile}", file=sys.stderr)


if __name__ == "__main__":
    main()
