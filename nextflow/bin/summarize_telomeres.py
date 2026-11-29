#!/usr/bin/env python3
"""Aggregate per-genome telomere feature tables into merged summary + detail tables.

Inputs are supplied as a manifest file (--manifest, one TAB-delimited
``<path>\\t<mtime>\\t<size>`` record per line) or as a directory to glob
(--reportdir).  Two outputs are written:

  --summary-out  one row per ASMID: total tract length/count, scaffold counts,
                 5'/3'/strand counts, top monomer, and telomere_scaffolds_both_ends
                 (scaffolds with a *terminal* tract on both ends -- the
                 chromosome-completeness signal).
  --tracts-out   one row per raw tract (scaffold/end_type/strand/monomer/sequence),
                 for sequence- and length-level mining and ad hoc both-ends
                 queries. Carries a surrogate tract_id since a scaffold can, in
                 principle, carry more than one tract call at the same end
                 (e.g. degenerate repeats).

Both outputs carry ASMID and LOCUSTAG (looked up from --samples) so they join
directly to the `species` table without going through asm_stats.
"""

import argparse
import csv
import glob
import gzip
import os
import sys
from collections import Counter


SUMMARY_COLUMNS = [
    "ASMID", "LOCUSTAG", "SPECIES", "STRAIN",
    "telomere_scaffolds",
    "telomere_scaffolds_both_ends",
    "telomere_tracts",
    "telomere_total_length_bp",
    "telomere_total_repeats",
    "telomere_5prime_count",
    "telomere_3prime_count",
    "telomere_plus_count",
    "telomere_minus_count",
    "telomere_terminal_count",
    "telomere_internal_count",
    "telomere_top_monomer",
    "telomere_monomers",
    # Combined call from the motif search and the de novo finder.
    "telomere_call",
    "telomere_denovo_status",
    "telomere_denovo_unit",
    "telomere_denovo_unit_len",
    "telomere_denovo_polarity",
    "telomere_denovo_n_ends",
    "telomere_denovo_ends_examined",
    "telomere_denovo_strand_biased_ends",
]

# Units this short are common low-complexity sequence; they are reported apart
# from longer units until checked against long-read or literature evidence.
SHORT_UNIT_MAX = 3
# A real telomere read inward from the edge shows one orientation at all ends.
# In 47 trial genomes where both methods agreed (unit >= 5 bp, >= 8 ends) the
# share in the majority orientation was >= 0.87. Below POLARITY_MIN, with at
# least POLARITY_MIN_ENDS ends, a short unit is treated as non-polar.
POLARITY_MIN = 0.80
POLARITY_MIN_ENDS = 5
# Units of 4 and 5 bp must also pass the polarity test before they count as a de novo
# call. Measured 2026-11-28 (AAFTF docs/telomere_step_a/RESULTS.md, A3, units with >= 5 ends):
# unrelated 4- and 5-bp units in motif_found genomes were 8.5% and 8.0% polar, like 3-bp units
# (5.9%); real 5- and 6-bp units (the genome's own motif) were 98.9% and 99.6% polar.
# No real 4-bp reference exists in the BFD data, so the cut for 4 bp rests on the noise result.
POLARITY_TEST_MAX_LEN = 5


def is_short_unit(unit_len, n_ends, polarity):
    """True when a de novo unit is gated out of ``denovo_found``.

    Units of <= SHORT_UNIT_MAX bp are always gated. Units of 4-5 bp (up to POLARITY_TEST_MAX_LEN)
    are gated unless they are found at >= POLARITY_MIN_ENDS ends with polarity >= POLARITY_MIN.
    Longer units are never gated.
    """
    if unit_len <= SHORT_UNIT_MAX:
        return True
    if unit_len <= POLARITY_TEST_MAX_LEN:
        return (n_ends < POLARITY_MIN_ENDS or not isinstance(polarity, float)
                or polarity < POLARITY_MIN)
    return False

TRACT_COLUMNS = [
    "tract_id", "ASMID", "LOCUSTAG",
    "scaffold", "end_type", "strand", "monomer",
    "repeat_count", "tract_length",
    "start", "end_coord", "terminal", "distance_to_end",
    "tract_seq", "flank_seq",
]


def parse_int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return 0


def parse_bool(value):
    return value.strip().lower() in ("true", "1", "yes", "t")


def load_samples(path):
    """Return a dict mapping ASMID -> {LOCUSTAG, SPECIES, STRAIN}."""
    samples = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            asmid = row["ASMID"]
            samples[asmid] = {
                "LOCUSTAG": row.get("LOCUSTAG", ""),
                "SPECIES": row.get("SPECIES_IN", row.get("SPECIES", "")),
                "STRAIN": row.get("STRAIN", ""),
            }
    return samples


def read_manifest(path):
    """Read a toManifest file; return the list of report paths."""
    files = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            files.append(line.split("\t", 1)[0])
    return files


def open_in(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, "r", newline="")


def open_out(path):
    if path.endswith(".gz"):
        return gzip.open(path, "wt", newline="")
    return open(path, "w", newline="")


def process_genome(path, asmid, locustag):
    """Read one genome's telomere TSV; return (summary_dict, list-of-tract-rows)."""
    scaffolds = set()
    both_ends_scaffolds = {"5prime": set(), "3prime": set()}
    total_length = 0
    total_repeats = 0
    end_5 = 0
    end_3 = 0
    strand_plus = 0
    strand_minus = 0
    terminal = 0
    internal = 0
    monomer_counts = Counter()
    tract_rows = []

    with open_in(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            scaffold = row["scaffold"]
            end = row["end"]
            is_terminal = parse_bool(row.get("terminal", "True"))

            scaffolds.add(scaffold)
            total_length += parse_int(row["tract_length"])
            total_repeats += parse_int(row["repeat_count"])
            if end == "5prime":
                end_5 += 1
            elif end == "3prime":
                end_3 += 1
            if row["strand"] == "+":
                strand_plus += 1
            elif row["strand"] == "-":
                strand_minus += 1
            if is_terminal:
                terminal += 1
                # Only a *terminal* call counts toward "both ends telomere-capped" --
                # an interstitial telomeric sequence (ITS) at an internal locus is
                # not evidence the scaffold end itself is capped.
                if end in both_ends_scaffolds:
                    both_ends_scaffolds[end].add(scaffold)
            else:
                internal += 1
            monomer_counts[row["monomer"]] += 1

            tract_rows.append({
                "tract_id": f"{asmid}:{scaffold}:{end}:{row['start']}",
                "ASMID": asmid,
                "LOCUSTAG": locustag,
                "scaffold": scaffold,
                "end_type": end,
                "strand": row["strand"],
                "monomer": row["monomer"],
                "repeat_count": parse_int(row["repeat_count"]),
                "tract_length": parse_int(row["tract_length"]),
                "start": parse_int(row["start"]),
                "end_coord": parse_int(row["end_coord"]),
                "terminal": is_terminal,
                "distance_to_end": parse_int(row["distance_to_end"]),
                "tract_seq": row.get("tract_seq", ""),
                "flank_seq": row.get("flank_seq", ""),
            })

    both_ends = both_ends_scaffolds["5prime"] & both_ends_scaffolds["3prime"]
    top_monomer = monomer_counts.most_common(1)[0][0] if monomer_counts else ""
    summary = {
        "telomere_scaffolds": len(scaffolds),
        "telomere_scaffolds_both_ends": len(both_ends),
        "telomere_tracts": sum(monomer_counts.values()),
        "telomere_total_length_bp": total_length,
        "telomere_total_repeats": total_repeats,
        "telomere_5prime_count": end_5,
        "telomere_3prime_count": end_3,
        "telomere_plus_count": strand_plus,
        "telomere_minus_count": strand_minus,
        "telomere_terminal_count": terminal,
        "telomere_internal_count": internal,
        "telomere_top_monomer": top_monomer,
        "telomere_monomers": ";".join(sorted(monomer_counts)),
    }
    return summary, tract_rows


def load_denovo(tract_path):
    """Read the de novo summary that sits beside a tract file; {} if absent.

    <asmid>.telomeres.tsv.gz  ->  <asmid>.telomere_denovo.tsv
    """
    base = tract_path
    for suffix in (".telomeres.tsv.gz", ".telomeres.tsv"):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
            break
    path = base + ".telomere_denovo.tsv"
    if not os.path.exists(path):
        return {}
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return {}
    status_row = rows[-1]
    cands = [r for r in rows[:-1] if r.get("status") == "candidate"]
    # Candidates are listed by end count. The first one is the top unit, as before. When the
    # first is gated as a short unit, a later candidate of >= 4 bp replaces it only if that
    # candidate has >= POLARITY_MIN_ENDS ends and polarity >= POLARITY_MIN. Without this, a short
    # unit at more ends hides a well-supported longer unit (52 genomes of 2,039 in the 2026-11-28
    # check). Weak longer candidates (for example 2 ends, polarity 0.5) must not replace it:
    # promoting any non-gated candidate moved 1,135 genomes, 1,083 of them on weak evidence.
    top = cands[0] if cands else None
    if top is not None:
        pol0 = top.get("polarity")
        pol0 = float(pol0) if pol0 not in (None, "", "NA") else None
        if is_short_unit(len(top["unit"]), parse_int(top["n_ends"]), pol0):
            for r in cands[1:]:
                pol = r.get("polarity")
                pol = float(pol) if pol not in (None, "", "NA") else None
                if (len(r["unit"]) > SHORT_UNIT_MAX and parse_int(r["n_ends"]) >= POLARITY_MIN_ENDS
                        and pol is not None and pol >= POLARITY_MIN):
                    top = r
                    break
    return {
        "telomere_denovo_status": status_row.get("status", ""),
        "telomere_denovo_unit": top["unit"] if top else "",
        "telomere_denovo_unit_len": len(top["unit"]) if top else "",
        "telomere_denovo_polarity": (
            "" if not top or top.get("polarity") in (None, "", "NA")
            else float(top["polarity"])),
        "telomere_denovo_n_ends": parse_int(top["n_ends"]) if top else 0,
        "telomere_denovo_ends_examined": parse_int(status_row.get("n_ends_examined")),
        "telomere_denovo_strand_biased_ends": parse_int(status_row.get("strand_biased_ends")),
    }


def telomere_call(n_motif_tracts, denovo):
    """One label per genome from the two methods.

    motif_found          known-motif tract(s) found
    denovo_found         de novo repeat unit of >= 6 bp at >= min_ends ends, or of 4-5 bp
                         at >= 5 ends with polarity >= 0.80. The top unit has the most
                         ends; a gated top unit is replaced only by a unit of >= 4 bp at
                         >= 5 ends with polarity >= 0.80.
    short_unit_nonpolar  only gated units (<= 3 bp, or 4-5 bp failing the test above) at
                         >= 5 ends with polarity < 0.80; likely low-complexity sequence
    short_unit_polar     only a unit of <= 3 bp at >= 5 ends with polarity >= 0.80;
                         unresolved (may be a microsatellite or a real repeat)
    short_unit_few_ends  only gated units at < 5 ends; polarity is not informative
    strand_biased_only   strongly strand-biased ends, no fixed-period unit
    no_terminal_repeat   neither method found a terminal repeat
    ""                   de novo step did not run for this genome
    """
    if n_motif_tracts > 0:
        return "motif_found"
    status = denovo.get("telomere_denovo_status", "")
    if not status:
        return ""
    if status == "repeat_found":
        unit_len = denovo.get("telomere_denovo_unit_len") or 0
        pol = denovo.get("telomere_denovo_polarity")
        n_ends = denovo.get("telomere_denovo_n_ends") or 0
        if not is_short_unit(unit_len, n_ends, pol):
            return "denovo_found"
        if n_ends < POLARITY_MIN_ENDS or not isinstance(pol, float):
            return "short_unit_few_ends"
        return "short_unit_nonpolar" if pol < POLARITY_MIN else "short_unit_polar"
    if status == "strand_biased_only":
        return "strand_biased_only"
    return "no_terminal_repeat"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--manifest", help="TAB-delimited manifest of report paths")
    src.add_argument("--reportdir", help="Directory to glob for *.telomeres.tsv.gz")
    p.add_argument("--samples", required=True, help="samples CSV with ASMID/LOCUSTAG/SPECIES_IN/STRAIN")
    p.add_argument("--summary-out", required=True, help="output TSV (.gz -> gzip-compressed), one row per genome")
    p.add_argument("--tracts-out", required=True, help="output TSV (.gz -> gzip-compressed), one row per tract")
    args = p.parse_args()

    samples = load_samples(args.samples)

    if args.manifest:
        report_files = read_manifest(args.manifest)
    else:
        report_files = glob.glob(os.path.join(args.reportdir, "**/*.telomeres.tsv.gz"), recursive=True)
    report_files = sorted(report_files)

    if not report_files:
        src_desc = args.manifest or args.reportdir
        print(f"No telomere report files found ({src_desc})", file=sys.stderr)
        sys.exit(1)

    summary_rows = []
    tract_rows = []
    missing_meta = []
    for path in report_files:
        stem = os.path.basename(path).replace(".telomeres.tsv.gz", "").replace(".telomeres.tsv", "")

        meta = samples.get(stem)
        if meta is None:
            missing_meta.append(stem)
            locustag, species, strain = "", "", ""
        else:
            locustag = meta["LOCUSTAG"]
            species = meta["SPECIES"]
            strain = meta["STRAIN"]

        summary, tracts = process_genome(path, stem, locustag)

        row = {"ASMID": stem, "LOCUSTAG": locustag, "SPECIES": species, "STRAIN": strain}
        row.update(summary)
        denovo = load_denovo(path)
        row.update(denovo)
        row["telomere_call"] = telomere_call(summary["telomere_tracts"], denovo)
        summary_rows.append(row)
        tract_rows.extend(tracts)

    if missing_meta:
        print(f"WARNING: {len(missing_meta)} ASMIDs not found in {args.samples}:", file=sys.stderr)
        for m in missing_meta[:10]:
            print(f"  {m}", file=sys.stderr)
        if len(missing_meta) > 10:
            print(f"  ... and {len(missing_meta) - 10} more", file=sys.stderr)

    with open_out(args.summary_out) as fh:
        writer = csv.DictWriter(fh, fieldnames=SUMMARY_COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(summary_rows)

    with open_out(args.tracts_out) as fh:
        writer = csv.DictWriter(fh, fieldnames=TRACT_COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(tract_rows)

    print(f"Wrote {len(summary_rows)} genome summary rows to {args.summary_out}")
    print(f"Wrote {len(tract_rows)} tract rows to {args.tracts_out}")


if __name__ == "__main__":
    main()
