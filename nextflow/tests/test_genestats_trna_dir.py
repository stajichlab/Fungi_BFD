"""Tests for bin/build_genestats_table.py --trna_dir.

A tRNA gene in the main GFF is always reported in gene_trnas.csv. The codon is
filled only when a tRNAscan-SE GFF3 for the genome is found (via --trna_dir, or
the legacy ../predict_misc path when the flag is not given).

Run: python3 -m pytest nextflow/tests/test_genestats_trna_dir.py
Needs pyfaidx, pybedtools, biopython and bedtools on PATH
(on HPCC: module load biopython bedtools/2.30.0). The tests skip if they are missing.
"""
import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("pyfaidx")
pytest.importorskip("pybedtools")
pytest.importorskip("Bio")
if shutil.which("bedtools") is None:
    pytest.skip("bedtools not on PATH", allow_module_level=True)

SCRIPT = Path(__file__).resolve().parent.parent / "bin" / "build_genestats_table.py"
STEM = "Testus_exemplum_T1"

CDS = "ATG" + "GCT" * 98 + "TAA"  # 300 nt, no internal stop
GFF = "\n".join([
    "##gff-version 3",
    "scaffold1\tfunannotate\tgene\t101\t400\t.\t+\t.\tID=G_000001",
    "scaffold1\tfunannotate\tmRNA\t101\t400\t.\t+\t.\tID=G_000001-T1;Parent=G_000001;product=hypothetical protein",
    "scaffold1\tfunannotate\texon\t101\t400\t.\t+\t.\tID=G_000001-T1.exon1;Parent=G_000001-T1",
    "scaffold1\tfunannotate\tCDS\t101\t400\t.\t+\t0\tID=G_000001-T1.cds;Parent=G_000001-T1",
    "scaffold1\tfunannotate\tgene\t1001\t1080\t.\t+\t.\tID=G_000002",
    "scaffold1\tfunannotate\ttRNA\t1001\t1080\t.\t+\t.\tID=G_000002-T1;Parent=G_000002;product=tRNA-Ser;",
    "scaffold1\tfunannotate\texon\t1001\t1080\t.\t+\t.\tID=G_000002-T1.exon1;Parent=G_000002-T1",
    "",
])
TRNA_GFF = "\n".join([
    "scaffold1\ttRNAScan-SE\tgene\t1001\t1080\t60\t+\t.\tID=Ser_1",
    "scaffold1\ttRNAScan-SE\ttRNA\t1001\t1080\t60\t+\t.\tID=Ser_1_tRNA;Parent=Ser_1;product=tRNA-Ser;note=Predicted TGA anticodon",
    "scaffold1\ttRNAScan-SE\texon\t1001\t1080\t60\t+\t.\tID=Ser_1_exon;Parent=Ser_1_tRNA",
    "",
])


def make_genome(path):
    seq = ["A"] * 3000
    seq[100:400] = CDS
    path.write_text(">scaffold1\n" + "".join(seq) + "\n")


def run(tmp_path, *extra, trna_files=()):
    work = tmp_path / "work"
    work.mkdir()
    (work / f"{STEM}.gff3").write_text(GFF)
    make_genome(work / f"{STEM}.scaffolds.fa")
    trna_dir = tmp_path / "trna"
    trna_dir.mkdir()
    for name in trna_files:
        (trna_dir / name).write_text(TRNA_GFF)
    args = [str(trna_dir) if a == "TRNA_DIR" else a for a in extra]
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), f"{STEM}.gff3", "-d", ".", *args, "-o", "."],
        cwd=work, capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    with open(work / "gene_trnas.csv", newline="") as fh:
        return list(csv.DictReader(fh))


def test_trna_dir_fills_codon(tmp_path):
    rows = run(tmp_path, "--trna_dir", "TRNA_DIR", trna_files=[f"{STEM}.trna.gff3"])
    assert [(r["gene_id"], r["amino_acid"], r["codon"]) for r in rows] == [("G_000002", "Ser", "TCA")]


def test_trna_dir_without_file_keeps_gene_blank_codon(tmp_path):
    rows = run(tmp_path, "--trna_dir", "TRNA_DIR")
    assert [(r["gene_id"], r["amino_acid"], r["codon"]) for r in rows] == [("G_000002", "Ser", "")]


def test_trna_dir_file_for_other_genome_is_ignored(tmp_path):
    rows = run(tmp_path, "--trna_dir", "TRNA_DIR", trna_files=["Other_genome.trna.gff3"])
    assert [r["codon"] for r in rows] == [""]


def test_no_flag_uses_legacy_lookup_and_leaves_codon_blank(tmp_path):
    rows = run(tmp_path)
    assert [(r["gene_id"], r["amino_acid"], r["codon"]) for r in rows] == [("G_000002", "Ser", "")]
