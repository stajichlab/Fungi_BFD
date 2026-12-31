"""make_release_freeze.py: samples.csv minus suppress.txt, complete genomes only."""
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "make_release_freeze.py"
RESULT = {"pep": "proteins.fa", "cds": "cds-transcripts.fa", "gff3": "gff3", "dna": "scaffolds.fa"}


def genome(root, name, tag):
    d = root / "genome_annotation" / name
    (d / "predict_results").mkdir(parents=True)
    (d / "predict_misc").mkdir()
    for ext in RESULT.values():
        (d / f"predict_results/{name}.{ext}").write_text(f">{tag}_000001-T1\nMK\n")
    (d / "predict_misc/trnascan.no-overlaps.gff3").write_text("##gff-version 3\n")


@pytest.fixture
def root(tmp_path):
    (tmp_path / "samples.csv").write_text(
        "ASMID,SPECIES,STRAIN,LOCUSTAG\nA1,Aa bb,1,F0000001\nA2,Cc dd,2,F0000002\n"
        "A3,Ee ff,3,F0000003\nA4,Never done,4,F0000004\n")
    (tmp_path / "suppress.txt").write_text("# note\nA3,mixed assembly\n")
    for n, t in (("Aa_bb_1", "F0000001"), ("Cc_dd_2", "F0000002"), ("Ee_ff_3", "F0000003"),
                 ("Old_name", "F0000009")):
        genome(tmp_path, n, t)
    return tmp_path


def run(root, *x):
    return subprocess.run([sys.executable, str(SCRIPT), "--root", str(root), "--out", str(root / "rel"), *x],
                          capture_output=True, text=True)


@pytest.mark.parametrize("mode", ["symlink", "copy"])
def test_release(root, mode):
    assert run(root, "--dry-run").returncode == 0 and not (root / "rel").exists()
    r = run(root, "--mode", mode, "--md5")
    assert r.returncode == 0, r.stderr
    rel = root / "rel"
    assert sorted(p.name for p in (rel / "pep").iterdir()) == ["Aa_bb_1.proteins.fa", "Cc_dd_2.proteins.fa"]
    assert (rel / "pep/Aa_bb_1.proteins.fa").is_symlink() == (mode == "symlink")
    assert [x["LOCUSTAG"] for x in csv.DictReader(open(rel / "samples.csv"))] == ["F0000001", "F0000002"]
    m = list(csv.DictReader(open(rel / "manifest.tsv"), delimiter="\t"))
    assert len(m) == 10
    assert all(hashlib.md5((rel / x["FILE"]).read_bytes()).hexdigest() == x["MD5"] for x in m)
    assert "F0000004" in (rel / "not_annotated.tsv").read_text()
    assert "mixed assembly" in (rel / "suppressed.tsv").read_text()
    assert run(root).returncode != 0   # an existing freeze is not changed


def refused(root, text):
    r = run(root)
    return r.returncode != 0 and text in r.stdout and not (root / "rel").exists()


def test_missing_file_stops(root):
    (root / "genome_annotation/Aa_bb_1/predict_results/Aa_bb_1.gff3").unlink()
    assert refused(root, "no gff3")


def test_wrong_genes_stop(root):
    (root / "genome_annotation/Aa_bb_1/predict_results/Aa_bb_1.proteins.fa").write_text(">F0000002_1\nM\n")
    assert refused(root, "genes of F0000002")


def test_relabelled_genome_stops(root):
    (root / "results/function/pfam_hmmscan/ab").mkdir(parents=True)
    (root / "results/function/pfam_hmmscan/ab/F0000004.tblout.gz").write_text("x")
    assert refused(root, "relabelled")


def test_duplicate_name_stops(root):
    with open(root / "samples.csv", "a") as f:
        f.write("A5,Aa bb,1,F0000001\n")
    assert refused(root, "same name")
