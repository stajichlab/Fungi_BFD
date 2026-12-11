"""Tests for bin/clean_genome_fa.py ambiguity-code filter."""
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "clean_genome_fa.py"
sys.path.insert(0, str(SCRIPT.parent))
import clean_genome_fa as cg  # noqa: E402


def run(fasta, *args):
    p = subprocess.run([sys.executable, str(SCRIPT), *args], input=fasta,
                       capture_output=True, text=True, check=True)
    return p.stdout, p.stderr


def test_fraction_ignores_n_and_case():
    assert cg.ambiguous_fraction("ACGTNacgtn") == 0.0
    assert cg.ambiguous_fraction("") == 0.0
    assert cg.ambiguous_fraction("ACGTWWWW") == 0.5
    assert cg.ambiguous_fraction("wwww") == 1.0


def test_drops_ambiguity_contig_keeps_normal():
    good = "ACGT" * 10
    bad = "WRKMYS" * 10 + "ACGT"
    out, err = run(f">good\n{good}\n>bad\n{bad}\n", "--len", "1")
    assert ">good" in out and ">bad" not in out
    assert "dropping bad" in err and "IUPAC ambiguity" in err


def test_n_rich_contig_is_kept():
    n_rich = "N" * 90 + "ACGTACGTAC"
    out, _ = run(f">gap\n{n_rich}\n", "--len", "1")
    assert ">gap" in out


def test_threshold_and_disable():
    seq = "ACGT" * 5 + "W" * 20          # 50% ambiguous, 4 distinct nucleotides plus W
    out_lo, _ = run(f">c\n{seq}\n", "--len", "1", "--max-ambiguous", "0.4")
    out_hi, _ = run(f">c\n{seq}\n", "--len", "1", "--max-ambiguous", "0.75")
    out_off, _ = run(f">c\n{seq}\n", "--len", "1", "--max-ambiguous", "1.0")
    assert ">c" not in out_lo
    assert ">c" in out_hi
    assert ">c" in out_off
