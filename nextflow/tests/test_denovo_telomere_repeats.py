"""Tests for bin/denovo_telomere_repeats.py. Needs numpy."""
import importlib.util
import random
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "bin"
_spec = importlib.util.spec_from_file_location("denovo", BIN / "denovo_telomere_repeats.py")
d = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(d)
DET = dict(pmin=4, pmax=40, purity=0.85, tol=50, min_len=60)


def rnd(n, seed=3):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def test_canonical_strand_and_rotation():
    assert d.canonical("CCCTAA") == d.canonical("TTAGGG")
    u = "AAGGATGTCACGATCATTGGTGT"
    assert d.canonical(u) == d.canonical(d.rc(u))


def test_canonical_strand_balanced_unit():
    # G+T equals C+A: no strand is G-rich, both strands must still get one label
    for u in ("TTAGGGTCAACA", "CT", "ACGGTTCAGATTGCCATGAC"):
        assert sum(c in "GT" for c in u) == sum(c in "CA" for c in u)
        assert d.canonical(u) == d.canonical(d.rc(u)) == d.canonical(u[1:] + u[:1])
    assert d.canonical("CT") == d.canonical("GA") == "AG"
    assert d.canonical("TTAGGGTCAACA") == "AACATTAGGGTC"
    # polarity of a balanced unit is measured, not 1.0 by construction
    can = d.canonical("TTAGGGTCAACA")
    assert d.polarity(["TTAGGGTCAACA"] * 3 + [d.rc("TTAGGGTCAACA")] * 3, can) == 0.5
    assert d.polarity(["TTAGGGTCAACA"] * 3 + ["GGGTCAACATTA"] * 3, can) == 1.0


def test_detects_short_and_long_units():
    r = d.detect("CCCTAA" * 20 + rnd(1000), **DET)
    assert r and d.canonical(r[3]) == d.canonical("TTAGGG")
    u = "AAGGATGTCACGATCATTGGTGT"
    r = d.detect(u * 6 + rnd(1000), **DET)
    assert r and d.canonical(r[3]) == d.canonical(u)


def test_random_sequence_gives_nothing():
    assert d.detect(rnd(1500), **DET) is None


def test_repeat_far_from_edge_is_ignored():
    assert d.detect(rnd(500) + "TTAGGG" * 30 + rnd(500), **DET) is None


def test_kmer_fallback_finds_indel_interrupted_repeat():
    # TACC runs of 5 copies separated by 9-bp AT-rich insertions of varying
    # length: the fixed-period match fails, the run-coverage fallback works.
    gaps = ["AATATTAAT", "TATAATATTAA", "ATTATAATA", "AATTATATATA", "TAATATTAT"]
    seq = "".join("TACC" * 6 + g for g in gaps * 3) + rnd(1500)
    assert d._detect_periodic(seq, 4, 40, 0.85, 50, 60) is None
    r = d.detect(seq, **DET)
    assert r and r[5] == "kmer_runs" and d.canonical(r[3]) == d.canonical("TACC")
    # the unit is returned in the strand that was read, so polarity can use it
    assert d.orientation(r[3], d.canonical("TACC")) == d.orientation("TACC", d.canonical("TACC"))
    r2 = d.detect(d.rc("".join("TACC" * 6 + g for g in gaps * 3)) + rnd(1500), **DET)
    assert r2 and r2[5] == "kmer_runs"
    assert d.orientation(r2[3], d.canonical("TACC")) == d.orientation("GGTA", d.canonical("TACC"))
    assert d.polarity([r[3], "TACC", "CCTA"], d.canonical("TACC")) == 1.0


def test_kmer_fallback_ignores_random_sequence():
    for seed in range(50):
        assert d.detect(rnd(2000, seed), **DET) is None


def test_polarity_consistent_vs_mixed():
    can = d.canonical("TTAGGG")
    same = ["CCCTAA"] * 6 + ["TAACCC"]          # one strand, different rotations
    assert d.polarity(same, can) == 1.0
    mixed = ["ATT"] * 5 + ["AAT"] * 5
    assert abs(d.polarity(mixed, d.canonical("ATT")) - 0.5) < 1e-9
    assert d.polarity([], can) is None
