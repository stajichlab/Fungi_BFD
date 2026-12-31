"""promote_reannotation.py: swap predictions, quarantine per-protein results, undo."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "promote_reannotation.py"
TAG, OTHER = "F0000001", "F0000002"


def put(p, text):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


@pytest.fixture
def env(tmp_path):
    root = tmp_path / "runs"
    for base, text in ((root, "old"), (root / "redo", "new")):
        d = base / "genome_annotation" / "G_1"
        for s in (".gff3.gz", ".proteins.fa.gz", ".cds-transcripts.fa.gz", ".scaffolds.fa.gz"):
            put(d / "predict_results" / f"G_1{s}", text)
        put(d / "predict_misc" / "trnascan.no-overlaps.gff3", text)
    r = root / "results"
    for f in (f"function/cazy/ab/{TAG}.overview.tsv.gz", f"function/cazy/ab/{OTHER}.overview.tsv.gz",
              f"function/infernal/ab/{TAG}.rfam.tblout.gz", f"function/cazy_archive_2026/ab/{TAG}.x",
              f"genome_stats/aa_freq/{TAG}.aa.csv"):
        put(r / f, "old")
    put(root / "set.tsv", f"G_1\tredo\t{TAG}\n")
    bindir = tmp_path / "bin"
    put(bindir / "squeue", '#!/bin/sh\necho "$FAKE_JOBS"\n')
    (bindir / "squeue").chmod(0o755)

    def run(*args, jobs="1|nf-BFD_BFD_FUNCTIONAL_RUN_INFERNAL_(x)"):
        e = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}", FAKE_JOBS=jobs, USER="u")
        return subprocess.run([sys.executable, str(SCRIPT), "--root", str(root), "--set", str(root / "set.tsv"),
                               "--quarantine", "results/sup", *args], capture_output=True, text=True, env=e)
    return root, run


def snapshot(root):
    return {str(p.relative_to(root)): p.read_text() for p in root.rglob("*") if p.is_file()}


def test_dry_run_changes_nothing(env):
    root, run = env
    before = snapshot(root)
    assert run().returncode == 0
    assert snapshot(root) == before


def test_apply_then_revert(env):
    root, run = env
    before = snapshot(root)
    r = run("--apply")
    assert r.returncode == 0, r.stdout + r.stderr
    g, res = root / "genome_annotation/G_1", root / "results"
    assert (g / "predict_results/G_1.proteins.fa.gz").read_text() == "new"
    assert (g / "predict_results.pre_reannot/G_1.proteins.fa.gz").read_text() == "old"
    assert (g / "predict_misc/trnascan.no-overlaps.gff3").read_text() == "new"
    assert not (res / f"function/cazy/ab/{TAG}.overview.tsv.gz").exists()
    assert (res / f"sup/function/cazy/ab/{TAG}.overview.tsv.gz").exists()
    assert (res / f"sup/genome_stats/aa_freq/{TAG}.aa.csv").exists()
    for kept in (f"function/cazy/ab/{OTHER}.overview.tsv.gz", f"function/infernal/ab/{TAG}.rfam.tblout.gz",
                 f"function/cazy_archive_2026/ab/{TAG}.x"):
        assert (res / kept).exists()
    assert run("--apply").returncode != 0          # a second run must not move the new prediction
    assert run("--revert").returncode == 0
    after = snapshot(root)
    assert {k: after.get(k) for k in before} == before


def test_refuses_while_protein_steps_run(env):
    root, run = env
    before = snapshot(root)
    for job in ("RUN_PFAM_(x)", f"RUN_PFAM_({TAG})", f"RUN_DEEPKOALA_(4_genomes,_first_{OTHER})"):
        assert run("--apply", jobs=f"7|nf-BFD_BFD_FUNCTIONAL_{job}").returncode != 0
    # a checked job is let through, but only that one
    many = f"7|nf-BFD_BFD_FUNCTIONAL_RUN_DEEPKOALA_(4_genomes,_first_{OTHER})"
    assert run("--apply", "--ok-job", "8", jobs=many).returncode != 0
    assert snapshot(root) == before
    assert run("--apply", "--ok-job", "7", jobs=many).returncode == 0


def test_steps_of_another_genome_do_not_block(env):
    root, run = env
    assert run("--apply", jobs=f"7|nf-BFD_BFD_FUNCTIONAL_RUN_PFAM_({OTHER})").returncode == 0


def test_incomplete_new_prediction_stops_everything(env):
    root, run = env
    (root / "redo/genome_annotation/G_1/predict_results/G_1.gff3.gz").write_text("")
    before = snapshot(root)
    assert run("--apply").returncode != 0
    assert snapshot(root) == before
