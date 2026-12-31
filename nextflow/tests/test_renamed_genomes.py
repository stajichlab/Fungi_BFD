"""assertNoRenamedGenomes(): a genome with results but no input under its current name stops the run."""
import shutil
import subprocess
from pathlib import Path

import pytest

PROBE = Path(__file__).parent / "renamed_genomes_probe.nf"
pytestmark = pytest.mark.skipif(shutil.which("nextflow") is None, reason="nextflow not on PATH")


def run(tmp_path, linked, setup="false", check="true"):
    for d in ("pep", "ann", "out/pfam_hmmscan/ab"):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    (tmp_path / "out/pfam_hmmscan/ab/F0000001.pfam.gz").write_text("x")
    if linked:
        (tmp_path / "pep/New_(a)_1.proteins.fa.gz").write_text("x")
        (tmp_path / "ann/New_(a)_1/predict_results").mkdir(parents=True, exist_ok=True)
    # F0000002 was never annotated: no input and no results, so it must not be reported
    (tmp_path / "rows").write_text("F0000001\tNew_(a)_1\nF0000002\tNever_2\n")
    r = subprocess.run(["nextflow", "run", str(PROBE), "--rows_file", str(tmp_path / "rows"),
                        "--outdir", str(tmp_path / "out"), "--pep_dir", str(tmp_path / "pep"),
                        "--genome_annotation", str(tmp_path / "ann"), "--run_setup", setup,
                        "--check_renamed_inputs", check], cwd=tmp_path, capture_output=True, text=True)
    return r.stdout + r.stderr


@pytest.mark.parametrize("setup", ["false", "true"])
def test_missing_name_stops_and_link_passes(tmp_path, setup):
    out = run(tmp_path, linked=False, setup=setup)
    assert "CHECK_PASSED" not in out and "F0000001" in out and "F0000002" not in out
    assert "CHECK_PASSED" in run(tmp_path, linked=True, setup=setup)


def test_can_be_turned_off(tmp_path):
    assert "CHECK_PASSED" in run(tmp_path, linked=False, check="false")
