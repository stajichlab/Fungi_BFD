"""link_renamed_genomes.py: linked folder under the new SPECIES_STRAIN name."""
import gzip
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "link_renamed_genomes.py"
spec = importlib.util.spec_from_file_location("lrg", SCRIPT)
lrg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lrg)
NEW = "Penicillium_sp._(P._oxalicum_group)_F2"


@pytest.mark.parametrize("sp,st,want", [   # examples from the comments in utils.nf
    ("Saccharomyces cerevisiae", "CBS 1171", "Saccharomyces_cerevisiae_CBS_1171"),
    ("Aspergillus fumigatus", "Af293; CBS 101", "Aspergillus_fumigatus_Af293"),
    ("Fusarium oxysporum", "", "Fusarium_oxysporum"),
    ("Beauveria bassiana", "ARSEF 2860*", "Beauveria_bassiana_ARSEF_2860"),
    ("Penicillium sp. (P. oxalicum group)", "F2", NEW)])
def test_sample_tag(sp, st, want):
    assert lrg.sample_tag(sp, st) == want


def setup(tmp_path, tag="F8C23B2F"):
    (tmp_path / "samples.csv").write_text(
        "SPECIES,STRAIN,LOCUSTAG\nPenicillium sp. (P. oxalicum group),F2,F8C23B2F\n")
    d = tmp_path / "genome_annotation/Old_F2"
    (d / "predict_results").mkdir(parents=True)
    (d / "predict_misc").mkdir()
    with gzip.open(d / "predict_results/Old_F2.gff3.gz", "wt") as f:
        f.write(f"##gff-version 3\nc1\tx\tgene\t1\t9\t.\t+\t.\tID={tag}_000001;\n")
    (d / "predict_results/old_f2.parameters.json").write_text("{}")
    (tmp_path / "map.tsv").write_text("F8C23B2F\tOld_F2\n")
    return lambda *x: subprocess.run([sys.executable, str(SCRIPT), "--root", str(tmp_path), "--map",
                                      str(tmp_path / "map.tsv"), *x], capture_output=True, text=True)


def test_links(tmp_path):
    run, new = setup(tmp_path), tmp_path / "genome_annotation" / NEW
    assert run().returncode == 0 and not new.exists()
    assert run("--apply").returncode == 0
    assert (new / f"predict_results/{NEW}.gff3.gz").resolve().name == "Old_F2.gff3.gz"
    assert (new / f"predict_results/{NEW.lower()}.parameters.json").exists() and (new / "predict_misc").is_dir()
    assert run("--apply").returncode != 0


def test_wrong_genome_is_refused(tmp_path):
    assert setup(tmp_path, tag="FFFFFFFF")("--apply").returncode != 0
