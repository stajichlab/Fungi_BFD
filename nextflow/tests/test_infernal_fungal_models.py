"""The fungal Rfam list and the scan planner behind infernal_models (assets/rfam_fungal_models.NOTES.md)."""
import csv
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

NXF = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(NXF / "bin"))
import plan_infernal_scan as plan  # noqa: E402

FULL, FUNGAL = "/srv/projects/db/rfam/14.5/Rfam.cm", "/x/lib/rfam_fungal/Rfam.fungal-1a2b3c4d.cm"


def tblout(path, target, ok=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(f"#idx target name\n# Target file:     {target}\n" + ("# [ok]\n" if ok else ""))


def row(tag, genus, species=None):
    return {"ASMID": "A" + tag, "GENUS": genus, "SPECIES": species or f"{genus} sp.", "LOCUSTAG": tag}


def test_scan_mode_reads_the_footer(tmp_path):
    for name, target, ok, want in [("a", FULL, True, "full"), ("b", FUNGAL, True, "fungal"), ("c", FULL, False, "incomplete")]:
        tblout(tmp_path / name, target, ok)
        assert plan.scan_mode(tmp_path / name) == want
    (tmp_path / "d").write_bytes((tmp_path / "a").read_bytes()[:30])      # cut off gzip
    assert plan.scan_mode(tmp_path / "d") == "incomplete"


def test_pick_one_genome_per_genus_without_a_full_scan():
    rows = [row("F1", "Aus"), row("F2", "Aus"), row("F3", "Bus"), row("F4", "Bus"), row("F5", "", "Cus novus"), row("F6", "Dus"), row("F7", "Dus")]
    done = {"F1": "full", "F3": "fungal"}                                  # a fungal scan does not cover genus Bus
    got = plan.pick(rows, done, {"AF3": 80.0, "AF4": 95.0, "AF6": 90.0, "AF7": 90.0}, {"AF6": 50, "AF7": 40})
    assert [r["LOCUSTAG"] for r in got] == ["F4", "F5", "F7"]


def test_planner_command(tmp_path):
    rows = [row("F1", "Aus"), row("F2", "Bus"), row("F3", "Cus")]
    with open(tmp_path / "s.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (tmp_path / "sup").write_text("AF3  # suppressed\n")
    tblout(tmp_path / "r/00/F1.rfam.tblout.gz", FULL)
    cmd = [sys.executable, NXF / "bin/plan_infernal_scan.py", "--samples", tmp_path / "s.csv", "--results", tmp_path / "r",
           "--out", tmp_path / "o.csv", "--suppress", tmp_path / "sup"]
    subprocess.run(cmd, check=True)
    assert [r["LOCUSTAG"] for r in csv.DictReader(open(tmp_path / "o.csv"))] == ["F2"]
    for n in "abc":                                                        # results still named by species: refuse
        tblout(tmp_path / f"r/00/Aus_{n}.rfam.tblout.gz", FULL)
    p = subprocess.run(cmd, capture_output=True, text=True)
    assert p.returncode and "migrate_infernal_to_locustag" in p.stderr


@pytest.mark.parametrize("key", ["species_prefix", "genome_out"])
def test_select_keeps_winning_families_only(tmp_path, key):
    duckdb = pytest.importorskip("duckdb")
    import select_rfam_fungal_models as sel
    con = duckdb.connect()
    con.execute("CREATE TABLE s AS SELECT * FROM (VALUES ('F1','Aus bus','X 1','Aus','P1'),('F2','Cus dus',NULL,'','P2')) t(LOCUSTAG,SPECIES,STRAIN,GENUS,PHYLUM)")
    g1, g2 = ("F1", "F2") if key == "species_prefix" else ("Aus_bus_X_1", "Cus_dus")
    con.execute(f"""CREATE TABLE h AS SELECT * FROM (VALUES
        ('{g1}','tRNA','RF00005','CL1','!','*'), ('{g1}','tRNA','RF00005','CL1','!','^'), ('{g2}','tRNA','RF00005','CL1','!','*'),
        ('{g2}','loser','RF2','-','!','='), ('{g2}','weak','RF3','-','?','*'), ('{g2}','U6','RF00026','-','!','*'))
        t({key},target_name,target_acc,clan,inc,olp)""")
    for t in "sh":
        con.execute(f"COPY {t} TO '{tmp_path}/{t}.parquet' (FORMAT parquet)")
    total, rows = sel.select(f"{tmp_path}/h.parquet", f"{tmp_path}/s.parquet")
    assert total == 2
    assert rows == [("RF00005", "tRNA", "CL1", 2, 2, 2, 3), ("RF00026", "U6", "-", 1, 1, 1, 1)]
    con.execute(f"COPY (SELECT * FROM s WHERE LOCUSTAG = 'F1') TO '{tmp_path}/s1.parquet' (FORMAT parquet)")
    with pytest.raises(SystemExit):                                        # a genome with no species row is an error
        sel.select(f"{tmp_path}/h.parquet", f"{tmp_path}/s1.parquet")


def test_shipped_list_is_well_formed():
    rows = list(csv.DictReader(open(NXF / "assets/rfam_fungal_models.tsv"), delimiter="\t"))
    acc = [r["accession"] for r in rows]
    assert len(acc) > 300 and acc == sorted(set(acc)) and all(a.startswith("RF") and len(a) == 7 for a in acc)
    assert {"RF00001", "RF00005", "RF00026", "RF00177"} <= set(acc)        # 5S, tRNA, U6, bacterial-type SSU
