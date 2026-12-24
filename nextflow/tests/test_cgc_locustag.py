"""RUN_CAZY_CGC output named by LOCUSTAG: the merge key and scripts/one-off/migrate_cgc_to_locustag.py. Small made-up files only."""
import csv
import gzip
import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
MIG = REPO / "scripts" / "one-off" / "migrate_cgc_to_locustag.py"
MERGE = REPO / "nextflow" / "bin" / "merge_cazy_cgc.py"
sys.path[:0] = [str(MIG.parent), str(MERGE.parent)]
from genome_stats_paths import hash_bucket_for_type  # noqa: E402

HEAD = "CGC#\tGene Type\tContig ID\tProtein ID\n"
SAMPLES = [("Aspergillus sp. A", "X1", "F0000001"), ("Aspergillus sp. A", "X2", "F0000002"), ("Mucor mucedo", "", "F0000003")]
TAGS = {"F0000001": "Aspergillus_sp._A_X1", "F0000002": "Aspergillus_sp._A_X2", "F0000003": "Mucor_mucedo"}


def write(root, stem, text=HEAD, bucket=None, raw=None):
    d = root / "results" / "function" / "cazy_cgc" / (bucket or hash_bucket_for_type("cazy_cgc", stem))
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"{stem}.cgc.tsv.gz"
    p.write_bytes(raw if raw is not None else gzip.compress(text.encode()))
    return p


def migrate(root, *args):
    s = root / "samples.csv"
    s.write_text("SPECIES,STRAIN,LOCUSTAG\n" + "".join(",".join(r) + "\n" for r in SAMPLES))
    m = root / "plan.tsv"
    r = subprocess.run([sys.executable, str(MIG), "--runs-root", str(root), "--samples", str(s), "--manifest", str(m), *args],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return {x["stem"]: x["action"] for x in csv.DictReader(m.open(), delimiter="\t")}


def names(root):
    f = root / "results" / "function"
    return sorted(str(p.relative_to(f)) for p in f.rglob("*.cgc.tsv.gz"))


def test_rename_dry_run_apply_and_repeat(tmp_path):
    for lt, tag in TAGS.items():
        write(tmp_path, tag, HEAD + f"CGC1\tCAZyme\tc1\t{lt}_1\n")
    before = names(tmp_path)
    assert set(migrate(tmp_path).values()) == {"MIGRATE"} and names(tmp_path) == before
    migrate(tmp_path, "--apply")
    want = sorted(f"cazy_cgc/{hash_bucket_for_type('cazy_cgc', lt)}/{lt}.cgc.tsv.gz" for lt in TAGS)
    assert names(tmp_path) == want
    for lt, p in zip(sorted(TAGS), sorted((tmp_path / "results").rglob("*.gz"), key=lambda p: p.name)):
        assert f"{lt}_1" in gzip.open(p, "rt").read()          # each genome keeps its own content
    assert set(migrate(tmp_path, "--apply").values()) == {"DONE"} and names(tmp_path) == want


def test_bad_files_are_set_aside_not_deleted(tmp_path):
    cut = gzip.compress((HEAD + "x" * 5000).encode())[:-12]
    write(tmp_path, TAGS["F0000001"], raw=cut)
    write(tmp_path, TAGS["F0000002"])
    write(tmp_path, "F0000002")
    write(tmp_path, "Gone_species")
    write(tmp_path, TAGS["F0000003"])                           # header only: a genome without CGCs
    a = migrate(tmp_path, "--apply")
    assert a == {TAGS["F0000001"]: "UNREADABLE", TAGS["F0000002"]: "DUPLICATE_LOSER", "F0000002": "DONE",
                 "Gone_species": "PHANTOM", TAGS["F0000003"]: "MIGRATE"}
    left = names(tmp_path)
    assert len(left) == 5 and sum("superseded" in x for x in left) == 3


def test_unreadable_locustag_file_does_not_beat_a_good_one(tmp_path):
    write(tmp_path, "F0000003", raw=b"")
    write(tmp_path, TAGS["F0000003"], HEAD + "CGC1\tCAZyme\tc1\tgood\n")
    migrate(tmp_path, "--apply")
    p = tmp_path / "results/function/cazy_cgc" / hash_bucket_for_type("cazy_cgc", "F0000003") / "F0000003.cgc.tsv.gz"
    assert "good" in gzip.open(p, "rt").read()


def test_merge_key_is_the_locustag_and_old_names_stop_it(tmp_path):
    ok = write(tmp_path, "F0000001", HEAD + "CGC1\tCAZyme\tc1\tg1\nCGC1\tTC\tc1\tg2\n")
    out = tmp_path / "o.csv"
    r = subprocess.run([sys.executable, str(MERGE), "-o", str(out), str(ok)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert list(csv.reader(out.open()))[1:] == [["F0000001", "CGC1", "c1", "g1;g2"]]
    old = write(tmp_path, TAGS["F0000002"])
    r = subprocess.run([sys.executable, str(MERGE), "-o", str(out), str(ok), str(old)], capture_output=True, text=True)
    assert r.returncode and "migrate_cgc_to_locustag" in r.stderr


def test_module_and_caller_use_locustag():
    mod = (REPO / "nextflow/modules/BFD/CAZY_CGC/main.nf").read_text()
    assert not re.search(r"hashBucketForType\('cazy_cgc', m\.id|\$\{m\.id\}", mod)
    assert "byLocustag('cazy_cgc'" in (REPO / "nextflow/subworkflows/local/BFD_FUNCTIONAL.nf").read_text()
