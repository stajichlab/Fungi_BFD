"""Fixture tests for the TRUNCATED action in
scripts/one-off/migrate_infernal_to_locustag.py.

A partial cmscan tblout does not look partial: on the live store 2026-12-23,
3 of the 14 truncated files carried 1,604 rows each, well above the 217-row
median of a complete scan. The only reliable marker is the final `# [ok]` line
cmscan writes last. These tests build a miniature store and check that a file
missing that line is quarantined rather than migrated, so storeDir re-runs it.

No HPCC paths and no real data.
"""
import gzip
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
MIG = REPO / "scripts" / "one-off" / "migrate_infernal_to_locustag.py"


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


mig = _load(MIG, "migrate_infernal")

HITS = (
    "1 5S_rRNA RF00001 ctg1 - - cm 1 119 100 218 + no 1 0.52 0.0 95.2 1e-20 ! - "
    "- - - - - - 119 500 5S ribosomal RNA\n"
)
FOOTER_OK = "#\n# Target file: Rfam.cm\n# [ok]\n"
FOOTER_CUT = "#\n# Target file: Rfam.cm\n"


def _write(path, n_hits, complete):
    path.parent.mkdir(parents=True, exist_ok=True)
    body = "# idx target name\n" + HITS * n_hits + (FOOTER_OK if complete else FOOTER_CUT)
    with gzip.open(path, "wt") as fh:
        fh.write(body)


@pytest.fixture
def store(tmp_path):
    """Two genomes: one complete, one truncated but with MORE rows."""
    d = tmp_path / "infernal"
    _write(d / "aa" / "Genus_species_STRAINA.rfam.tblout.gz", 3, True)
    _write(d / "bb" / "Genus_species_STRAINB.rfam.tblout.gz", 99, False)
    return d


OUT_BY_LT = {
    "AAAA1111": "Genus_species_STRAINA",
    "BBBB2222": "Genus_species_STRAINB",
}


def test_scan_complete_reads_the_ok_line(store):
    ok = store / "aa" / "Genus_species_STRAINA.rfam.tblout.gz"
    cut = store / "bb" / "Genus_species_STRAINB.rfam.tblout.gz"
    assert mig.scan_complete(ok) is True
    assert mig.scan_complete(cut) is False


def test_row_count_alone_would_not_catch_it(store):
    """Guards the reason this check exists, not just that it exists."""
    cut = store / "bb" / "Genus_species_STRAINB.rfam.tblout.gz"
    ok = store / "aa" / "Genus_species_STRAINA.rfam.tblout.gz"
    n = lambda p: sum(1 for l in gzip.open(p, "rt") if not l.startswith("#"))
    assert n(cut) > n(ok), "fixture must mirror the live case: partial file is larger"


def test_truncated_is_quarantined_not_migrated(store):
    plan, _paths = mig.build_plan(str(store), OUT_BY_LT)
    action = {stem: act for stem, _lt, act, _b, _why in plan}
    assert action["Genus_species_STRAINA"] == "MIGRATE"
    assert action["Genus_species_STRAINB"] == "TRUNCATED"


def test_truncated_keeps_its_locustag_in_the_manifest(store):
    """The row must name the genome, so the re-run can be traced back to it."""
    plan, _paths = mig.build_plan(str(store), OUT_BY_LT)
    row = [r for r in plan if r[0] == "Genus_species_STRAINB"][0]
    assert row[1] == "BBBB2222"
    assert "[ok]" in row[4]


def test_truncated_file_does_not_win_a_duplicate_claim(tmp_path):
    """A complete file must beat a truncated one resolving to the same LOCUSTAG."""
    d = tmp_path / "infernal"
    _write(d / "aa" / "Genus_species_STRAINA.rfam.tblout.gz", 2, True)
    _write(d / "bb" / "AAAA1111.rfam.tblout.gz", 50, False)
    plan, _paths = mig.build_plan(str(d), {"AAAA1111": "Genus_species_STRAINA"})
    action = {stem: act for stem, _lt, act, _b, _why in plan}
    assert action["AAAA1111"] == "TRUNCATED"
    assert action["Genus_species_STRAINA"] == "MIGRATE"


def test_no_ok_check_skips_the_scan(store):
    """--no-ok-check must restore the old all-MIGRATE behaviour exactly."""
    plan, _paths = mig.build_plan(str(store), OUT_BY_LT, check_ok=False)
    assert {act for _s, _lt, act, _b, _w in plan} == {"MIGRATE"}


def test_unreadable_member_is_not_called_complete(tmp_path):
    bad = tmp_path / "infernal" / "aa" / "Genus_species_STRAINA.rfam.tblout.gz"
    bad.parent.mkdir(parents=True)
    bad.write_bytes(b"\x1f\x8b\x08\x00 not really gzip")
    assert mig.scan_complete(bad) is False
