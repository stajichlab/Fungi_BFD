"""verify_BFD_duckDB.py warns about tables/*.parquet files that the database does not expose.

eggnog, tcdb, cazy_cgc, phobius and deeptmhmm were merged but had no view until
2026-12-29, and nothing said so. The first test runs without duckdb.
"""
import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[1] / "bin"
SQL = BIN.parents[1] / "sql"
VERIFY = BIN / "verify_BFD_duckDB.py"
spec = importlib.util.spec_from_file_location("verify_bfd", VERIFY)
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

ADDED = ["eggnog", "tcdb", "cazy_cgc", "phobius", "deeptmhmm"]


def test_unregistered_lists_only_files_nothing_reads():
    sql = "CREATE VIEW a AS SELECT * FROM read_parquet('/t/a.parquet');"
    names = ["a.parquet", "aa.parquet", "swissprot_subject.parquet"]
    assert verify.unregistered(names, sql, ["swissprot_subject"]) == ["aa.parquet"]


@pytest.mark.parametrize("name", ADDED)
def test_added_table_is_an_optional_view_with_a_description(name):
    build = (BIN / "build_BFD_duckDB.sh").read_text()
    assert re.search(rf"^mkview {name}\s+{name}\.parquet\s+0$", build, re.M)
    assert f"COMMENT ON VIEW {name} IS '" in (SQL / "bfd_compat_views.sql").read_text()


@pytest.mark.skipif(shutil.which("duckdb") is None, reason="duckdb CLI not on PATH")
def test_verify_prints_the_warning(tmp_path):
    db = tmp_path / "t.duckdb"
    seen, unseen = tmp_path / "seen.parquet", tmp_path / "unseen.parquet"
    sql = (f"COPY (SELECT 1 AS x) TO '{seen}' (FORMAT PARQUET);"
           f"COPY (SELECT 1 AS x) TO '{unseen}' (FORMAT PARQUET);"
           f"CREATE VIEW seen AS SELECT * FROM read_parquet('{seen}');")
    subprocess.run(["duckdb", str(db), "-c", sql], check=True, capture_output=True)
    r = subprocess.run([sys.executable, str(VERIFY), "--db", str(db), "--tables-dir", str(tmp_path)],
                       capture_output=True, text=True)
    warning = [l for l in r.stderr.splitlines() if l.startswith("WARNING")]
    assert len(warning) == 1 and "unseen.parquet" in warning[0] and " seen.parquet" not in warning[0]
