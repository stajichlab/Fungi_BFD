"""Tests for the combined telomere call in bin/summarize_telomeres.py."""
import gzip
import importlib.util
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "bin"
_spec = importlib.util.spec_from_file_location("summarize_telomeres", BIN / "summarize_telomeres.py")
st = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(st)

HDR = ("ASMID\tunit\tperiod\tn_ends\tn_ends_examined\tfrac_ends\tmedian_tract_len\t"
       "bg_windows\tbg_hits\tenrichment\tpolarity\tstrand_biased_ends\tstatus\n")


def write_denovo(dirpath, asmid, cand_unit, n_ends, status, biased=0, pol=1.0):
    rows = HDR
    if cand_unit:
        rows += f"{asmid}\t{cand_unit}\t{len(cand_unit)}\t{n_ends}\t20\t0.5\t100\t300\t0\tbg0\t{pol}\t{biased}\tcandidate\n"
    rows += f"{asmid}\t.\t0\t0\t20\t0\t0\t300\t0\tNA\tNA\t{biased}\t{status}\n"
    (dirpath / f"{asmid}.telomere_denovo.tsv").write_text(rows)


def tract_path(dirpath, asmid):
    return str(dirpath / f"{asmid}.telomeres.tsv.gz")


def test_load_denovo_missing_returns_empty(tmp_path):
    assert st.load_denovo(tract_path(tmp_path, "A1")) == {}
    assert st.telomere_call(0, {}) == ""
    assert st.telomere_call(3, {}) == "motif_found"


def test_calls(tmp_path):
    write_denovo(tmp_path, "L", "AGGGTTAGTT", 12, "repeat_found")
    d = st.load_denovo(tract_path(tmp_path, "L"))
    assert d["telomere_denovo_unit_len"] == 10 and d["telomere_denovo_n_ends"] == 12
    assert st.telomere_call(0, d) == "denovo_found"
    assert st.telomere_call(5, d) == "motif_found"

    write_denovo(tmp_path, "S", "ATT", 30, "repeat_found", pol=0.52)
    assert st.telomere_call(0, st.load_denovo(tract_path(tmp_path, "S"))) == "short_unit_nonpolar"

    write_denovo(tmp_path, "P", "CT", 12, "repeat_found", pol=1.0)
    assert st.telomere_call(0, st.load_denovo(tract_path(tmp_path, "P"))) == "short_unit_polar"

    # Too few ends: polarity is not informative.
    write_denovo(tmp_path, "F", "ATT", 3, "repeat_found", pol=0.33)
    assert st.telomere_call(0, st.load_denovo(tract_path(tmp_path, "F"))) == "short_unit_few_ends"

    write_denovo(tmp_path, "B", None, 0, "strand_biased_only", biased=4)
    d = st.load_denovo(tract_path(tmp_path, "B"))
    assert d["telomere_denovo_strand_biased_ends"] == 4
    assert st.telomere_call(0, d) == "strand_biased_only"

    write_denovo(tmp_path, "N", None, 0, "no_terminal_repeat")
    assert st.telomere_call(0, st.load_denovo(tract_path(tmp_path, "N"))) == "no_terminal_repeat"


def write_denovo_multi(dirpath, asmid, cands, status="repeat_found"):
    """cands: list of (unit, n_ends, polarity), written in the given order (the finder lists most ends first)."""
    rows = HDR
    for unit, n_ends, pol in cands:
        rows += f"{asmid}\t{unit}\t{len(unit)}\t{n_ends}\t20\t0.5\t100\t300\t0\tbg0\t{pol}\t0\tcandidate\n"
    rows += f"{asmid}\t.\t0\t0\t20\t0\t0\t300\t0\tNA\tNA\t0\t{status}\n"
    (dirpath / f"{asmid}.telomere_denovo.tsv").write_text(rows)


def call_for(tmp_path, asmid, cands):
    write_denovo_multi(tmp_path, asmid, cands)
    d = st.load_denovo(tract_path(tmp_path, asmid))
    return st.telomere_call(0, d), d


def test_is_short_unit_boundaries():
    assert st.is_short_unit(3, 50, 1.0)          # <= 3 bp is always gated
    assert st.is_short_unit(2, 50, 1.0)
    assert not st.is_short_unit(4, 5, 0.80)      # 4 bp passes at 5 ends and polarity 0.80
    assert st.is_short_unit(4, 4, 1.0)           # too few ends
    assert st.is_short_unit(5, 8, 0.79)          # polarity below the minimum
    assert st.is_short_unit(5, 8, None)          # polarity undefined
    assert not st.is_short_unit(6, 2, 0.5)       # >= 6 bp is never gated


def test_short_unit_with_more_ends_does_not_hide_polar_longer_unit(tmp_path):
    call, d = call_for(tmp_path, "H", [("ATT", 30, 0.5), ("ACTGATGTTCTTTAGGGAGGT", 5, 1.0)])
    assert call == "denovo_found"
    assert d["telomere_denovo_unit"] == "ACTGATGTTCTTTAGGGAGGT"
    assert d["telomere_denovo_n_ends"] == 5


def test_only_gated_units_fall_back_to_first_candidate(tmp_path):
    call, d = call_for(tmp_path, "G", [("ATT", 30, 0.52), ("AGGT", 8, 0.5)])
    assert call == "short_unit_nonpolar"
    assert d["telomere_denovo_unit"] == "ATT"


def test_four_and_five_bp_units_need_the_polarity_test(tmp_path):
    assert call_for(tmp_path, "A1", [("AGGT", 8, 1.0)])[0] == "denovo_found"
    assert call_for(tmp_path, "A2", [("AGGT", 8, 0.5)])[0] == "short_unit_nonpolar"
    assert call_for(tmp_path, "A3", [("AGGT", 3, 1.0)])[0] == "short_unit_few_ends"
    assert call_for(tmp_path, "A4", [("AGGTT", 4, 1.0)])[0] == "short_unit_few_ends"
    assert call_for(tmp_path, "A5", [("AGGTT", 5, 0.8)])[0] == "denovo_found"


def test_six_bp_and_longer_units_are_not_gated(tmp_path):
    assert call_for(tmp_path, "L6", [("AGGGTT", 2, 0.5)])[0] == "denovo_found"


def test_motif_still_wins_over_gated_unit(tmp_path):
    write_denovo_multi(tmp_path, "M", [("ATT", 30, 0.5)])
    assert st.telomere_call(3, st.load_denovo(tract_path(tmp_path, "M"))) == "motif_found"


def test_weak_longer_unit_does_not_replace_gated_top_unit(tmp_path):
    call, d = call_for(tmp_path, "W", [("ATT", 30, 0.52), ("AGGGTT", 2, 0.5)])
    assert call == "short_unit_nonpolar"
    assert d["telomere_denovo_unit"] == "ATT"
    # Enough ends but low polarity: still not promoted.
    call, d = call_for(tmp_path, "W2", [("ATT", 30, 0.52), ("AGGGTT", 6, 0.6)])
    assert call == "short_unit_nonpolar" and d["telomere_denovo_unit"] == "ATT"
    # Enough ends and polarity: promoted.
    call, d = call_for(tmp_path, "W3", [("ATT", 30, 0.52), ("AGGGTT", 5, 0.8)])
    assert call == "denovo_found" and d["telomere_denovo_unit"] == "AGGGTT"
