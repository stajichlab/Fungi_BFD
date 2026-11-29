"""Summarise verify.py results. Usage: analyze.py PROD_SUMMARY_TSV RESULTS_DIR   (/usr/bin/python3.12)

Four states per genome: finder old/new (new = unit-label and k-mer strand fixes, rerun) x gate old/new
(new = Fungi_BFD 26e5ceb: polarity test for 4-5 bp units, top-unit replacement).
Genomes that were not rerun have no strand-balanced unit and no k-mer end, so old finder = new finder.
"""
import csv, gzip, os, sys, collections
prod = {r["ASMID"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
R = sys.argv[2]
V2 = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function/results/genome_stats/telomeres_v2"
C = collections.Counter

def short(l, n, p, gate):
    if l <= 3: return True
    if gate and l <= 5: return n < 5 or p is None or p < 0.80
    return False

def decide(rows, gate):
    """rows of one de novo summary -> (call, unit, ends, polarity)."""
    status = rows[-1]["status"]
    c = [(r["unit"], int(r["n_ends"]), None if r["polarity"] == "NA" else float(r["polarity"])) for r in rows[:-1] if r["status"] == "candidate"]
    if status != "repeat_found" or not c:
        return ("strand_biased_only" if status == "strand_biased_only" else "no_terminal_repeat", "", 0, None)
    top = c[0]
    if gate and short(len(top[0]), top[1], top[2], True):
        for u, n, p in c[1:]:
            if len(u) > 3 and n >= 5 and p is not None and p >= 0.80:
                top = (u, n, p); break
    u, n, p = top
    if not short(len(u), n, p, gate): return ("denovo_found", u, n, p)
    if n < 5 or p is None: return ("short_unit_few_ends", u, n, p)
    return ("short_unit_nonpolar" if p < 0.80 else "short_unit_polar", u, n, p)

old = {}
for b in sorted(os.listdir(V2)):
    for f in os.listdir(f"{V2}/{b}"):
        if f.endswith(".telomere_denovo.tsv"):
            rows = list(csv.DictReader(open(f"{V2}/{b}/{f}"), delimiter="\t"))
            old[f[: -len(".telomere_denovo.tsv")]] = [r for r in rows[:-1] if r["status"] == "candidate"] + rows[-1:]
new = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(f"{R}/new_denovo_summary.tsv.gz", "rt"), delimiter="\t"):
    if r["status"] == "candidate" or r["unit"] == ".": new[r["ASMID"]].append(r)
ends = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(f"{R}/new_denovo_ends.tsv.gz", "rt"), delimiter="\t"):
    ends[r["ASMID"]].append({"unit_canonical": sys.intern(r["unit_canonical"]), "scaffold": r["scaffold"], "scaffold_len": int(r["scaffold_len"])})
sel = list(csv.DictReader(open(f"{R}/selected.tsv"), delimiter="\t"))
print("genomes with stored de novo table", len(old), "| selected for rerun", len(sel), "with fasta", sum(r["has_fasta"] == "1" for r in sel), "| rerun done", len(new))
print("selected but not rerun (no FASTA found): old finder result is used for them:", sum(r["has_fasta"] != "1" for r in sel))

print("\n== 1. k-mer fallback ends: bases covered per strand ==")
km = list(csv.DictReader(open(f"{R}/kmer_strand_cover.tsv"), delimiter="\t"))
k = C()
for r in km:
    c, rv, fw = int(r["covered"]), int(r["reverse_covered"]), int(r["forward_covered"])
    if c == 0: k["not reproduced"] += 1
    elif rv + fw == 0: k["palindromic unit (no orientation)"] += 1
    elif rv == fw: k["tie (forward == reverse)"] += 1
    elif rv and fw: k["both strands present, one larger"] += 1; k["  of these: minority share >= 25%"] += min(rv, fw) / (rv + fw) >= 0.25
    else: k["one strand only"] += 1
print("k-mer fallback ends", len(km), "in genomes", len({r["asmid"] for r in km}))
for n, v in k.items(): print(f"  {n}\t{v}")

state = {}
repro = 0
for a, p in prod.items():
    if a not in old: continue
    motif = p["telomere_call"] == "motif_found"
    o = old[a]; w = new.get(a, o)
    s = {key: decide(rows, gate) for key, rows, gate in (("old_old", o, False), ("old_gate", o, True), ("fix_old", w, False), ("fix_gate", w, True))}
    repro += motif or s["old_old"][0] == p["telomere_call"]
    if motif: s = {k_: ("motif_found",) + v[1:] for k_, v in s.items()}
    state[a] = s
print("\ngenomes scored", len(state), "| production call reproduced by old finder + old gate:", repro)

def trans(a_key, b_key, title):
    print(f"\n== {title} ==")
    t = C((s[a_key][0], s[b_key][0]) for s in state.values())
    for (x, y), v in sorted(t.items(), key=lambda q: -q[1]):
        if x != y: print(f"  {x}\t{y}\t{v}")
    print("  changed:", sum(v for (x, y), v in t.items() if x != y))
trans("old_old", "old_gate", "2a. gate only (old finder): production -> gate")
trans("old_old", "fix_old", "2b. finder fixes only (old gate)")
trans("old_gate", "fix_gate", "2c. finder fixes on top of the gate")
trans("old_old", "fix_gate", "2d. production -> both")
for key in ("old_old", "old_gate", "fix_old", "fix_gate"):
    print(f"  calls {key}:", sorted(C(s[key][0] for s in state.values()).items(), key=lambda q: -q[1]))

def no_unit_to_denovo(key, title):
    x = [(a, s) for a, s in state.items() if s["old_old"][0] in ("no_terminal_repeat", "strand_biased_only") and s[key][0] == "denovo_found"]
    print(f"\n== 3. production call without a unit -> denovo_found, {title}: {len(x)} genomes ==")
    print("  unit length:", sorted(C(len(s[key][1]) for _, s in x).items()))
    print("  (ends, polarity):", sorted(C((s[key][2], s[key][3]) for _, s in x).items()))
    same = C()
    for a, s in x:
        e = [q for q in ends[a] if q["unit_canonical"] == s[key][1]]
        same["both ends on one scaffold" if len(e) == 2 and len({q["scaffold"] for q in e}) == 1 else "ends on different scaffolds"] += 1
        same["  shortest scaffold with the unit < 100 kb"] += min(int(q["scaffold_len"]) for q in e) < 100000
    print("  ", dict(same))
no_unit_to_denovo("fix_old", "finder fixes + old gate")
no_unit_to_denovo("fix_gate", "finder fixes + gate")

def polbin(p): return "NA" if p is None else "<0.6" if p < 0.6 else "0.6-0.8" if p < 0.8 else ">=0.8"
def endbin(n): return "2" if n == 2 else "3-4" if n < 5 else "5-9" if n < 10 else ">=10"
def lenbin(u): return "4-5" if len(u) < 6 else "6" if len(u) == 6 else "7-8" if len(u) < 9 else "9-12" if len(u) < 13 else ">=13"
for key in ("old_old", "fix_gate"):
    dn = [s[key] for s in state.values() if s[key][0] == "denovo_found"]
    print(f"\n== 4. denovo_found, state {key}: {len(dn)} genomes ==")
    t = C((endbin(c[2]), polbin(c[3])) for c in dn)
    for eb in ("2", "3-4", "5-9", ">=10"): print(f"  ends {eb}:", {pb: t[(eb, pb)] for pb in ("<0.6", "0.6-0.8", ">=0.8", "NA")})
    t = C((lenbin(c[1]), polbin(c[3])) for c in dn)
    for lb in ("4-5", "6", "7-8", "9-12", ">=13"): print(f"  unit {lb} bp:", {pb: t[(lb, pb)] for pb in ("<0.6", "0.6-0.8", ">=0.8", "NA")})
    print("  >= 5 ends and polarity >= 0.8:", sum(c[2] >= 5 and c[3] is not None and c[3] >= 0.8 for c in dn), "| polarity < 0.8:", sum(c[3] is not None and c[3] < 0.8 for c in dn), "| 2 ends at polarity 0.5:", sum(c[2] == 2 and c[3] == 0.5 for c in dn))

with gzip.open(f"{R}/call_states.tsv.gz", "wt", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["asmid", "rerun"] + [f"{k_}_{f}" for k_ in ("old_old", "old_gate", "fix_old", "fix_gate") for f in ("call", "unit", "ends", "pol")])
    for a, s in sorted(state.items()):
        w.writerow([a, int(a in new)] + [("" if v is None else v) for k_ in ("old_old", "old_gate", "fix_old", "fix_gate") for v in s[k_]])
