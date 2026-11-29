"""Effect of the 2026-11-28 rule: polarity test for units of every length. Usage: analyze_rule3.py PROD_SUMMARY RESULTS_DIR

Rule (unit = top de novo unit, no motif tract):
  top unit   first candidate with >= 4 bp, >= 5 ends, polarity >= 0.80; else the candidate at the most ends
  <= 3 bp    short_unit_few_ends (< 5 ends or no polarity) / short_unit_nonpolar / short_unit_polar
  >= 4 bp    denovo_few_ends (< 5 ends) / denovo_nonpolar (polarity < 0.80 or none) / denovo_found
"""
import csv, gzip, os, sys, collections
prod = {r["ASMID"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
R = sys.argv[2]; C = collections.Counter
V2 = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function/results/genome_stats/telomeres_v2"

def rule3(rows):
    status = rows[-1]["status"]
    c = [(r["unit"], int(r["n_ends"]), None if r["polarity"] == "NA" else float(r["polarity"])) for r in rows[:-1]]
    if status != "repeat_found" or not c:
        return ("strand_biased_only" if status == "strand_biased_only" else "no_terminal_repeat", "", 0, None)
    ok = lambda u, n, p: len(u) > 3 and n >= 5 and p is not None and p >= 0.80
    u, n, p = next((x for x in c if ok(*x)), c[0])
    if ok(u, n, p): return ("denovo_found", u, n, p)
    pre = "short_unit" if len(u) <= 3 else "denovo"
    if n < 5 or (p is None and pre == "short_unit"): return (pre + "_few_ends", u, n, p)
    if p is None or p < 0.80: return (pre + "_nonpolar", u, n, p)
    return ("short_unit_polar", u, n, p)

rows_of = {}
for b in sorted(os.listdir(V2)):
    for f in os.listdir(f"{V2}/{b}"):
        if f.endswith(".telomere_denovo.tsv"):
            rows = list(csv.DictReader(open(f"{V2}/{b}/{f}"), delimiter="\t"))
            rows_of[f[: -len(".telomere_denovo.tsv")]] = [r for r in rows[:-1] if r["status"] == "candidate"] + rows[-1:]
new = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(f"{R}/new_denovo_summary.tsv.gz", "rt"), delimiter="\t"):
    if r["status"] == "candidate" or r["unit"] == ".": new[r["ASMID"]].append(r)
rows_of.update(new)
before = {r["asmid"]: r for r in csv.DictReader(gzip.open(f"{R}/call_states.tsv.gz", "rt"), delimiter="\t")}

res = {a: rule3(rows_of[a]) for a in prod if a in rows_of}
final = {a: ("motif_found" if prod[a]["telomere_call"] == "motif_found" else res[a][0]) for a in res}
print("genomes", len(final))
print("calls, new rule:", sorted(C(final.values()).items(), key=lambda q: -q[1]))
print("\nfixes + 26e5ceb gate -> new rule:")
t = C((before[a]["fix_gate_call"], final[a]) for a in final)
for (x, y), v in sorted(t.items(), key=lambda q: -q[1]):
    if x != y: print(f"  {x}\t{y}\t{v}")
print("  changed:", sum(v for (x, y), v in t.items() if x != y))
print("\nproduction -> new rule:")
t = C((prod[a]["telomere_call"], final[a]) for a in final)
for (x, y), v in sorted(t.items(), key=lambda q: -q[1]):
    if x != y: print(f"  {x}\t{y}\t{v}")
print("  changed:", sum(v for (x, y), v in t.items() if x != y))

print("\n== recall check: de novo call alone in the 12,191 motif_found genomes (motif tract = reference) ==")
m = [a for a in res if prod[a]["telomere_call"] == "motif_found"]
print("  new rule:", sorted(C(res[a][0] for a in m).items(), key=lambda q: -q[1]))
print("  26e5ceb gate:", sorted(C(before[a]["fix_gate_call"] if False else None for a in m).items())[:0] or "see below")
def gate_only(rows):
    c = [(r["unit"], int(r["n_ends"]), None if r["polarity"] == "NA" else float(r["polarity"])) for r in rows[:-1]]
    st = rows[-1]["status"]
    if st != "repeat_found" or not c: return "strand_biased_only" if st == "strand_biased_only" else "no_terminal_repeat"
    sh = lambda u, n, p: len(u) <= 3 or (len(u) <= 5 and (n < 5 or p is None or p < 0.8))
    top = c[0]
    if sh(*top): top = next((x for x in c[1:] if len(x[0]) > 3 and x[1] >= 5 and x[2] is not None and x[2] >= 0.8), top)
    u, n, p = top
    if not sh(u, n, p): return "denovo_found"
    if n < 5 or p is None: return "short_unit_few_ends"
    return "short_unit_nonpolar" if p < 0.8 else "short_unit_polar"
print("  26e5ceb gate:", sorted(C(gate_only(rows_of[a]) for a in m).items(), key=lambda q: -q[1]))
tc = lambda a: int(prod[a]["telomere_terminal_count"] or 0)
for lo, hi in ((1, 1), (2, 4), (5, 9), (10, 10**6)):
    g = [a for a in m if lo <= tc(a) <= hi]
    print(f"  motif terminal tracts {lo}-{hi if hi < 10**6 else '+'}: genomes {len(g)}", sorted(C(res[a][0] for a in g).items(), key=lambda q: -q[1]))

with gzip.open(f"{R}/call_rule3.tsv.gz", "wt", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow("asmid prod_call fix_gate_call rule3_call denovo_class unit ends pol".split())
    for a in sorted(final): w.writerow([a, prod[a]["telomere_call"], before[a]["fix_gate_call"], final[a], res[a][0], res[a][1], res[a][2], "" if res[a][3] is None else res[a][3]])
