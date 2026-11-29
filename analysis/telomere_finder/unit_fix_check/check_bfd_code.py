"""Run the real BFD summarize_telomeres.py call code (branch telomere-balanced-unit-kmer-strand) on every genome
and compare with analyze_rule3.py. Usage: check_bfd_code.py RESULTS_DIR TMP_DIR"""
import csv, gzip, os, sys, collections, importlib.util
R, TMP = sys.argv[1], sys.argv[2]
spec = importlib.util.spec_from_file_location("st", "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_telomere_canonical/nextflow/bin/summarize_telomeres.py")
ST = importlib.util.module_from_spec(spec); spec.loader.exec_module(ST)
V2 = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function/results/genome_stats/telomeres_v2"
exp = {r["asmid"]: r for r in csv.DictReader(gzip.open(f"{R}/call_rule3.tsv.gz", "rt"), delimiter="\t")}
stored = {}
for b in sorted(os.listdir(V2)):
    for f in os.listdir(f"{V2}/{b}"):
        if f.endswith(".telomere_denovo.tsv"): stored[f[: -len(".telomere_denovo.tsv")]] = f"{V2}/{b}/{f}"
HDR = None; new = collections.defaultdict(list)
with gzip.open(f"{R}/new_denovo_summary.tsv.gz", "rt") as fh:
    HDR = fh.readline()
    for line in fh: new[line.split("\t", 1)[0]].append(line)
n = same = 0; calls = collections.Counter()
for a, e in exp.items():
    if a in new:
        open(f"{TMP}/g.telomere_denovo.tsv", "w").write(HDR + "".join(new[a])); base = f"{TMP}/g"
    else:
        base = stored[a][: -len(".telomere_denovo.tsv")]
    d = ST.load_denovo(base + ".telomeres.tsv.gz")
    c = ST.telomere_call(1 if e["prod_call"] == "motif_found" else 0, d)
    got = (c, d["telomere_denovo_unit"], str(d["telomere_denovo_n_ends"]))
    want = (e["rule3_call"], e["unit"], e["ends"])
    n += 1; same += got == want; calls[c] += 1
    if got != want and n - same <= 5: print("DIFF", a, got, want)
print("genomes", n, "BFD code == analysis", same)
print(sorted(calls.items(), key=lambda q: -q[1]))
