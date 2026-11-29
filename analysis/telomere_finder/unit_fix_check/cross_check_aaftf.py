"""Stacked BFD (fixed finder + gate, branch telomere-balanced-unit-kmer-strand) vs AAFTF feature branch, de novo call."""
import csv, gzip, io, os, random, re, sys, contextlib, importlib.util, collections
WT = "/bigdata/stajichlab/jstajich/projects/AAFTF/.claude/worktrees/telomere"
sys.path.insert(0, WT)
from aaftf import telomere as T
RUN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function"
BIN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_telomere_canonical/nextflow/bin"
D = os.path.dirname(os.path.abspath(__file__))
def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
NEW = load(f"{BIN}/denovo_telomere_repeats.py", "new"); ST = load(f"{BIN}/summarize_telomeres.py", "st")
def tag(species, strain):
    s = (strain or "").split(";")[0].replace(":", " "); s = s.strip("*").replace("*", "-")
    t = f"{species} {s}".replace("'", "").replace('"', "")
    return re.sub(r"[\s/#\[\]?{}]+", "_", t).strip("_")
summ = {r["ASMID"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
dna = set(os.listdir(f"{RUN}/input/dna")); paths = {}
for r in csv.DictReader(open(f"{RUN}/samples.csv")):
    f = f"{tag(r.get('SPECIES',''), r.get('STRAIN',''))}.scaffolds.fa.gz"
    if f in dna: paths[r["ASMID"]] = f"{RUN}/input/dna/{f}"
for line in open("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/analysis/telomere_finder/outputs/ground_truth_genomes.tsv"):
    a, _sp, fa = line.split("\t")[:3]; paths[a] = f"{RUN}/{fa}"
rng = random.Random(9)
ids = [r["asmid"] for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")]
have = sorted(a for a in summ if a in paths)
def pick(cond, n):
    c = [a for a in have if cond(summ[a]) and a not in ids]; rng.shuffle(c); ids.extend(c[:n])
pick(lambda r: r["telomere_call"] == "short_unit_nonpolar", 15)
pick(lambda r: r["telomere_call"] == "short_unit_few_ends", 10)
pick(lambda r: r["telomere_call"] == "denovo_found" and len(r["telomere_denovo_unit"]) in (4, 5), 25)
pick(lambda r: r["telomere_call"] == "strand_biased_only", 5)
MAP = {"denovo_found": "denovo", "strand_biased_only": "strand_biased", "no_terminal_repeat": "none"}
out = csv.writer(open(sys.argv[3], "w"), delimiter="\t")
out.writerow("asmid prod_call bfd_call bfd_unit bfd_ends bfd_pol aaftf_call aaftf_unit aaftf_ends aaftf_pol same".split())
def fasta(path):
    name, buf = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None: yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else: buf.append(line.strip())
    if name is not None: yield name, "".join(buf)
n = same = 0
for a in ids:
    base = os.path.join(D, "g")
    with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
        NEW.main([paths[a], "--asmid", a, "--ends-out", base + ".telomere_denovo_ends.tsv.gz", "--summary-out", base + ".telomere_denovo.tsv"])
    d = ST.load_denovo(base + ".telomeres.tsv.gz")
    bc = ST.telomere_call(0, d); bc = MAP.get(bc, bc)
    bp = d["telomere_denovo_polarity"]; b = (bc, d["telomere_denovo_unit"], d["telomere_denovo_n_ends"], "" if bp == "" else f"{bp:.3f}")
    sc = T.TelomereScan(mode="denovo")
    for name, s in fasta(paths[a]): sc.add(name, s)
    r = sc.result()
    aa = (r.call, r.denovo_unit, r.denovo_n_ends, "" if r.denovo_polarity is None else f"{round(r.denovo_polarity, 3):.3f}")
    n += 1; same += b == aa
    out.writerow([a, summ.get(a, {}).get("telomere_call", ""), *b, *aa, b == aa])
    if b != aa: print("DIFF", a, b, aa, flush=True)
print("genomes", n, "same (call, unit, ends, polarity)", same)
