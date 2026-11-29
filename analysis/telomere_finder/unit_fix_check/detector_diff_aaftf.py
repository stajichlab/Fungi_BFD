import importlib.util, random, sys
spec = importlib.util.spec_from_file_location("bfd", "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_telomere_canonical/nextflow/bin/denovo_telomere_repeats.py")
bfd = importlib.util.module_from_spec(spec); spec.loader.exec_module(bfd)
from aaftf import telomere as t
rng = random.Random(3)
def rnd(n, alpha="ACGT"): return "".join(rng.choice(alpha) for _ in range(n))
def mutate(s, rate):
    out = []
    for c in s:
        r = rng.random()
        if r < rate/3: continue
        if r < 2*rate/3: out.append(rng.choice("ACGT")); continue
        if r < rate: out.append(c); out.append(rng.choice("ACGT")); continue
        out.append(c)
    return "".join(out)
n = diff = hits = kmer = 0
for i in range(6000):
    k = rng.randint(1, 45)
    unit = rnd(k, rng.choice(["ACGT", "AT", "ACGT", "GT", "ACGTN"]))
    tract = mutate(unit * rng.randint(1, 400 // k + 2), rng.choice([0, 0, 0.02, 0.05, 0.1, 0.2]))
    seq = rnd(rng.choice([0, 0, 5, 30, 49, 50, 51, 80])) + tract + rnd(rng.choice([0, 10, 100, 1800]))
    seq = seq[:2000]
    a = bfd.detect(seq, 4, 40, 0.85, 50, 60)
    b = t.detect_tandem(seq)
    n += 1; hits += a is not None; kmer += bool(a and a[5] == "kmer_runs")
    if (a is None) != (b is None) or (a and tuple(a) != tuple(b)):
        diff += 1
        if diff < 5: print("DIFF", a, b, seq[:120])
for u in ["TTAGGG", "CCCTAA", "ATTATT", "AT", "ACGGTTCAGATTGCCATGAC", "GGGTTA", "AAAA", "TTAGGGTCAACA", "CT", "AG", "TGTTGACCCTAA", "TACC"]:
    assert t.canonical_unit(u) == bfd.canonical(u) and t.primitive_unit(u) == bfd.primitive(u), u
print("cases", n, "reference hits", hits, "kmer_runs hits", kmer, "differences", diff)
