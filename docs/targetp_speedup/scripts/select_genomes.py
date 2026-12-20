import os, sys, gzip, hashlib, random, json
random.seed(11)
D = sys.argv[1]; RES = sys.argv[2]
names = sorted(e.name for e in os.scandir(D) if e.name.endswith('.proteins.fa.gz') and os.path.exists(os.path.join(D, e.name)))
def lt_of(fn):
    with gzip.open(os.path.join(D, fn), 'rt') as f:
        return f.readline()[1:].split()[0].split('_')[0]
def result(lt):
    b = hashlib.sha1(lt.encode()).hexdigest()[:2]
    return os.path.join(RES, b, f"{lt}_summary.targetp2.gz")
def pick(cands, n):
    out = []
    random.shuffle(cands)
    for fn in cands:
        lt = lt_of(fn)
        if os.path.exists(result(lt)):
            out.append((fn, lt))
        if len(out) == n: break
    return out
sc = [n for n in names if n.startswith('Saccharomyces_cerevisiae_')]
other = [n for n in names[::2500] ] + [n for n in names[1250::2500]]
a = pick(sc, 12); b = pick([n for n in other if not n.startswith('Saccharomyces_cerevisiae')], 8)
extra = pick([n for n in names if n.startswith('Fusarium_oxysporum_')], 3)   # for the 'add genomes' test
def write(path, rows):
    with open(path, 'w') as f:
        for fn, lt in rows: f.write(f"{fn[:-len('.proteins.fa.gz')]}\t{lt}\t{os.path.join(D, fn)}\n")
write('genomes_run1.tsv', a + b); write('genomes_add.tsv', extra)
print(len(a + b), len(extra))
