import os, sys, random
sys.argv = ['x', sys.argv[1], sys.argv[2]]
exec(open('select_genomes.py').read().split("sc = [n for n")[0])   # reuse helpers (lt_of, result, pick)
used = {l.split('\t')[0] for f in ('genomes_run1.tsv','genomes_add.tsv') for l in open(f)}
random.seed(23)
sc = [n for n in names if n.startswith('Saccharomyces_cerevisiae_') and n[:-len('.proteins.fa.gz')] not in used]
reuse = pick(sc, 3)
rest = [n for n in names[700::900] if n[:-len('.proteins.fa.gz')] not in used and not n.startswith('Saccharomyces_cerevisiae')]
fail = pick(rest, 4)
def write(path, rows):
    with open(path, 'w') as f:
        for fn, lt in rows: f.write(f"{fn[:-len('.proteins.fa.gz')]}\t{lt}\t{os.path.join(D, fn)}\n")
write('genomes_reuse.tsv', reuse); write('genomes_fail.tsv', fail)
