#!/usr/bin/env python3
"""Build assets/targetp_canaries.fa and a candidate list from an existing proteome + TargetP result.
usage: make_targetp_canaries.py <proteins.fa.gz> <existing_summary.targetp2.gz> <out_fa>
Golden values are NOT taken from the old result: run targetp (libtensorflow 2.18.0) on <out_fa>
and write assets/targetp_canaries.tsv from that, after comparing with the bundled library."""
import gzip, re, sys, random
random.seed(7)
prot, summ, out = sys.argv[1:4]
seqs = {}
pid = None
for l in gzip.open(prot, 'rt'):
    if l[0] == '>':
        pid = l[1:].split()[0]; seqs[pid] = []
    else:
        seqs[pid].append(l.strip())
seqs = {k: ''.join(v) for k, v in seqs.items()}
rows = {}
for l in gzip.open(summ, 'rt'):
    if l[0] == '#': continue
    f = l.rstrip('\n').split('\t'); rows[f[0]] = f
pick = []
def take(pred, n, tag):
    c = [k for k, f in rows.items() if k in seqs and pred(f, seqs[k])]
    random.shuffle(c)
    for k in c[:n]:
        pick.append((tag, k, seqs[k][:200]))
take(lambda f, s: f[1] == 'SP' and float(f[3]) > 0.95 and len(s) > 250, 3, 'SP_strong')
take(lambda f, s: f[1] == 'SP' and 0.5 < float(f[3]) < 0.8, 1, 'SP_weak')
take(lambda f, s: f[1] == 'mTP' and float(f[4]) > 0.95 and len(s) > 250, 3, 'mTP_strong')
take(lambda f, s: f[1] == 'mTP' and 0.5 < float(f[4]) < 0.8, 1, 'mTP_weak')
take(lambda f, s: f[1] == 'noTP' and float(f[2]) > 0.999 and len(s) > 250, 2, 'noTP_strong')
take(lambda f, s: f[1] == 'noTP' and float(f[2]) < 0.9, 1, 'noTP_uncertain')
take(lambda f, s: len(s) < 40, 1, 'short')
take(lambda f, s: 'fragment' in (f[5] if len(f) > 5 else ''), 1, 'fragment')
sp = [p for p in pick if p[0] == 'SP_strong']
if sp:
    t, k, s = sp[0]
    pick.append(('with_X', k, s[:50] + 'X' + s[51:]))
with open(out, 'w') as fh:
    for i, (tag, k, s) in enumerate(pick, 1):
        fh.write(f">canary_{i:02d}\n{s}\n")
        print(f"canary_{i:02d}\t{tag}\t{k}\tlen={len(s)}", file=sys.stderr)
