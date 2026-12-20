#!/usr/bin/env python3
"""Compare two TargetP short-format summaries (plain or .gz).  usage: cmp_targetp.py A B [label]"""
import sys, gzip
def load(p):
    op = gzip.open if p.endswith('.gz') else open
    d = {}
    for l in op(p, 'rt'):
        if l.startswith('#'): continue
        x = l.rstrip('\n').split('\t'); d[x[0]] = (x[1], float(x[2]), float(x[3]), float(x[4]), x[5] if len(x) > 5 else '')
    return d
a, b = load(sys.argv[1]), load(sys.argv[2]); lab = sys.argv[3] if len(sys.argv) > 3 else ''
common = sorted(set(a) & set(b))
pred = cs = anyp = gt6 = gt3 = gt2 = 0; mx = 0.0; ex = []
for k in common:
    x, y = a[k], b[k]
    d = max(abs(x[i] - y[i]) for i in (1, 2, 3)); mx = max(mx, d)
    if d > 0: anyp += 1
    if d > 1.5e-6: gt6 += 1
    if d > 1e-3: gt3 += 1
    if d > 1e-2: gt2 += 1
    if x[0] != y[0]:
        pred += 1
        if len(ex) < 5: ex.append((k, x, y))
    if x[4] != y[4]: cs += 1
print(f"{lab}: A={len(a)} B={len(b)} common={len(common)} onlyA={len(set(a)-set(b))} onlyB={len(set(b)-set(a))}")
print(f"  call differs: {pred}  cleavage-site differs: {cs}  prob differs at all: {anyp}  >1.5e-6: {gt6}  >1e-3: {gt3}  >1e-2: {gt2}  max|dprob|={mx:.2e}")
for e in ex: print("  e.g.", e)
