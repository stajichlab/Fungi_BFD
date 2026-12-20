#!/usr/bin/env python3
"""Redundancy of 200-aa prefixes if genomes are deduplicated only within batches.
Genomes are ordered by file name (clusters genus/species). usage: batch_redundancy.py <hashes_dir>"""
import sys, numpy as np
H = sys.argv[1]
arrs, files = [], []   # files: (name, slice, start, n)
for i in range(24):
    a = np.fromfile(f'{H}/slice_{i}.u64', dtype=np.uint64); arrs.append(a); p = 0
    for l in open(f'{H}/slice_{i}.tsv'):
        fn, sp, n = l.rstrip('\n').split('\t'); n = int(n); files.append((fn, i, p, n)); p += n
files.sort()
h = np.concatenate([arrs[i][s:s+n] for _, i, s, n in files]); del arrs
n_per = np.array([f[3] for f in files]); tot = len(h)
fid_end = np.cumsum(n_per)            # protein index where each file ends
def red(group_of_file):                # group_of_file: array len(files) -> int group ids
    g = np.repeat(group_of_file, n_per).astype(np.uint64)
    key = h ^ (g * np.uint64(0x9E3779B97F4A7C15))
    u = len(np.unique(key)); return u, 100 * (1 - u / tot)
nf = len(files); idx = np.arange(nf)
print(f'files {nf} proteins {tot:,}')
u = len(np.unique(h)); print(f'global (one table)                 unique {u:>12,}  redundant {100*(1-u/tot):5.1f}%')
for N in (10, 25, 50, 100, 250, 500, 1000, 2500):
    u, r = red(idx // N); print(f'sorted batches of {N:>4} genomes   unique {u:>12,}  redundant {r:5.1f}%  batches {-(-nf//N)}')
gen = {}; g_of = np.array([gen.setdefault(f[0].split('_')[0], len(gen)) for f in files])
u, r = red(g_of); print(f'by genus ({len(gen)} groups)           unique {u:>12,}  redundant {r:5.1f}%')
spd = {}; s_of = np.array([spd.setdefault('_'.join(f[0].split('_')[:2]), len(spd)) for f in files])
u, r = red(s_of); print(f'by species ({len(spd)} groups)        unique {u:>12,}  redundant {r:5.1f}%')
