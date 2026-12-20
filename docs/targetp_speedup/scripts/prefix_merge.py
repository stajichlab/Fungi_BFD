#!/usr/bin/env python3
"""Merge prefix_hash slices: whole-collection and per-species redundancy of 200-aa N-terminal prefixes."""
import glob, os, sys, numpy as np, collections
H = sys.argv[1]
hs, sids, sp_ids, missing = [], [], {}, []
ngen = collections.Counter(); nprot = collections.Counter()
for i in range(24):
    h = np.fromfile(f'{H}/slice_{i}.u64', dtype=np.uint64)
    rows = [l.rstrip('\n').split('\t') for l in open(f'{H}/slice_{i}.tsv')]
    assert sum(int(r[2]) for r in rows) == len(h), i
    s = np.empty(len(h), dtype=np.uint32); p = 0
    for fn, sp, n in rows:
        n = int(n); sid = sp_ids.setdefault(sp, len(sp_ids)); s[p:p+n] = sid; p += n
        ngen[sp] += 1; nprot[sp] += n
    hs.append(h); sids.append(s)
    mp = f'{H}/slice_{i}.missing'
    if os.path.exists(mp): missing += [l.strip() for l in open(mp) if l.strip()]
h = np.concatenate(hs); s = np.concatenate(sids); del hs, sids
tot = len(h)
uq = len(np.unique(h))
# species-conditioned key: same prefix in two species counts twice
key = h ^ (s.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15))
uq_sp = len(np.unique(key))
print(f'files hashed: {sum(ngen.values())}  species groups: {len(ngen)}  missing/unreadable files: {len(missing)}')
print(f'proteins: {tot:,}')
print(f'unique 200-aa prefixes, whole collection: {uq:,}  -> {100*(1-uq/tot):.1f}% redundant')
print(f'unique within species groups (cache per species): {uq_sp:,}  -> {100*(1-uq_sp/tot):.1f}% redundant')
big = [(sp, ngen[sp], nprot[sp]) for sp in ngen if ngen[sp] >= 20]
print(f'species groups with >=20 genomes: {len(big)} holding {sum(b[2] for b in big):,} proteins ({100*sum(b[2] for b in big)/tot:.1f}%)')
print('largest groups (species, genomes, proteins):')
for sp, g, n in sorted(big, key=lambda x: -x[2])[:12]: print(f'  {sp}\t{g}\t{n:,}')
open(f'{H}/missing_all.txt', 'w').write('\n'.join(missing) + '\n')
