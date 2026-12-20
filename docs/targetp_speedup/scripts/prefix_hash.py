#!/usr/bin/env python3
"""Hash the first 200 aa of every protein for a slice of input/pep files.
usage: prefix_hash.py <pep_dir> <outdir> <slice_index> <n_slices>
Writes <outdir>/slice_<i>.u64 (raw uint64 hashes) and slice_<i>.tsv (file, species, n_proteins)."""
import os, sys, gzip, hashlib, array
pep, out, i, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
names = sorted(e.name for e in os.scandir(pep) if e.name.endswith('.proteins.fa.gz'))
mine = names[i::n]
h = array.array('Q'); rows = []
missing = []
for fn in mine:
    if not os.path.exists(os.path.join(pep, fn)):
        missing.append(fn); continue
    cnt = 0; s = []
    def flush():
        global cnt
        if s:
            h.append(int.from_bytes(hashlib.blake2b(''.join(s)[:200].encode(), digest_size=8).digest(), 'little')); cnt += 1
    try:
        for l in gzip.open(os.path.join(pep, fn), 'rt'):
            if l[0] == '>':
                flush(); s = []
            else:
                s.append(l.strip())
        flush()
    except (OSError, EOFError) as e:
        missing.append(fn + ' (read error: %s)' % e); continue
    sp = '_'.join(fn.split('_')[:2])
    rows.append((fn, sp, cnt))
os.makedirs(out, exist_ok=True)
with open(f'{out}/slice_{i}.u64', 'wb') as f: h.tofile(f)
with open(f'{out}/slice_{i}.tsv', 'w') as f:
    for r in rows: f.write('\t'.join(map(str, r)) + '\n')
open(f'{out}/slice_{i}.missing','w').write('\n'.join(missing)+('\n' if missing else ''))
print(f'slice {i}: {len(missing)} missing/unreadable; {len(rows)} files, {len(h)} proteins')
