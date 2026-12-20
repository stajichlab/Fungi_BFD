#!/usr/bin/env python3
"""Compare store-mode TargetP output with existing direct-run results, per genome.
usage: pilot_compare.py <genomes.tsv> <new_outdir> <old_results_dir>
Pass = same ids in the same order, same call, same cleavage position/residues, |dprob| <= 2e-6, |d cleavage Pr| <= 2e-4."""
import gzip, hashlib, os, sys
gl, new, old = sys.argv[1:4]
def bucket(lt): return hashlib.sha1(lt.encode()).hexdigest()[:2]
def load(p):
    ids, rows = [], {}
    for l in gzip.open(p, 'rt'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); ids.append(f[0]); rows[f[0]] = f
    return ids, rows
tot = bad = 0; missing = []
for line in open(gl):
    name, lt, _ = line.rstrip('\n').split('\t')
    b = bucket(lt)
    pn = f"{new}/targetP/{b}/{lt}_summary.targetp2.gz"; po = f"{old}/{b}/{lt}_summary.targetp2.gz"
    if not os.path.exists(pn): missing.append(lt); continue
    ids_n, n = load(pn); ids_o, o = load(po)
    ok = ids_n == ids_o
    dcall = dcs = 0; mx = 0.0
    for k in ids_o:
        if k not in n: continue
        a, c = o[k], n[k]
        if a[1] != c[1]: dcall += 1
        ca, cc = (a[5] if len(a) > 5 else ''), (c[5] if len(c) > 5 else '')
        if ca != cc:
            # same text except the cleavage probability 'Pr: 0.dddd', which may differ by 2e-4 (last printed digit)
            import re
            ma, mc = re.match(r'(.*Pr: )([0-9.]+)$', ca), re.match(r'(.*Pr: )([0-9.]+)$', cc)
            if not (ma and mc and ma.group(1) == mc.group(1) and abs(float(ma.group(2)) - float(mc.group(2))) <= 2e-4):
                dcs += 1
        mx = max(mx, max(abs(float(a[i]) - float(c[i])) for i in (2, 3, 4)))
    tot += 1
    status = 'PASS' if ok and dcall == 0 and dcs == 0 and mx <= 2e-6 else 'FAIL'
    bad += status == 'FAIL'
    print(f"{status}\t{lt}\t{name}\trows={len(ids_o)}\tids_same_order={ok}\tcall_diff={dcall}\tcs_diff={dcs}\tmax_dprob={mx:.1e}")
print(f"compared={tot} fail={bad} not_written={len(missing)} {missing}")
sys.exit(1 if bad else 0)
