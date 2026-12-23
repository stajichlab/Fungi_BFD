#!/usr/bin/env python3
"""TargetP store, step 3b: validate one chunk's TargetP output and turn it into parquet.

Run inside the chunk task, right after `targetp`. It exits non-zero on the first failed
check, so a bad chunk never reaches the store. Checks:
  * header says TargetP-2.0 and Organism: Non-Plant
  * one result row per FASTA record, same ids in the same order
  * every FASTA id equals the blake2b-128 of its sequence (the id is the store key)
  * each row: 5-6 tab fields, probabilities in [0,1] summing to 1 (+-3e-6), the call is the
    most probable class, a cleavage-site text exists exactly when the call is not noTP, and
    the text has a known form
  * luTP rows are the one exception. TargetP 2.0 can call luTP (thylakoid luminal peptide, a plant
    class) with -org non-pl, but it prints no luTP probability in that mode. So the call is not
    compared with the three probabilities; the cleavage text must have the luTP form. The row is
    kept as printed.
  * canary records (ids canary_*) reproduce stored golden results: same call and cleavage
    text, probabilities within 2e-6. They catch a wrong library, wrong -org or a bad node.
Canary rows are not written to the output.

Output: <out>.rows.parquet (key, call, rest), <out>.prefix.parquet (key, prefix),
        <out>.lib.json (library and binary identity for the store manifest).
`rest` is the text after the id exactly as TargetP printed it.
"""
import argparse
import glob
import os
import ctypes
import hashlib
import json
import re
import sys

import pyarrow as pa
import pyarrow.parquet as pq

CS_RE = re.compile(r"^CS pos: (\d+-\d+\. \S+\. Pr: [0-9.]+|\?\. Probable protein fragment.*)$")
CS_LUTP_RE = re.compile(r"^CS pos luTP: \d+-\d+\. \S+\. Pr: [0-9.]+; CS pos cTP: \d+-\d+\. Pr: [0-9.]+$")
CALLS = ("noTP", "SP", "mTP")          # the classes with a probability column in non-plant mode


def fail(msg):
    sys.exit(f"[VALIDATE FAILED] {msg}")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def read_fasta(path):
    out, pid, parts = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if pid is not None:
                out.append((pid, "".join(parts)))
            pid, parts = line[1:].strip().split()[0], []
        else:
            parts.append(line.strip())
    if pid is not None:
        out.append((pid, "".join(parts)))
    return out


def check_row(rid, f):
    if len(f) not in (5, 6):
        fail(f"{rid}: {len(f)} fields")
    call = f[1]
    if call not in CALLS and call != "luTP":
        fail(f"{rid}: unknown call {call!r}")
    try:
        p = [float(x) for x in f[2:5]]
    except ValueError:
        fail(f"{rid}: non-numeric probability")
    if any(x < 0 or x > 1 for x in p) or abs(sum(p) - 1) > 3e-6:
        fail(f"{rid}: probabilities {p} do not sum to 1")
    if call in CALLS and p[CALLS.index(call)] < max(p) - 2e-6:
        fail(f"{rid}: call {call} is not the most probable class {p}")
    cs = f[5] if len(f) == 6 else ""
    if (cs != "") != (call != "noTP"):
        fail(f"{rid}: cleavage text {'missing' if call != 'noTP' else 'present'} for call {call}")
    if cs and not (CS_LUTP_RE if call == "luTP" else CS_RE).match(cs):
        fail(f"{rid}: unknown cleavage text {cs!r}")
    return call, p, cs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="chunk FASTA as given to targetp (canaries included)")
    ap.add_argument("--summary", required=True, help="targetp *_summary.targetp2 (plain text)")
    ap.add_argument("--canaries", required=True, help="golden TSV: id call noTP SP mTP cs")
    ap.add_argument("--lib", default=None, help="libtensorflow.so that targetp loaded")
    ap.add_argument("--targetp-bin", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    recs = read_fasta(a.fasta)
    lines = open(a.summary).read().split("\n")
    hdr = [l for l in lines if l.startswith("#")]
    rows = [l for l in lines if l and not l.startswith("#")]
    if not hdr or "TargetP-2.0" not in hdr[0] or "Non-Plant" not in hdr[0]:
        fail(f"unexpected header {hdr[:1]}")
    if len(rows) != len(recs):
        fail(f"{len(rows)} result rows for {len(recs)} sequences")

    golden = {}
    for l in open(a.canaries):
        if l.strip() and not l.startswith("#"):
            x = l.rstrip("\n").split("\t")
            golden[x[0]] = x
    seen_canary = set()
    keys, calls, rests, pk, pp = [], [], [], [], []
    for (pid, seq), row in zip(recs, rows):
        f = row.split("\t")
        if f[0] != pid:
            fail(f"row id {f[0]!r} does not match FASTA id {pid!r} (order or content changed)")
        call, p, cs = check_row(pid, f)
        if pid.startswith("canary_"):
            g = golden.get(pid)
            if g is None:
                fail(f"canary {pid} has no golden row")
            gp = [float(x) for x in g[2:5]]
            if call != g[1] or cs != (g[5] if len(g) > 5 else "") or \
                    any(abs(x - y) > 2e-6 for x, y in zip(p, gp)):
                fail(f"canary {pid} differs from golden: got {f[1:]} want {g[1:]}")
            seen_canary.add(pid)
            continue
        if hashlib.blake2b(seq.encode(), digest_size=16).hexdigest() != pid:
            fail(f"FASTA id {pid} is not the hash of its sequence")
        keys.append(pid)
        calls.append(call)
        rests.append(row.split("\t", 1)[1])
        pk.append(pid)
        pp.append(seq)
    if seen_canary != set(golden):
        fail(f"canaries seen {sorted(seen_canary)} but expected {sorted(golden)}")

    pq.write_table(pa.table({"key": keys, "call": calls, "rest": rests}), f"{a.out}.rows.parquet", compression="zstd")
    pq.write_table(pa.table({"key": pk, "prefix": pp}), f"{a.out}.prefix.parquet", compression="zstd")

    info = {"rows": len(keys), "canaries": len(seen_canary), "header": hdr[0]}
    if a.lib:
        info["libtensorflow_path"] = a.lib
        info["libtensorflow_sha256"] = sha256(a.lib)
        # TF 2.x keeps most kernels in libtensorflow_framework: pin it as well (next to the main library)
        fw = sorted(glob.glob(os.path.join(os.path.dirname(a.lib), "libtensorflow_framework.so*")))
        info["libtensorflow_framework_sha256"] = sha256(os.path.realpath(fw[0])) if fw else "none"
        try:
            tf = ctypes.CDLL(a.lib)
            tf.TF_Version.restype = ctypes.c_char_p
            info["tf_version"] = tf.TF_Version().decode()
        except OSError as e:
            info["tf_version"] = f"unknown ({e})"
    if a.targetp_bin:
        info["targetp_sha256"] = sha256(a.targetp_bin)
    json.dump(info, open(f"{a.out}.lib.json", "w"), indent=1)
    print(json.dumps(info), file=sys.stderr)
    if "luTP" in calls:
        print(f"[WARN] {calls.count('luTP')} luTP call(s) in non-plant mode, kept as printed: "
              f"{[k for k, c in zip(keys, calls) if c == 'luTP'][:5]}", file=sys.stderr)


if __name__ == "__main__":
    main()
