"""Rerun the fixed BFD de novo finder on every genome the two fixes can change.

Run with /usr/bin/python3.12. Usage: verify.py OUT_DIR N_CPUS
Phase 1 picks genomes from the stored tables: any end row with a strand-balanced unit that is
not palindromic, or any k-mer fallback end. Phase 2 reruns the fixed finder on them and, for each
k-mer fallback end, counts the bases covered by forward-strand and reverse-strand runs.
"""
import csv, gzip, importlib.util, io, os, re, sys, contextlib, collections
from multiprocessing import Pool

RUN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function"
V2 = f"{RUN}/results/genome_stats/telomeres_v2"
NEW_SRC = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_telomere_canonical/nextflow/bin/denovo_telomere_repeats.py"
spec = importlib.util.spec_from_file_location("new", NEW_SRC)
N = importlib.util.module_from_spec(spec); spec.loader.exec_module(N)
TMP = os.environ.get("SCRATCH") or os.environ.get("TMPDIR") or "/tmp"


def tag(species, strain):
    s = (strain or "").split(";")[0].replace(":", " "); s = s.strip("*").replace("*", "-")
    t = f"{species} {s}".replace("'", "").replace('"', "")
    return re.sub(r"[\s/#\[\]?{}]+", "_", t).strip("_")


def balanced(u):
    return sum(c in "GT" for c in u) == sum(c in "CA" for c in u) and N.rc(u) not in N._rotations(u)


def scan_bucket(b):
    """ASMIDs of one bucket that the fixes can change, with the reason."""
    out = []
    for f in os.listdir(f"{V2}/{b}"):
        if not f.endswith(".telomere_denovo_ends.tsv.gz"):
            continue
        with gzip.open(f"{V2}/{b}/{f}", "rt") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        bal = any(balanced(r["unit_canonical"]) for r in rows)
        km = any(r["method"] == "kmer_runs" for r in rows)
        if bal or km:
            out.append((f[: -len(".telomere_denovo_ends.tsv.gz")], b, bal, km))
    return out


def kmer_strand_cover(seq, kmin=4, kmax=12, tol=50, span=300, min_cover=0.3, min_copies=3, min_unit=4):
    """Copy of detect_kmer_runs that returns (canonical, covered, reverse covered, forward covered) of the best unit."""
    head = seq[:span + tol]
    best = None
    for k in range(kmin, kmax + 1):
        pat = re.compile(r"([ACGT]{%d})\1{%d,}" % (k, min_copies - 1))
        cover = collections.defaultdict(int); first = {}; rev = collections.defaultdict(int); fwd = collections.defaultdict(int)
        for m in pat.finditer(head):
            unit = N.primitive(m.group(1))
            if len(unit) < min_unit or len(set(unit)) < 2:
                continue
            cu = N.canonical(unit)
            lo, hi = m.start(), min(m.end(), span)
            if hi > lo:
                cover[cu] += hi - lo
                o = N.orientation(unit, cu)
                if o == "rev": rev[cu] += hi - lo
                elif o == "fwd": fwd[cu] += hi - lo
            first.setdefault(cu, m.start())
        for cu, c in cover.items():
            if first[cu] <= tol and (best is None or c > best[1]):
                best = (cu, c, rev[cu], fwd[cu])
    if best is None or best[1] / span < min_cover:
        return None
    return best


def rerun(job):
    asm, path = job
    e, s = f"{TMP}/{os.getpid()}.e.tsv", f"{TMP}/{os.getpid()}.s.tsv"
    try:
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            N.main([path, "--asmid", asm, "--ends-out", e, "--summary-out", s])
        srows = [l.rstrip("\n").split("\t") for l in open(s)][1:]
        erows = [l.rstrip("\n").split("\t") for l in open(e)][1:]
    except Exception as exc:  # report, do not hide
        return asm, None, None, [f"ERROR {type(exc).__name__}: {exc}"]
    kmer = []
    want = {(r[1], r[3]) for r in erows if r[12] == "kmer_runs"}
    if want:
        names = {n for n, _ in want}
        for name, seq in N.read_fasta(path):
            if name not in names:
                continue
            seq = seq.upper()
            for end, win in (("5prime", seq[:2000]), ("3prime", N.rc(seq[-2000:]))):
                if (name, end) in want:
                    b = kmer_strand_cover(win)
                    kmer.append([asm, name, end] + (list(b) if b else ["", 0, 0, 0]))
    return asm, srows, erows, kmer


if __name__ == "__main__":
    out, ncpu = sys.argv[1], int(sys.argv[2])
    os.makedirs(out, exist_ok=True)
    dna = set(os.listdir(f"{RUN}/input/dna"))
    paths = {}
    for r in csv.DictReader(open(f"{RUN}/samples.csv")):
        f = f"{tag(r.get('SPECIES', ''), r.get('STRAIN', ''))}.scaffolds.fa.gz"
        if f in dna:
            paths[r["ASMID"]] = f"{RUN}/input/dna/{f}"
    with Pool(ncpu) as pool:
        picked = [x for part in pool.map(scan_bucket, sorted(os.listdir(V2))) for x in part]
        with open(f"{out}/selected.tsv", "w") as fh:
            fh.write("asmid\tbucket\tbalanced_unit_end\tkmer_end\thas_fasta\n")
            for a, b, bal, km in sorted(picked):
                fh.write(f"{a}\t{b}\t{int(bal)}\t{int(km)}\t{int(a in paths)}\n")
        jobs = sorted((a, paths[a]) for a, *_ in picked if a in paths)
        print("selected", len(picked), "with fasta", len(jobs), flush=True)
        ns = ne = nk = nerr = 0
        with gzip.open(f"{out}/new_denovo_summary.tsv.gz", "wt") as fs, gzip.open(f"{out}/new_denovo_ends.tsv.gz", "wt") as fe, open(f"{out}/kmer_strand_cover.tsv", "w") as fk, open(f"{out}/errors.txt", "w") as ferr:
            fs.write("ASMID\tunit\tperiod\tn_ends\tn_ends_examined\tfrac_ends\tmedian_tract_len\tbg_windows\tbg_hits\tenrichment\tpolarity\tstrand_biased_ends\tstatus\n")
            fe.write("ASMID\tscaffold\tscaffold_len\tend\tunit_canonical\tunit_observed\tperiod\tstart\tend_coord\ttract_length\tpurity\tca_frac_100\tmethod\n")
            fk.write("asmid\tscaffold\tend\tunit_canonical\tcovered\treverse_covered\tforward_covered\n")
            for i, (asm, srows, erows, kmer) in enumerate(pool.imap_unordered(rerun, jobs, chunksize=4)):
                if srows is None:
                    nerr += 1; ferr.write(f"{asm}\t{kmer[0]}\n"); continue
                for r in srows: fs.write("\t".join(r) + "\n")
                for r in erows: fe.write("\t".join(r) + "\n")
                for r in kmer: fk.write("\t".join(map(str, r)) + "\n")
                ns += 1; ne += len(erows); nk += len(kmer)
                if i % 200 == 0: print("done", i, flush=True)
        print("genomes rerun", ns, "end rows", ne, "kmer ends", nk, "errors", nerr, flush=True)
