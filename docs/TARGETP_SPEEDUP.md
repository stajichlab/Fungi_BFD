# TargetP 2.0: runtime measurements and speed-up

Raw measurement files (CPU tables, timing logs, pilot traces, lock test, scale test) are in `targetp_speedup/measurements/`.
Status: measurements done 2026-12-19 on UCR HPCC. The pipeline design that uses them is in
`TARGETP_STORE_PIPELINE.md`. Reproduction scripts and raw result tables are in
`targetp_speedup/` (the scripts contain absolute paths of the run that produced them; edit before reuse).

## 1. Summary

| Finding | Evidence |
|---|---|
| TargetP 2.0 reads only the first 200 residues of each protein. | 3,000/3,000 proteins gave identical output after truncation to 200 aa (section 4). |
| 61.3% of the 200-aa prefixes in the BFD proteomes are repeats. | 253,877,499 proteins, 98,206,597 distinct prefixes (section 5). |
| Replacing the bundled TensorFlow 1.7 library with an official TensorFlow 2.18.0 C library makes TargetP faster. | 2.7x to 6.5x in 600-protein tests on three CPU types; 3.0x on one full proteome (section 3). |
| The new library gives the same calls and cleavage sites. | 0 call differences and 0 cleavage-site differences on 12,794 proteins; probabilities differ by at most 1e-06 (section 3.3). |
| Batch size, input truncation and thread count do not give a useful speed-up on the bundled library. | section 6. |
| DeepLoc does not replace TargetP. | Cleavage sites and the SP/mTP/noTP probabilities exist only in TargetP (section 7). |

Estimated combined effect of the library swap and the prefix store, in 8-CPU task-hours:

| Case | Proteins to run | Rate | Task-hours |
|---|---|---|---|
| Before: bundled library, every protein | 253,877,499 | about 3.07/s (derived from the old estimate of about 23,000 h) | about 23,000 |
| After: TF 2.18.0, distinct prefixes only | 98,206,597 | 10.3/s | about 2,650 |

The ratio is about 9x. The 10.3 proteins/s figure comes from one 8-CPU TF 2.18.0 run on one busy Milan node. The
3.07 proteins/s figure for the bundled library is not a separate measurement: it is the rate that reproduces the
earlier 23,000-hour estimate, and it is consistent with the measured 3.0x library speed-up on Milan. Rates measured later range
from 3.5 proteins/s (abu_dhabi nodes) to 17 proteins/s (Genoa nodes) with TF 2.18.0, so the real figure depends on which nodes run the tasks.

## 2. Method and limits

- TargetP 2.0 (`module load targetp`), `-org non-pl -format short -batch 50`.
- Test proteome: FF5840CF (*Aaosphaeria arxii* CBS 175.79), 12,794 proteins; existing pipeline output for it is under `results/function/results_oldtargetp/8b/` (moved from `results/function/targetP/` on 2026-12-19).
- Timings are wall-clock seconds of one TargetP process. Nodes were shared. Where a node was busy, the table says so. Each figure comes from one run unless "repeat" is shown.
- Every number is a measurement, not a prediction, unless the text says "estimate".

## 3. Library swap

### 3.1 Why a swap is possible

TargetP 2.0 is a compiled program that loads `libtensorflow.so` (RUNPATH `$ORIGIN/../lib`).
The bundled library is TensorFlow 1.7.0 (2018). The program accepts a newer TensorFlow C
library placed first on `LD_LIBRARY_PATH`. The installed TargetP package is not changed.

Libraries used (official Google CPU builds, Apache 2.0):
`libtensorflow-cpu-linux-x86_64` 1.15.0 and 2.18.0. The 2.18.0 build is installed read-only at
`/bigdata/stajichlab/shared/lib/libtensorflow/2.18.0/` (tarball sha256
`605bfcb370c7e7ec981eabada880f60784e3de018395be95c95c3e5592c3d9a2`; `libtensorflow.so.2.18.0`
sha256 `3df4d0a3d923a818df750eb29751e5bea4f04b6373fea5b037a33ca61ebdf709`).

### 3.2 Speed

600-protein tests (`scripts/tf_swap.sh`), 8 CPUs:

| CPU | bundled TF 1.7 | TF 1.15.0 | TF 2.18.0 | speed-up (2.18.0) |
|---|---|---|---|---|
| Intel Cascade Lake | 304 s (repeat 298 s) | 53.4 s | 47.1 s | 6.5x |
| AMD Genoa | 156.9 s and 125.8 s (two runs) | 59.3 s | 47.3 s | 2.7x to 3.3x |

Full proteome, 12,794 proteins, 8 CPUs, AMD EPYC 7713 (Milan), same node r39, run one after
the other in one job (`scripts/full_ab.sh`):

| library | wall time |
|---|---|
| bundled TF 1.7 | 3,762.7 s |
| TF 2.18.0 | 1,251.3 s |

This is 3.0x. The node was busy (load 205 to 414 on a 128-thread node), so both times are
inflated; the ratio is the useful figure. An earlier run on the same CPU type, with another job
on the node, gave 1,240 s (2.18.0) and 1,199 s (1.15.0).

Peak memory with 2.18.0: 2.7 GB for 8 threads on the full proteome. In the store pipeline, chunk tasks of about 6,000 prefixes used 1.0 to 1.3 GB.

### 3.3 Equivalence

Full proteome (12,794 proteins) against the output of the production pipeline (bundled library):

| library | call differences | cleavage-site differences | proteins with any probability difference | largest probability difference |
|---|---|---|---|---|
| 2.18.0 | 0 | 0 | 352 | 1e-06 |
| 1.15.0 | 0 | 1 | 265 | 1e-06 |

A 1e-06 difference is a change in the last printed digit. The same-node A/B run (3.2) gave the
same result for 2.18.0: 0 call differences, 0 cleavage-site differences, 352 proteins with a
last-digit difference, no difference above 1.5e-06.

TargetP's own result does not depend on thread count or packing: 1-thread, 8-thread and 8x1-core
runs agree to 1e-06 for both libraries. (An earlier "MISMATCH" report in these tests was last-digit rounding.)

Store pipeline against existing pipeline output, 20 genomes (pilot, `TARGETP_STORE_PIPELINE.md`
section 9): ids and order identical, 0 call differences, 0 cleavage-position or cleavage-residue
differences, probabilities within 1e-06. The cleavage probability printed in the text
(`Pr: 0.dddd`) differs by 0.0001 in 12 of 178,416 rows, which is the same last-digit rounding.

Use the wording "same calls and cleavage sites, probabilities equal to within 1e-06". Do not write
"byte-identical": the header line contains a timestamp, and about 3% of rows (352 of 12,794 in the full-proteome test) differ in the last printed digit of a probability.

### 3.4 Licence note

The TargetP academic licence (`targetp-2.0_license.txt`) forbids modifying the software,
creating derivative works, and decompiling, disassembling or reverse engineering it. This work
changes none of the TargetP files. It selects, through the standard `LD_LIBRARY_PATH` mechanism,
which official TensorFlow library the unmodified program loads. The project lead judged this
acceptable. Confirm with the institution's licensing office before publication, and state the
swap in the Methods section.

Suggested Methods sentence: "TargetP 2.0 was run unmodified against the official TensorFlow 2.18.0
C library (Apache 2.0) instead of the bundled TensorFlow 1.7.0 library; on 12,794 proteins this
gave the same predictions and cleavage sites, with class probabilities identical to within 1e-06."

## 4. TargetP uses only the first 200 residues

Input truncated to 200 residues gave identical output to the full-length input for 3,000 of 3,000
proteins. A 199-residue prefix changes the last digit of some probabilities; a 201-residue prefix
equals the 200-residue result. The store therefore keys results by the first 200 residues.

## 5. Redundancy of 200-residue prefixes

Source: `scripts/prefix_hash.py`, `prefix_merge.py`, `batch_redundancy.py`. 24,354 proteomes were
readable; 40 files in `input/pep` were missing or unreadable and were skipped.

| Grouping of genomes | distinct prefixes | repeated |
|---|---|---|
| all genomes together | 98,206,597 of 253,877,499 | 61.3% |
| by genus (1,785 groups) | 99,823,111 | 60.7% |
| by species (6,483 groups) | 110,619,926 | 56.4% |
| sorted batches of 2,500 genomes | 100,658,612 | 60.4% |
| sorted batches of 500 genomes | 103,341,707 | 59.3% |
| sorted batches of 100 genomes | 109,676,331 | 56.8% |
| sorted batches of 25 genomes | 122,213,386 | 51.9% |
| sorted batches of 10 genomes | 138,613,001 | 45.4% |
| within one genome | | about 1.5% |

A cache per batch of genomes would lose most of the gain on a first run; a global store keeps it.
142 species with 20 or more genomes hold 52% of the proteins (largest: *Saccharomyces cerevisiae* 1,327
genomes, *Candidozyma auris* 1,255, *Fusarium oxysporum* 858).

## 6. Things that did not help

| Test | Result |
|---|---|
| `-batch` 50, 200, 1000 | no change in speed |
| truncating input to 200 aa | same output, no speed-up by itself |
| start-up cost | about 11 s per run; matters only for small inputs |
| threads, bundled library | one TargetP process uses about 6.9 of 8 cores; scaling beyond 4 threads is poor on AMD |
| `OMP_WAIT_POLICY=PASSIVE` | Milan, 600 proteins, bundled library: 133 s and 120 s (two default runs) against 111 s; Genoa: 95 s against 94 s. The Milan gain is close to run-to-run noise. |
| GPU TensorFlow build | not tested |

## 7. CPU types (600 proteins with the bundled library; 1,200 with TF 2.18.0)

Proteins per second, 8 CPUs, one run each (`targetp_speedup/measurements/cpu_compare_*`):

| CPU | bundled, 8 threads | bundled, 8x1 packed | TF 2.18.0, 8 threads | TF 2.18.0, 4 threads | TF 2.18.0, 8x1 packed |
|---|---|---|---|---|---|
| AMD Opteron 6376 (abu_dhabi) | 2.28 | not run | not run | not run | not run |
| Intel Xeon E5-2683 v4 (Broadwell) | 1.79 | not run | not run | not run | not run |
| Intel Xeon Gold 6240R (Cascade Lake) | 2.41 | not run | not run | not run | not run |
| Intel Xeon Gold 5220R (Cascade Lake) | not run | not run | 9.31 | 8.16 | 12.97 |
| AMD EPYC 7502 (Rome) | 3.20 | 3.54 | not run | not run | not run |
| AMD EPYC 7713 (Milan) | 4.50 | 6.18 | 12.90 | 10.95 | 15.73 |
| AMD EPYC 9634 (Genoa) | 6.31 | 7.10 | 16.15 | 13.47 | 30.64 |

Eight packed single-core processes were faster than one 8-thread process in every case that was
tested (22% on Milan, 40% on Cascade Lake, 90% on Genoa with 2.18.0). The abu_dhabi, Broadwell and
Cascade Lake bundled-library jobs were cancelled before all rows finished. In the store pilot, 6,000-prefix chunks
took 28 to 34 minutes on abu_dhabi nodes (about 3.5 proteins/s) and 5 to 8 minutes on Genoa nodes
(about 17 proteins/s). The `targetp` label excludes abu_dhabi nodes through a Slurm constraint; see `TARGETP_STORE_PIPELINE.md`, section 7.

## 8. TargetP and DeepLoc

On 9,858 genomes (100.7 million proteins) with both tools:

- DeepLoc agrees with 81.4% of TargetP signal-peptide calls and 88.9% of mitochondrial-transit-peptide calls.
- DeepLoc calls about twice as many signal peptides (18.6 million against 9.5 million).
- 13.46 million cleavage-site positions exist only in TargetP; DeepLoc has no cleavage-site column.

There is no ground truth in this comparison, so it does not show which tool is more accurate.
The pipeline keeps `run_targetp: false` by default in `profile_BFD.config` and uses DeepLoc; set
`run_targetp: true` to produce TargetP.

## 9. Setting the library link as the default

1. Install an official libtensorflow once, read-only, in a versioned directory
   (`/bigdata/stajichlab/shared/lib/libtensorflow/<version>/`). Never replace files in it; add a new version directory.
2. Set `params.targetp_tflib_dir` (default in `conf/profile_BFD.config`). Empty string means "use the bundled library".
3. `tflibSetup()` in `modules/BFD/TARGETP_STORE/main.nf` runs after `module load targetp`. It puts the directory first
   on `LD_LIBRARY_PATH`, resolves the library with `ldd`, and stops the task if TargetP would load any other file.
   Both the direct (`RUN_TARGETP`) and the store (`RUN_TARGETP_CHUNK`) processes use it.
4. A result store is pinned to one library. Its `manifest.json` holds the sha256 of `libtensorflow.so` and of the
   `targetp` binary. A run with another library is refused. To change the library, start a new store.

Check by hand:

```bash
module load targetp
export LD_LIBRARY_PATH=/bigdata/stajichlab/shared/lib/libtensorflow/2.18.0/lib:$LD_LIBRARY_PATH
ldd $(command -v targetp) | grep tensorflow     # must show the path above
```

## 10. Open items

- The 9x estimate (section 1) needs a measured full-scale run.
- abu_dhabi nodes work with TF 2.18.0 (the pilot ran on them) but are about 5x slower than Genoa, so the pipeline excludes them. Broadwell nodes are allowed but not timed with TF 2.18.0.
- Packed single-core processes (section 7) are not used by the pipeline yet.
- Not tested: GPU TensorFlow build; a distilled or re-implemented model; direct loading of the TargetP model files. The last two raise licence questions.
