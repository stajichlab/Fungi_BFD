# TargetP with a persistent result store (BFD pipeline)

Status: implemented on branch `targetp-prefix-dedup`, tested on 27 genomes (23 written and compared, 4 forced incomplete) and 27 unit tests (2026-12-19).
Not yet run on the full collection. Measurements and the reasons for this design are in
`TARGETP_SPEEDUP.md`.

## 1. What it does

TargetP 2.0 reads only the first 200 residues of a protein, and 61.3% of those 200-residue prefixes
repeat across the BFD proteomes. The pipeline runs each distinct prefix once, keeps the result in a
store on disk, and writes every genome's `<locustag>_summary.targetp2.gz` from the store. The
per-genome output has the same format and file names as the old direct run, so `MERGE_TARGETP` is unchanged.

TargetP runs against an official TensorFlow 2.18.0 C library (`targetp_tflib_dir`) instead of the
bundled TensorFlow 1.7. Calls and cleavage sites are the same; probabilities agree to 1e-06.

A store holds results from one library build only. The store directory is
`params.targetp_store_dir`; for a new library, use a new directory.

## 2. Steps

```
proteins -> TARGETP_HASH (per slice of 500 genomes)
         -> TARGETP_PLAN  (one task, DuckDB)
         -> RUN_TARGETP_CHUNK (many tasks; TargetP + validation)
         -> TARGETP_COMMIT (one task at a time; writes the store)
         -> TARGETP_EXPAND (per slice; writes the genome files)
```

| Step | Input | Output | Notes |
|---|---|---|---|
| `TARGETP_HASH` | protein FASTAs of one slice | `map.tsv.gz` (locustag, order, protein id, key), `prefix.tsv.gz` (key, prefix), `genomes.tsv` (status, protein count, empty count), `empty.tsv` | key = blake2b-128 hex of the first 200 residues. `-` marks an empty sequence. An unreadable or empty file is reported, not fatal. A duplicate locustag stops the run. |
| `TARGETP_PLAN` | all `prefix.tsv.gz`, the store | `chunk_NNNNN.fa` (FASTA id = key), `plan.json` | Unique prefixes minus keys already in the store. A prefix goes to chunk `hash(key) mod n_chunks`, so chunk sizes are within about 3% of each other. |
| `RUN_TARGETP_CHUNK` | one chunk | `rows.parquet`, `prefix.parquet`, `lib.json` | Adds 15 canary sequences, runs TargetP, then validates (section 4). |
| `TARGETP_COMMIT` | all chunk results of this run | a new store part, `generation` | One writer at a time (section 5). |
| `TARGETP_EXPAND` | slice map and genome list, the store | `<locustag>_summary.targetp2.gz`, `expand.tsv` report | A genome is written only if every one of its keys is in the store. |

Genomes whose output file already exists are not hashed again. They are still emitted to the
channel, so a `collect()`-based merge sees all genomes.

## 3. Store layout

```
<targetp_store_dir>/
  manifest.json          library identity and prefix length; written once
  parts.json             list of parts; replaced atomically (temp file + rename)
  parts/part_NNNNNN.parquet      key, call, rest (the output columns after the id), part
  prefixes/part_NNNNNN.parquet   key, prefix  (kept so any result can be checked or recomputed)
  .lock
```

- Parts are never changed after they are written. Each commit adds one part.
- If a key is in more than one part, the lowest part number wins (`arg_min`). This does not happen in normal use.
- `manifest.json` holds: `tf_version`, sha256 of `libtensorflow.so`, sha256 of `libtensorflow_framework.so`, sha256 of the `targetp` binary, prefix length. A commit from a run with any other value is refused.
- A part file without an entry in `parts.json` (a writer died) is ignored and its name is reused by the next commit.

## 4. Checks inside each chunk task

`bin/targetp_validate.py` stops the task unless all of these hold:

1. The summary header says `TargetP-2.0` and `Non-Plant`.
2. The number and order of output ids equal the input FASTA.
3. The blake2b hash of each input sequence equals its FASTA id.
4. Each call is `noTP`, `SP` or `mTP`; the three probabilities sum to 1 (within 3e-6); the call is the most probable class (within 2e-6).
5. A cleavage text is present exactly when the call is not `noTP`, and has a known form (`CS pos: N-N. XXX-XX. Pr: 0.dddd` or `CS pos: ?. Probable protein fragment`).
6. The 15 canary sequences (`assets/targetp_canaries.fa`) give the stored golden values (`assets/targetp_canaries.tsv`) within 2e-6.

**Exception: `luTP`.** TargetP 2.0 can call `luTP` (thylakoid luminal peptide, a plant class) with `-org non-pl`.
It prints no `luTP` probability in that mode, so the "most probable class" check does not apply to these rows. The
cleavage text must have the form `CS pos luTP: N-N. XXX-XX. Pr: 0.dddd; CS pos cTP: N-N. Pr: 0.dddd`. The row is stored as printed.
In `targetP.parquet` it has `prediction = 'luTP'`, `probability = NULL` and cleavage positions 0. `cTP` was never seen in this mode and still
stops the task. Seen on 2026-12-22: 2 sequences in 3,268 finished chunks (about 98 M sequences); 1 row in 100.7 M rows of the older direct results.

The canaries detect a changed library or model. The golden values come from TF 2.18.0; the bundled TF 1.7
differs from them in one probability, by 1e-06.

## 5. Failure handling and locking

- **Locking.** `TARGETP_COMMIT` takes a POSIX lock (`fcntl.lockf`) on `<store>/.lock`.
  `flock` must not be used on `/bigdata`: in a test on 2026-12-19, three jobs on nodes r44, r45 and r47 all
  held an `flock` at once for the same 45 s. `lockf` and an exclusive-create lock file both gave correct
  mutual exclusion (`targetp_speedup/scripts/gpfs_flock_test.sh`, `gpfs_lockf_test.sh`). The OS releases a `lockf`
  lock when the process dies. `maxForks 1` also limits commits within one Nextflow run.
- **Idempotent commit.** Each part records the run id and a digest of its input files. A retried task with the same
  inputs adds nothing.
- **Failed chunk.** The chunk is ignored after its retries. The other chunks are committed. Genomes that need a prefix of the failed chunk are
  reported `incomplete` and no partial file is written. The next run recomputes only the missing prefixes.
  Tested: with one of 8 chunks forced to fail, 4 of 4 genomes were `incomplete`, and the rerun path needs only that chunk.
  (In a small test every genome shares prefixes with every chunk. In a full run a chunk holds 30,000 of about 98 million prefixes.)
- **Helper steps.** `targetp_prep`, `targetp_plan` and `targetp_commit` retry twice and then stop the run (`terminate`).
  They never ignore a failure, because that would drop genomes without a record.
- **Empty sequences.** TargetP exits with an error on an empty sequence. These are skipped, not computed.
  They are listed per genome in `targetP_store_reports/<slice>.empty.tsv` (locustag, protein id). The genome file has no row for them.
- **Genome reports.** `<slice>.expand.tsv` has one row per genome: `written`, `incomplete`, or `no_output_<reason>`
  (`no_proteins`, `unreadable`, `all_empty`). `<slice>.genomes.tsv` has protein and empty counts.
- **Resume.** The PLAN task depends on a hash of `parts.json` read when the workflow starts. A crash before COMMIT
  leaves the store unchanged, so a `-resume` reuses the chunk results. A crash after COMMIT changes the hash, so PLAN runs again, finds little or
  nothing to compute, and EXPAND completes the genomes.

## 6. Parameters (`conf/profile_BFD.config`)

| Parameter | Default | Meaning |
|---|---|---|
| `run_targetp` | `false` in the profile; `true` in `params_full_nomerge.yaml` | TargetP is off by default because DeepLoc is the default. |
| `targetp_mode` | `store` | `direct` runs `targetp` per genome as before. |
| `targetp_store_dir` | `.../Fungi_BFD_runs/targetp_store` | One directory per library build. |
| `targetp_tflib_dir` | `/bigdata/stajichlab/shared/lib/libtensorflow/2.18.0/lib` | Empty string = bundled library. |
| `targetp_python` | `/usr/bin/python3.12` | Needs `duckdb` and `pyarrow`. |
| `targetp_prefix_len` | 200 | Do not change. |
| `targetp_chunk_size` | 30000 | Unique prefixes per chunk task. |
| `targetp_hash_slice` | 500 | Genomes per hash and expand task. |
| `targetp_cli_batch` | 50 | `targetp -batch`; no effect on speed. |

Resources: `targetp` 8 CPUs, 6 GB, 4 h (retried up to 12 h after a time-limit kill), queue `preempt`;
`targetp_prep` 2 CPUs, 12 GB, 2 h, `short`; `targetp_plan` 16 CPUs, 96 GB, 12 h, `epyc`;
`targetp_commit` 4 CPUs, 48 GB, 4 h, `epyc`.

## 7. Launch procedure for the full collection

1. Old results: moved on 2026-12-19 to `results/function/results_oldtargetp` (9,858 files, bundled library). They are not part of the new store.
2. Confirm `targetp_store_dir` is empty or absent, and `targetp_tflib_dir` points to the library you want.
3. Launch with `params_full_nomerge.yaml` (`run_targetp: true`). Results go to `results/function/targetP/`.
4. After the run, read `results/function/targetP_store_reports/*.expand.tsv`. Every genome should be `written`. Run again to finish `incomplete` genomes. A genome with a status `no_output_*` has no output by design: check `genomes.tsv`.
5. Audit (recommended each wave):
   - Run `targetp` directly (`targetp_mode=direct`, same library) on 20 random genomes and compare with the store output. Calls and cleavage sites must be equal; probabilities within 2e-6.
   - Recompute a random 0.1% of store keys from `prefixes/` and compare with `parts/`.
   - `pigz -t` all new `*_summary.targetp2.gz` files. `publishDir` copies are not atomic; a killed Nextflow head can leave a truncated file that is then treated as done.
6. Node types. `abu_dhabi` nodes run 6,000-prefix chunks at about 3.5 proteins/s; Genoa nodes at about 17 proteins/s.
   The `targetp` label therefore sets `--constraint=milan|genoa|rome|cascade|broadwell`, which keeps abu_dhabi nodes out
   (Slurm cannot exclude a feature, so the allowed families are listed). Broadwell nodes were not timed with TF 2.18.0; with the bundled library they ran
   at 1.8 proteins/s, so remove `broadwell` from the list if chunks there are too slow. The helper steps (hash, plan, commit, expand) have no constraint; they ran correctly on abu_dhabi nodes.

## 8. Tests

`tests/test_targetp_store.py` (27 tests, 20 s; `cd nextflow && /usr/bin/python3.12 -m unittest tests/test_targetp_store.py`)
uses a fake TargetP and covers: empty sequence, zero-protein genome, unreadable file, duplicate locustag, prefix longer than 200,
store subtraction and chunk balance, rejection of wrong rows (missing, swapped, bad probabilities, wrong call, canary drift, header-only output),
library pinning (including the framework library), mixed libraries in one run, duplicate keys, leftover temp files, an orphan part file,
two writers at once (processes on one node), commit retry, incomplete genome, fragment cleavage text.

Pilot runs (Nextflow, Slurm `short`, real TargetP with TF 2.18.0), compared with the old direct results
(`results/function/results_oldtargetp`):

| Run | Genomes | Unique prefixes | Found in store | Computed | Result |
|---|---|---|---|---|---|
| 1 | 17 | 83,474 | 0 | 83,474 (14 chunks) | 17 written, all match |
| 2 | 3 (*Fusarium*) | 37,235 | 3 | 37,232 (7 chunks) | 3 written, all match |
| 3 | 3 (*S. cerevisiae*) | 8,626 | 6,999 (81%) | 1,627 (1 chunk) | 3 written, all match |
| 4 | 4 (mixed), chunk 1 of 8 forced to fail | 47,168 | 36 | 41,240 committed | 0 written, 4 `incomplete`, as designed |

"Match" means: same ids in the same order, same call, same cleavage position and residues, probabilities within 2e-6,
cleavage probability text within 0.0002. Runs 3 and 4 ran at the same time.

Not tested:
- A full-collection run: time, memory and part count of PLAN, COMMIT and EXPAND at about 98 million prefixes. PLAN, COMMIT and EXPAND were each tested at 1/10 scale only (section 9).
- Two Nextflow runs committing at the same moment on different nodes. The lock was tested alone on three nodes; the pilot commits ran on one node.
- A `kill -9` of a commit task. A writer that dies after writing a part and before replacing `parts.json` is simulated in the unit tests only.
- EXPAND against a store of full size. Each slice scans the whole store (no pruning by key); the 1/10-scale figures are in section 9.

## 9. Known limits

- A slice id is a hash of the genomes in the slice. After a partial run, genomes with a finished file leave the list, so later slices shift and their hash tasks run again on `-resume`. The result is correct; it costs hash time (2 to 5 minutes per 1,000 genomes).
- One bad sequence that TargetP drops or rejects makes the whole chunk fail validation. It then fails three times and the genomes that need it stay incomplete. None occurred in the 27 test genomes.
- PLAN at 1/10 scale (job 33358932, `scale/plan_scale.sh` in the pilot directory): 10,000,000 synthetic distinct prefixes (200 characters, 20 slice files, 5% repeated across slices), 4 threads, memory limit 7 GB. It finished in 100 s on an abu_dhabi node with a peak of 6.6 GB (the limit was reached, so DuckDB spilled to disk) and wrote 334 chunks. It counted exactly 10,000,000 unique prefixes. Full scale (about 98 million) is 10 times larger; the 96 GB request (67 GB DuckDB limit) is an extrapolation, not a measurement. The synthetic prefixes use hexadecimal characters, not amino acids.
- COMMIT and EXPAND at 1/10 scale (job 33361640, `scale/commit_expand_scale.sh` in the pilot directory; script in `targetp_speedup/scripts/`, log in `targetp_speedup/measurements/`): one Genoa node (r44), synthetic data, store on `/bigdata`, code from `origin/main`. One run each.

  | Step | Size | Time | Peak memory | Result |
  |---|---|---|---|---|
  | COMMIT, store A | 2.5 M rows (5 chunks) | 4.6 s | 1.8 GB | 1 part, 305 MB |
  | COMMIT, store B | 10 M rows (20 chunks), one commit, DuckDB limit 3 GB | 16.3 s | 3.9 GB | 1 part, 1.4 GB |
  | EXPAND against B | one slice: 500 genomes, 5.2 M proteins, limit 8 GB | 20.4 s | 2.7 GB | 500 of 500 written |
  | EXPAND against A | same slice | 8.9 s | 1.9 GB | 500 of 500 `incomplete` (A lacks most of the slice's keys, as planned) |

  COMMIT peak memory was 30% above the DuckDB limit. With the limit at 70% of the label, the label needs about 1.3 x 0.7 = 0.9 of its value at 98 M rows if memory grows in proportion to rows (not measured). The label was raised from 32 GB to 48 GB for this reason.
  EXPAND took 2.3 times longer against a store 4.6 times larger. If this holds, a slice takes roughly 2 to 3 minutes against a 98 M-row store (about 14 GB). EXPAND memory depends on the slice, not on the store. Caveats: synthetic data with repetitive result text (it compresses better than real results); the store had just been written, so the file cache was probably warm; one run each.
- The 12 GB `targetp_prep` size is an estimate, not a measurement at full scale.
- The `targetp_store` directory can grow by one part per run. Each part is small compared with the whole; there is no compaction step.
- `publishDir` copying is not atomic (see audit step above).
