# eggNOG-mapper: species cache, scratch DB, batching

`RUN_EGGNOG` (modules/BFD/EGGNOG/main.nf) takes a batch of genomes per task and uses two
speedups. Both can be turned off. Measurements are from 2026-12-20; the benchmark scripts
and logs are in `Fungi_BFD_runs/BFD_function_full/eggnog_bench/`.
The validation, the projected gain, the weaknesses and the run book are in
`EGGNOG_SPEEDUP.md`.

## What a task does

1. `eggnog_cache.py plan` hashes every protein (sha256 of the upper-case sequence, trailing
   `*` removed) and looks each hash up in the cache of that genome's species. Sequences that
   are not cached go to `plan/misses.faa`, pooled over the batch and deduplicated.
2. If there are misses, the task copies `eggnog.db` and the diamond DB to node-local
   `$SCRATCH` (70-87 s) and runs `emapper.py` on the misses only. With no misses, the copy and
   emapper are skipped.
3. `eggnog_cache.py assemble` writes one `<bucket>/<locustag>.emapper.annotations.gz` per
   genome (same columns and path as before) and one delta file per species with the new rows.

## Cache layout

    <eggnog_cache_dir>/<species>/<eggnog_cache_version>_<hash of emapper args + image>/
        snapshot.sqlite     read-only; rows are zlib-compressed with a per-cache dictionary
        deltas/*.tsv.gz     one file per task and species, written by an atomic rename
        merged/*.tsv.gz     deltas already merged into the snapshot

Tasks read the snapshot (copied to the task work dir first) and all deltas. They never write
the snapshot, so there is no locking on shared storage. After a run, merge the deltas:

    python3 nextflow/bin/eggnog_cache.py compact --cache-dir <dir> --all
    python3 nextflow/bin/eggnog_cache.py stats   --cache-dir <dir>

Seed every species from the emapper output that already exists, from the run directory (the
one with `samples.csv`, `input/` and `results/`). Run `--dry-run` first. The script writes
only a new directory, `results/function/eggnog_cache`, and never changes existing outputs:

    python3 nextflow/bin/eggnog_cache_seed_all.py --dry-run --jobs 2 --report seed_report.tsv
    python3 nextflow/bin/eggnog_cache_seed_all.py --jobs 4 --report seed_report.tsv

A genome is skipped, and listed in the report with a reason, when its annotation file names a
protein that is not in the current proteome (`stale_ids`), has no rows, has a row without 21
columns, annotates under `--min-annotated-frac` (default 0.10) of the proteins, or has no
proteome. Defaults for the tag and emapper arguments equal the module's; a test compares them
with `conf/profile_BFD.config`. The check cannot prove that an annotation file is complete: a
protein with no row in a passing file is stored as "no hit".

Dry run on BFD_function_full, 2026-12-21 (reads 10,629 annotation files and proteomes,
1,008 s with 2 workers): all 10,629 genomes passed; 3,932 species (3,011 with one genome, 123
with 10 or more); 111,259,042 proteins, 61,192,038 unique within their species (8,462,011 no
hit); 1,779 repeat sequences had a row different from the first one seen (first kept).
Annotated share per genome: median 0.93, 5th percentile 0.74, minimum 0.25.

For one species, or for an annotation file set that is not in the standard layout, use the
lower-level command (use only complete outputs: a protein with no row is stored as "no hit"):

    python3 nextflow/bin/eggnog_cache.py seed --cache-dir <dir> \
        --tag <eggnog_cache_version> --args "<same text as the module, see below>" \
        --pairs pairs.tsv --compact          # pairs.tsv: LOCUSTAG, SPECIES, PROTEINS, ANNOTATIONS

`--args` must equal the module's `hashText`:
`--itype proteins -m diamond --no_file_comments <eggnog_extra_args> sif=<eggnog_sif>`.
Another text gives another cache directory, so the cache is not found, never wrongly reused.

## Parameters (conf/profile_BFD.config)

| parameter | default | meaning |
|---|---|---|
| `eggnog_batch_size` | 10 | genomes per task, sorted by species. Not tuned on a full run. |
| `eggnog_use_cache` | true | read and write the species cache |
| `eggnog_cache_dir` | `""` | empty means `<outdir>/eggnog_cache` |
| `eggnog_cache_version` | `emapper-2.1.15` | change when emapper or its arguments change. The resolved DB directory name (for example `5.0.2`) is added to the cache path by the module, so a repointed `LATEST` link starts a new cache |
| `eggnog_scratch_db` | true | copy the DB to `$SCRATCH`; falls back to the shared copy if space is short |
| `eggnog_scratch_min_seqs` | 3000 | copy the DB only if at least this many unique sequences go to emapper (estimate, not tuned) |
| `eggnog_compact` | true | run `COMPACT_EGGNOG` after the last task to merge new rows into the snapshots |
| `eggnog_extra_args` | `""` | extra `emapper.py` arguments (part of the cache key) |

## Measured

- Repeat rate, sequences already seen in earlier genomes of the same species (random order):
  A. fumigatus 88.4% (60 genomes), S. cerevisiae 63.2%, F. oxysporum 54.7%. Random genomes
  across all species: 13.7%, so the cache is per species.
- A. fumigatus cache built from 60 genomes: 94.8% of the proteins of 15 held-out genomes were
  found. 3 of 140,383 cached rows differed from a fresh emapper row (diamond picks another
  seed for a marginal short hit). 18 of 594,993 repeat observations disagreed within the
  training genomes (one 87-aa sequence).
- Module run through Nextflow and emapper on 3 held-out genomes: 28,664 of 28,664 annotation
  rows identical to the existing production output. 3,242 of 22,352 unique sequences (14.5%)
  went to emapper.
- DB on `$SCRATCH`: annotation phase 24-33 s against 220-350 s on the shared copy (Fusarium
  redolens, 16,918 proteins), identical output. Shared-DB diamond time varied 774-1,827 s for
  the same input, so no diamond gain from scratch is claimed.
- Snapshot size: 69,829 sequences in 16.1 MB.

## Limits

- Tasks that run at the same time on one species do not see each other's new rows. Seed a
  species from existing output, or compact between waves, so most tasks start with a warm cache.
- A cached row can differ from a fresh search for a marginal hit (see above).
- Peak memory with the scratch DB was 12.6 GB at a 12 GB request in the benchmark (probably
  page cache; the jobs finished). The `eggnog` label still requests 16 GB.
- `eggnog_batch_size` and the 16 GB request were not tuned on a full run.
