# eggNOG-mapper speed-up: what was built, how it was tested, what it gives

This page is the write-up for the `RUN_EGGNOG` speed-up. `docs/eggnog_cache.md` is the
reference for the cache layout and the parameters. This page gives the evidence, the
projected gain, the weaknesses, and the run book.

All numbers below were measured on UCR HPCC in December 2026 unless the text says
"model" or "estimate". Raw scripts, logs and result tables are in
`BFD_function_full/eggnog_bench_evidence.tar.zst` (see "Where the evidence is").

## Summary

- **Same answer?** Per class, in the 80-genome wave: cached rows differ from stock in 18 of
  about 465,000 rows (0.004%); rows from sequences emapper searched in this run differ in 263 of
  249,757 (0.11%). Of those 263, 256 are in one task whose pooled query set was 34.9 M letters,
  above the size where diamond 2.0.15 auto mode switches search algorithm (not proven; see
  7.3). Searching that same pool with `--dmnd_algo 1` cut the differences from 256 to 7 of
  72,428 rows (0.35% to 0.010%). The module now forces `--dmnd_algo 1`. The other 7 batches
  show 0 to 0.016% differing rows. A single-genome run reproduces stock exactly.
  See sections 2 and 7.
- **Speed measured on a real wave** (80 genomes, Slurm `short`, 8 seeded species + 16 singletons):
  5.1 task-hours against 35 for stock (about 6.8x). A second pass over the same genomes took
  11 to 26 s per task.
- **Projected for the 13,725 genomes without output** (model): 2.5x to 3.8x fewer task-hours
  (5,450 down to 1,430 to 2,170). Most of it comes from the scratch DB and batching; the
  seeded cache adds about 30% on top. See section 5 for the assumptions.
- **Weaknesses:** 14 listed in section 6. The two largest are the dependence of marginal rows
  on the query set (reduced by forcing `--dmnd_algo 1`; evidence is one large pool) and the
  load of the 51 GB DB copy on shared storage (reduced by a threshold).

## 1. What changed

| Change | Where | Purpose |
|---|---|---|
| Species cache keyed by sha256 of the sequence | `bin/eggnog_cache.py` | Do not search a sequence twice within a species. |
| Batched `RUN_EGGNOG` (`eggnog_batch_size` genomes per task) | `modules/BFD/EGGNOG/main.nf`, `subworkflows/local/BFD_FUNCTIONAL.nf` | Pay the fixed cost per task once per batch. |
| eggNOG DB copied to node-local `$SCRATCH` | `modules/BFD/EGGNOG/main.nf` | Make the annotation phase fast (random SQLite reads). |
| DB name in the cache path | `modules/BFD/EGGNOG/main.nf`, `bin/eggnog_cache_seed_all.py` | A repointed `LATEST` link starts a new cache. |
| Copy only when enough sequences are searched (`eggnog_scratch_min_seqs`) | `modules/BFD/EGGNOG/main.nf` | A 48 GB copy is not worth it for a few sequences. |
| `COMPACT_EGGNOG` step after the last task | `modules/BFD/EGGNOG/main.nf` | Merge new rows into the snapshots, once per run. |
| Seeding script for existing outputs | `bin/eggnog_cache_seed_all.py` | Fill the caches from the 10,629 finished genomes. |

Output files are not changed. Each genome still gets
`eggnog/<bucket>/<LOCUSTAG>.emapper.annotations.gz` with the stock header and columns.

## 2. Does it give the same answer?

### 2.1 Provenance of the existing outputs (needed before seeding)

- The container image and the `emapper.py` arguments are identical in every version of
  the module since 2026-08-20.
- 44 of 44 sampled work directories ran emapper 2.1.15; 43 of them show
  `--sensitive --iterate -e 0.001 --top 3` (the 44th was not checked for this line).
- `eggnog_data_dir` is `.../eggNOG/LATEST`, a link to `5.0.2`. `eggnog.db` is dated 2021-03-02.

### 2.2 Held-out genomes through the real module (9 species)

Per species: seed a cache from up to 40 genomes, then run 1 to 2 other genomes through the
real `RUN_EGGNOG` module with emapper. Compare every row with the stock output of the same
genome. (`validation/<Species>/result.txt`)

| Species | Rows (stock) | Identical | Different | Only in stock | Only in module | Unique seqs cached |
|---|---|---|---|---|---|---|
| *Candidozyma auris* | 10,345 | 10,345 | 0 | 0 | 0 | 99.6% |
| *Pyricularia oryzae* | 20,045 | 20,045 | 0 | 0 | 0 | 94.1% |
| *Saccharomyces cerevisiae* | 10,549 | 10,549 | 0 | 0 | 0 | 68.3% |
| *Cryptococcus neoformans* | 12,439 | 12,439 | 0 | 0 | 0 | 81.5% |
| *Rhizopus arrhizus* | 26,042 | 26,040 | 0 | 2 | 0 | 93.7% |
| *Rhizophagus irregularis* | 39,242 | 39,231 | 11 | 0 | 1 | 82.3% |
| *A. fumigatus* (3 genomes, earlier test) | 28,664 | 28,664 | 0 | 0 | 0 | 85.5% |

| *Fusarium oxysporum* | 31,747 | 31,747 | 0 | 0 | 0 | 51.3% |
| *Rhizoctonia solani* | 18,613 | 18,611 | 1 | 1 | 0 | 23.5% |
| *Phakopsora pachyrhizi* | 19,946 | 19,945 | 1 | 0 | 0 | 24.7% |
| **Total** | **217,632** | **217,616 (99.993%)** | **13** | **3** | **1** | |

Seeds were 10 to 40 genomes per species (*P. pachyrhizi* 19, *R. solani* 22,
*R. arrhizus* 27, *R. irregularis* 10). The cached share of unique sequences ranges from
23.5% to 99.6%, so the test covers both strong and weak cache cases. The test genomes
had at most 40,000 proteins.

Reading of the differences (the 14 rows of *R. irregularis* and *R. arrhizus* were classified; the other 3 were counted only):

- 8 of the 11 differing rows in *R. irregularis* are rows that were served from the cache. 3
  are rows that emapper searched again in this test, in a different query set than the stock
  run.
- In the 11 differing rows, the best seed ortholog changed between two similar hits in the
  same family (for example `588596.U9SQ21` to `588596.U9T8Q1`). The e-value changed in every
  row, from 1.25e-10 to 6.08e-07 at the largest change. Six of the 11 rows have an e-value
  of 1e-9 or worse in the stock output, so these are not all weak hits.
- The 2 "only in stock" rows in *R. arrhizus* are one 223-aa protein, in both test genomes,
  with e-value 1.1e-4. A cached no-hit replaced a marginal stock hit.

### 2.3 Fresh-search check (does emapper agree with itself?)

I sampled 7,500 annotated and 7,109 no-hit sequences (10 species, from the existing
outputs) and searched them again with emapper on a scratch DB copy
(`validation/fresh/`).

| Check | Result |
|---|---|
| No-hit sequences that now return a row | 1 of 7,109 (0.014%) |
| Annotated sequences that return a row | 7,500 of 7,500 |
| Annotated rows identical to stock | 7,498 of 7,500 (99.97%) |

A fresh search of these sequences, together with a different set of queries than in the stock
run, does not return exactly the stock rows (about 0.03% of rows). This shows that a row
depends on which other sequences are searched in the same call. It does not show that one
identical run repeats differently: the only repeat on the same input (a single genome searched
alone, section 7.1) matched stock in 7,141 of 7,141 rows. The cached-versus-stock difference
measured was 0 to 0.03% of rows per species (11 of 39,242 at the worst).

### 2.4 Alternative diamond modes (rejected)

Same 1,000 annotated proteins, 8 CPUs, scratch DB (`validation/algo/`):

| `--dmnd_algo` | Time | Rows | Identical to default |
|---|---|---|---|
| default (auto) | 337 s | 1000 | - |
| `1` (query-indexed) | 330 s | 1000 | 1000 |
| `ctg` (contig mode) | 51 s | 985 | 927 |
| `0` (double-indexed) | not finished (26 min for 40 proteins) | - | - |

`ctg` is 6.6x faster but it loses 15 rows and changes 58. This module does not use it.
`--dmnd_algo 1` gave identical rows here and is the setting the module now forces (section 7.3). `0` was stopped by me (job 33418484).

## 3. Where the time goes (measured)

Stock runs (10,344 completed `RUN_EGGNOG` tasks from the Nextflow traces):
median 19 min, p95 51 min, max 218 min, total 4,113 task-hours. Median CPU use was 481% of
800%. Peak RSS on the shared DB: median 4.7 GB, p95 7.1 GB, max 12.2 GB.

Annotation phase (SQLite lookups in `eggnog.db`): 26% of task time at the median and 36% of
the total in a sample of 36 work directories.

| Measurement | Shared DB | DB on `$SCRATCH` |
|---|---|---|
| *F. redolens* (16,918 proteins), annotation phase | about 350 s | about 33 s (about 10x faster) |
| *F. redolens*, whole task | 1,827 s | 984 s + 87 s copy |
| Same input, three other runs on the shared DB | 774 to 1,237 s | not repeated |

The shared-DB time varies a lot between runs (774 to 1,827 s for the same input). A gain in
the diamond phase from scratch is therefore not established. The annotation-phase gain is.

Fixed cost per emapper task on a scratch DB: 40 proteins take 267 s and 1,000 proteins take
337 s. A linear fit over 9 runs is `591 s + 29 s per 1,000 sequences searched`. The fixed part
is diamond loading and indexing the 8.7 GB database, plus start-up. It does not shrink with
fewer queries. This is why batching matters.

## 4. How much sequence redundancy exists (measured)

Seeding dry run over all 10,629 genomes that have output (read-only, 1,008 s, 2 workers):

- 111,259,042 proteins; 61,192,038 unique within their species; 8,462,011 of those unique
  sequences have no hit.
- Within-species repeat share overall: 45.0%. Across all species at random: 13.7%
  (so the cache is per species).
- Per species it varies a lot (unique sequences per protein): *C. auris* 0.03, *A. fumigatus*
  0.12, *S. cerevisiae* 0.17, *F. oxysporum* 0.25, *R. solani* 0.89.
- 3,932 species; 3,011 of them have 1 genome. A species with 1 genome gets no benefit
  from other strains until a second strain is annotated.

## 5. Projected gain for the genomes that still have no output (model)

Inputs: 13,725 genomes without output, 142.6 million proteins, in 4,768 species. Only 1,159
of those species have at least one seed genome. 4,282 genomes are in species with no seed.
The model uses the real protein sequences, per-species grouping in sorted order, and the
10,629 existing genomes as the seed.

Sequences sent to emapper, as a share of all proteins (`validation/model/analyze_model.py`):

| Batch size | Cold cache (starts empty) | Seeded cache, tasks at the same time | Tasks |
|---|---|---|---|
| 5 | 72.3% | 45.3% | 6,173 |
| 10 | 65.5% | 44.9% | 5,381 |
| 25 | 59.5% | 44.5% | 4,967 |
| 50 | 56.9% | 44.3% | 4,847 |
| 100 | 55.2% | 44.2% | 4,796 |
| seeded, one task at a time (best case) | - | 44.0% | - |

Task-hours. Stock = fit of the old traces. New = `tasks x (591 s + 90 s copy) + 29 s per
1,000 sequences searched`. The stock fit has R2 = 0.05 against protein count, so the stock
number is a mean per task (999 s + 41 s per 1,000 proteins), not a good predictor. Treat the
stock total as about 5,450 task-hours, with large error per task. The new-model numbers use
a better fit but come from 9 timing points on 8 CPUs.

| Scenario | Task-hours | Share of stock |
|---|---|---|
| Stock | 5,450 | 100% |
| Scratch DB only, no cache, B=10 | 2,170 | 40% |
| Cold cache, B=10 | 1,772 | 33% |
| Seeded cache, B=10 | 1,535 | 28% |
| Seeded cache, B=50 | 1,427 | 26% |

Range to quote: **2.5x to 3.8x fewer task-hours** (from 5,450 to 2,170 for scratch + batching
only, and from 5,450 to 1,427 for the seeded cache at B=50). The cache by itself adds about
30% on top of scratch + batching. Most of the gain is the scratch DB and the batching. The
cache gain is large only for species with many genomes.

Where the cache gives little: the 4,282 genomes in unseeded species, species with a high
unique share (*R. solani*), and species with many no-hit sequences. For those the gain is the
scratch DB and batching.

Limits of this model:

- The 9 timing points are from `epyc`/`milan` nodes with 8 CPUs. Other node types are not
  measured.
- The 90 s copy time is an average. Measured copy times range 39 to 259 s (section 6).
- The model assumes that 1 emapper task per batch pays the fixed cost. A batch with 0
  misses skips emapper (measured only in the replay test).
- Wall time (not task-hours) depends on the queue. The model does not predict queue time.

## 6. Weaknesses found, and what was done

| # | Weakness | Evidence | Action |
|---|---|---|---|
| 1 | The cache could mix two databases if `LATEST` is repointed. | A fixed `db-5.0.2` tag hides the change. | Cache path now has the resolved DB directory name. Tested with a repointed link. |
| 2 | Seeding could include an unrelated genome and could not hold back a test genome. | Needed for a fair test. | `--exclude FILE` added to the seeding script. |
| 3 | New rows from a run were only compacted by hand. | Deltas grow with each task. | `COMPACT_EGGNOG` runs once after the last task (`eggnog_compact=true`). |
| 4 | The 51 GB DB copy is slow when many tasks start together. | 39 s alone; 75 to 146 s with 9 jobs; 250 to 260 s with 8 jobs started in one minute. | Copy only if at least `eggnog_scratch_min_seqs` (3000) sequences are searched. The value is an estimate, not tuned. Test: a task with 36 sequences used the shared DB, took 7 min 11 s and matched stock in 10,345 of 10,345 rows. |
| 5 | A cold cache is silent. | - | `plan` now logs `WARNING ... COLD` and the cache directory. |
| 6 | Tasks that run at the same time do not see each other's new rows. | Model: B=10 cold cache searches 65.5%, serial 44%. | Run seeding first (see run book). Not fixed in code. |
| 7 | Cache rows differ from a fresh search in up to 0.03% of rows. | Section 2. Stock rows for identical sequences split between two rows in the seed genomes (for example 22 to 19 for one *P. oryzae* sequence; 45 to 43 for one *A. fumigatus* sequence). | When two rows exist, the better one is kept (hit beats no-hit, then higher bit score, then lower e-value, then lower seed id), independent of order. The rule is tested by replay (section 7.4). |
| 8 | Memory. A scratch run reached 12.6 GB RSS. | Probably page cache; not confirmed. | The `eggnog` label requests 16 GB. Not changed. |
| 9 | Seeding all genomes costs time and disk. | 1,855 genomes took 1,572 s with 2 workers (0.85 s per genome). | Estimate for 10,629 genomes: about 2.5 h on 2 workers. Disk about 14 GB (extrapolated, not measured). |
| 10 | 130 of 10,629 stock outputs have under 50% of proteins annotated. | Dry run. | `--min-annotated-frac` (default 0.10) skips only the worst; use a higher value if you want to exclude these. |
| 11 | `--dmnd_algo ctg` looks like a free speed-up. | Section 2.4. | Not used. |
| 12 | **Pooled query sets above about 33.5 M letters gave different rows.** Diamond 2.0.15 source switches from query-indexed to double-indexed search near this size. | One 34.9 M-letter pool: 256 of 72,428 searched rows differ from stock (0.35%). The other 7 wave pools (8.2 to 25.2 M letters): 0 to 1 differing rows in each of 6 pools, 6 in the 19.8 M pool. Same pool with `--dmnd_algo 1`: 7 differ (0.010%); two halves under 28 M letters in auto mode: 22 differ (0.030%). | The module forces `--dmnd_algo 1` (not in the cache hash). Evidence is one large pool and one small test (1,000 proteins identical). The mechanism is a correlation plus a source constant, not a diamond test. |
| 13 | The DB copy puts a heavy read load on shared storage. | The DB is 50.9 GB. 8 tasks that started together copied it in 250 to 260 s each, about 1.6 GB/s in total. At B=10 the model has 5,381 tasks, which is about 274 TB of reads if every task copies. | The threshold (weakness 4) removes the copy for small tasks. Larger batches also reduce it (B=50: 4,847 tasks in the model, a small change). Not solved for large tasks. |
| 14 | The linear time model underestimates large batches. | 70,776 sequences: model 48 min, measured 82 min. The same pool with `--dmnd_algo 1` took 45.5 min of emapper time plus a 62 s copy. The slow run was probably the algorithm switch (not tested). | Use the model for ranking, not for time limits. Keep the `eggnog` label time at 4 h or more. |

## 7. Wave test through `BFD_FUNCTIONAL` on Slurm `short`

Setup (`eggnog_bench/wave/`): 80 genomes with existing stock output. 64 genomes are 8 per
species from 8 species (*A. fumigatus*, *P. oryzae*, *C. neoformans*, *C. auris*,
*S. cerevisiae*, *F. oxysporum*, *R. solani*, *R. arrhizus*). 16 are single-genome species.
Each has at most 30,000 proteins. The caches were seeded with
`eggnog_cache_seed_all.py --exclude` from the 8 species, without the 80 test genomes
(1,855 genomes seeded, 1,572 s on 2 workers). The 16 singleton species had no cache (cold).
The run used the real workflow (`main.nf`, profile BFD, `run_eggnog` only), Slurm executor,
queue `short`, `--constraint=milan`, 8 CPUs and 16 GB per task, `eggnog_batch_size=10`.

| Item | Result |
|---|---|
| Genomes with output | 80 of 80, header identical in 80 of 80 |
| Rows (stock) | 715,167 |
| Rows identical to stock | 714,923 (99.966%) |
| Rows that differ | 224 (0.031%) |
| Rows only in stock / only in module | 20 / 37 |
| Of the 281 differing rows: from cached sequences | 18 (0.0025% of all rows) |
| Of the 281 differing rows: from sequences emapper searched in this run | 263 (0.037% of all rows) |
| Genomes with any difference | 22 of 80 |
| 254 of the 263 searched-row differences | *R. solani*: 6 of its 8 genomes, 0.3% to 0.6% of rows each (differ + only-in-one-file) |
| Proteins / unique within species / sent to emapper | 789,682 / 543,893 / 289,975 (36.7% of proteins) |
| Tasks | 8 RUN_EGGNOG (10 genomes each) + 1 COMPACT_EGGNOG |
| Task realtime, RUN_EGGNOG | 20.5, 21.6, 22.5, 26.9, 39.8, 47.0, 47.7, 82.2 min (sum 5.14 h) |
| Stock realtime of the same genomes | 34.2 h for 78 of 80 genomes with a stock trace; 35.1 h scaled to 80 |
| Task-hours, stock / module | about 6.8x fewer |
| COMPACT_EGGNOG | 1 min 2 s, 24 species compacted, 0 conflicting repeats |
| DB copy time, 8 tasks started in one minute | 250 to 260 s each (alone: 39 s) |

How to read this:

- Cached rows differ from stock in 18 of about 465,000 rows (0.004%). Rows from sequences
  emapper searched in this run differ in 263 of 249,757 (0.11%); 256 of the 263 are in one
  task (see 7.3).
- Task size explains more than species. Per task, searched rows that differ: 0 of 43,027
  (25.2 M letters), 1 of 35,231 (17.5 M), 6 of 38,586 (19.8 M), 0 in the four smaller tasks,
  and 256 of 57,544 (34.9 M). *R. solani* looked special only because 6 of its 8 genomes were in
  the largest task. The 2 *R. solani* genomes in the 19.8 M task had 0 of 20,440 rows differ.
- The rows that differ are not all marginal. In genome F6B9087F, 30 of 33 differing rows change
  `eggNOG_OGs`, 18 change `Description` and 13 change `KEGG_ko`. Bit scores change by -29 to
  +37. In 31 of 33 rows the new seed ortholog is not in the solo hit list.
- The 6.8x task-hour gain is for this sample. These species were chosen because they have
  many genomes and a seeded cache. It is above the model range of 2.5x to 3.8x for the whole
  remaining set (section 5). Use the model range for planning.
- The model underestimates the largest task, probably because of the same algorithm switch (not tested). For the batch with 70,776 sequences to search
  the model gives 591 + 251 + 29 x 70.8 = 2,900 s (48 min). The task took 82 min. Diamond time
  per sequence is higher for large mixed batches than the 9-point fit suggests. Across all 8
  tasks the model gives 4.2 h and the measurement is 5.1 h (18% low).
- The 82 min task is within the 2 h `short` limit but not by a large margin. In production the
  `eggnog` label has 4 h and grows with each retry.

### 7.1 Diagnostic: one *R. solani* genome searched alone

Genome F6B9087F (9,617 proteins, 33 rows differ and 8 rows are extra in the wave output).
Run through emapper alone (one genome, scratch DB, 855 s plus an 86 s copy), then compared with
the stock output and with the wave output (`eggnog_bench/solo/`).

| Comparison | Rows | Identical | Differ | Only in first | Only in second |
|---|---|---|---|---|---|
| solo emapper vs stock | 7,141 / 7,141 | 7,141 | 0 | 0 | 0 |
| solo emapper vs wave module | 7,141 / 7,149 | 7,108 | 33 | 0 | 8 |

Result: a single-genome emapper run (4.2 M query letters) reproduces the stock output exactly.
The same genome inside the 34.9 M-letter pool gives different rows for 0.6% of its rows. See
7.3 for the cause. In the 33 differing rows the best seed ortholog changed in all 33, and
the rows are not all weak: see the bullet list above.

### 7.2 Second pass (all sequences cached)

The same 80 genomes were run again with the wave outputs moved away and a new work directory.
Result:

- 8 of 8 tasks reported 100.0% of unique sequences cached (0 go to emapper). The DB copy was skipped.
- Task realtime was 11 to 26 s per task (10 genomes each). The whole run took 242 s
  including the 3.7 s `COMPACT_EGGNOG`.
- 80 of 80 output files are byte-identical to the first pass. The cache therefore returns the
  same rows each time, and the second pass read the compacted snapshots correctly.
- First pass for comparison: 20 to 82 min per task.

### 7.3 Diamond algorithm experiment on the 34.9 M-letter pool

The pooled sequences of the largest wave task (70,776 sequences, 34,906,102 letters) were
searched again on a scratch DB (`eggnog_bench/algo_exp/`, diamond 2.0.15 in the container) and
compared with stock for the 10 genomes of that task (72,428 rows):

| Search | Rows that differ from stock | emapper time | RSS (`time -v`) |
|---|---|---|---|
| Original wave task, auto mode | 256 (0.353%) | task 82 min including a 250 s copy | not measured |
| `--dmnd_algo 1`, whole pool | 7 (0.010%) | 45.5 min | 9.8 GB |
| Auto mode, two halves of 17.45 M letters | 22 (0.030%) | 50.7 and 17.4 min (two nodes) | 7.4 GB |

Both changes remove most of the differences. `--dmnd_algo 1` is closest to stock and keeps one
emapper call. Limits: one pool; the species mix is mostly *R. solani*; I did not run diamond
with `--log` to read the algorithm line; the node load differed between the runs (the halves
took 50.7 and 17.4 min for the same size). The module now passes `--dmnd_algo 1`
(`eggnog_dmnd_algo`). The flag is not part of the cache hash. On small pools it gave identical
rows (1,000 proteins), so caches seeded without the flag stay valid. The wave caches from the
34.9 M-letter task were written from auto-mode rows: do not use the wave cache directory for
production.

### 7.4 Replay of the order-independent row rule

Method (`eggnog_bench/replay_rule/replay.py`, Slurm job 33433120): seed the 8 wave species from
the existing stock outputs with the 80 wave genomes excluded, using the new rule; then read every
wave protein that the first-wins cache had served and compare it with the stock row.

| Check | Result |
|---|---|
| Seeding repeat conflicts, per species | *A. fumigatus* 45, *P. oryzae* 25, *C. auris* 100, *F. oxysporum* 138, *S. cerevisiae* 3, *R. solani* 7, *R. arrhizus* 12, *C. neoformans* 0 |
| Order test: *R. arrhizus* (77,344 entries) and *C. neoformans* (97,566), forward and reverse genome order | Entries identical in both (0 rows differ) |
| Cached rows replayed | 496,652 |
| Rows that differ from stock, first-wins (earlier run) | 18 |
| Rows that differ from stock, new rule | 28 (22 differ, 3 only in stock, 3 only in the cache) |

Reading: the rule makes the cache independent of seeding order, which first-wins was not. It
does **not** bring the cache closer to stock: 10 more rows disagree with stock (28 against 18 of
about 497,000, 0.006% against 0.004%). This is expected, because the highest-scoring row is not
the row most stock runs happened to give. The 3 extra only-in-cache rows come from "a hit beats
a no-hit". Whether the new rule is better in a biological sense was not tested. The order test
covers two species, not all.

## 8. Run book

1. Check the DB: `readlink -f /srv/projects/db/eggNOG/LATEST`. The cache path uses this name.
2. Seed (once; about 2.5 h for all genomes, 2 workers):
   `python3 bin/eggnog_cache_seed_all.py --root <run dir> --cache-dir <outdir>/eggnog_cache --jobs 2 --report seed_report.tsv`
   Use `--dry-run` first. Use `--exclude FILE` to hold genomes back for a test.
3. Run with `run_eggnog: true`. Defaults: `eggnog_batch_size=10`, `eggnog_use_cache=true`,
   `eggnog_scratch_db=true`, `eggnog_scratch_min_seqs=3000`, `eggnog_compact=true`.
4. Read the `plan:` lines in the task logs. A `COLD` warning means the species had no cache.
5. After the run, `COMPACT_EGGNOG` merges the new rows. If it fails, run
   `python3 bin/eggnog_cache.py compact --cache-dir <dir> --all`.
6. Change `eggnog_cache_version` when emapper or its arguments change. The DB name is
   handled automatically.

## 9. Open decisions

1. **Batch size.** `eggnog_batch_size=10` stays the default. With `--dmnd_algo 1` the pooled
   result did not depend on pool size in the one large test. Batch size 1 is no longer needed
   for exactness. Pools above about 35 M letters (10 genomes of 3.5 M letters) are not tested
   beyond this one case.
2. **Seed the whole set.** Done on 2026-12-21 (Slurm job 33437546, 1 h 41 min, 6 workers).
   10,629 genomes seeded, none skipped. Result: 3,932 species caches, 61,192,038 rows,
   13,928.5 MB in `results/function/eggnog_cache`, 0 pending deltas, no stale lock files.
3. **`run_eggnog`** was set to true in `params_full_nomerge.yaml` on 2026-12-21. The next
   full-run launch runs eggNOG on the genomes that have no eggNOG output (about 13,700).

## 10. Where the evidence is

The test folder `BFD_function_full/eggnog_bench/` was deleted on 2026-12-22 (7.8 GB).
Its scripts, Slurm logs and result tables (172 files) are kept in
`BFD_function_full/eggnog_bench_evidence.tar.zst` (3.1 MB). The paths in this document
(`eggnog_bench/...`) are paths inside that archive. The archive has: `cache_proto/`, `cache_e2e/`,
`validation/` (multi-species, fresh, algo, model), `seed_all/` (dry run and production
seeding), `wave/` (mixed-species wave), `solo/`, `algo_exp/` and `replay_rule/`.
The Nextflow work folders, test caches, eggNOG output copies (including all of `out/`) and
FASTA files were not kept.

List or extract it with:

```bash
zstd -dc eggnog_bench_evidence.tar.zst | tar -tf -
zstd -dc eggnog_bench_evidence.tar.zst | tar -xf - eggnog_bench/wave/
```
