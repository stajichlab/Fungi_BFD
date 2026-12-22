# KOfam (KEGG Orthology) annotation: RUN_KOFAM

`RUN_KOFAM` (modules/BFD/KOFAM/main.nf) assigns KEGG Orthology (KO) numbers with the KOfam
HMMs and their curated ko_list thresholds. It gives the KofamScan 1.3.0 result, but runs one
threaded pyhmmer search per batch of genomes and searches each distinct protein sequence of
the batch once. Turn it on with `run_kofam: true` in a params file (the CLI flag fails schema
validation as a string, like the other `run_*` flags).

Benchmarks, scripts and logs: `/bigdata/stajichlab/jstajich/projects/kofamscan/bench/`.

## Steps

1. `SETUP_KOFAM_DB` (once per KOfam release): pykofamsearch's `serialize_kofam_models` writes
   `kofam_pkl_dir/kofam_<release>.pkl.gz` from `kofam_db_dir` (`ko_list` + `profiles/`).
   Reading the 25,884 `.hmm` files takes about 11 min (about 30 files/s from /srv/projects/db);
   the pickle loads in 14-23 s.
2. `RUN_KOFAM` (one task per batch): `bin/kofam_batch.py` reads the proteins of every genome of
   the batch, keeps each distinct sequence once (sha256 of the upper-case sequence, trailing `*`
   removed, as in `bin/eggnog_cache.py`), searches the 24,151 KO HMMs that have a threshold,
   and writes `kofam/<bucket>/<LOCUSTAG>.kofam.tsv.gz` per genome.
3. `MERGE_KOFAM`: DuckDB (`sql/merge/kofam.sql`) -> `tables/kofam.parquet`; view `kofam` in
   `BFD.duckdb` (empty typed table when the parquet is missing).

Image: `pykofamsearch-2026.12.18.sif` (github.com/hyphaltip/pykofamsearch_container; pyhmmer
0.10.15). The pickle holds pyhmmer objects: rebuild it if the image's pyhmmer version changes.

## Output columns

`id_protein  id_ko  threshold  score  evalue  score_type  definition  enzyme_commission`

Parquet: `species_prefix, protein_id, ko, threshold, score, evalue, score_type, definition, ec`.
Only proteins with a KO at or above its threshold have rows (KofamScan's `*` rows / mapper output).

## Rules (the same as KofamScan 1.3.0)

- KofamScan runs `hmmsearch -T 0` per KO. Here: pyhmmer with `T=0`, no E-value filter.
- Score compared with the threshold: full-sequence score for `score_type = full`, best-domain
  score for `domain`, rounded to 1 decimal (KofamScan reads it from `--tblout`).
- Pass if score >= round(threshold * `kofam_threshold_scale`, 5).
- E-value = P-value x Z, with Z = number of proteins in that genome, so pooling and
  deduplication do not change it. For `domain` KOs the best domain's P-value is used, as in the
  `--tblout` best-domain E-value.
- KOs with no threshold (1,733 in ko_list 2023-07-11; 1,315 of them have a profile) are not
  searched. KofamScan never marks them as above threshold.

Not the pykofamsearch CLI: it keeps only hits that pyhmmer marks "included" (E <= 0.01) before
the threshold test. 169 KOs have thresholds below 30 bits (lowest K21449, 8.97), so real hits
near those thresholds can be lost. It also loads the DB once per genome and searches the KOs
that have no threshold.

## Measured (2026-12-20/21, short partition, AMD EPYC 7713 nodes)

Checks against KofamScan 1.3.0 (`module load kofamscan/1.3.0`, same KOfam 2023-07-11 release,
`--cpu 8`) on Candida glabrata CBS138 (FungiDB 31, 5,311 proteins):

| run | wall time | peak RSS | (protein, KO) pairs vs KofamScan |
|---|---|---|---|
| KofamScan 1.3.0, 8 CPUs | 58 min 13 s | 0.5 GB | reference: 3,365 |
| pykofamsearch CLI, per-file HMMs, 8 threads | 34 min 27 s | 6.6 GB | 3,365 / 3,365 |
| pykofamsearch CLI, pickle, 8 threads | 24 min 14 s | 15.5 GB | 3,365 / 3,365 |
| kofam_batch.py, 8 threads | 20 min 40 s | 15.6 GB | 3,365 / 3,365 |
| kofam_batch.py, 16 threads | 11 min 8 s | 17.6 GB | (same input) |
| kofam_batch.py, 32 threads | 4 min 54 s | 19.8 GB | 3,365 / 3,365, scores identical, E within print rounding |

KofamScan used 301% CPU of 8 (it starts one hmmsearch per KO and reads 25k files).

Batches of real BFD genomes, 32 threads:

| batch | proteins | distinct sequences | wall time | peak RSS |
|---|---|---|---|---|
| 1 A. fumigatus genome | 10,251 | 10,251 | 9 min 10 s | 22.6 GB |
| 4 A. fumigatus genomes | 39,925 | 22,490 (43.7% duplicates) | 17 min 3 s | 23.4 GB |
| 16 A. fumigatus genomes | 159,009 | 36,057 (77.3% duplicates) | 48 min 17 s | 23.8 GB |
| 8 genomes, 8 single-genome species | 101,575 | 99,617 (1.9% duplicates) | not finished in 2 h; about 7,800 s projected from 7,500 of 24,151 HMMs in 2,419 s |

- The 1-genome output is byte-identical to the same genome's output in the 4-genome batch.
- The 16-genome and the 8-species runs shared one node, so those two times may be high.
- Run one at a time, the 16 genomes would take about 147 min (16 x 9.2 min): the batch took 48.

## Pipeline test run (2026-12-21)

Isolated launch dir `/bigdata/stajichlab/jstajich/projects/kofamscan/nf_test` (only
`run_kofam: true`; kofam and merge tasks sent to `short` by a local override config), 9 genomes:
6 A. fumigatus and 3 genomes of single-genome species.

| task | realtime | peak RSS | CPU |
|---|---|---|---|
| SETUP_KOFAM_DB (1.29 GB pickle) | 836 s | 8.7 GB | |
| RUN_KOFAM, 6 A. fumigatus (59,727 proteins, 25,950 distinct, 56.6% duplicates) | 1,251 s | 22.5 GB | 3,092% |
| RUN_KOFAM, 3 species (56,697 proteins, 56,327 distinct) | 1,788 s | 22.0 GB | 3,096% |
| MERGE_KOFAM | 2 s | | |

- kofamBatches made the expected 2 batches (one species batch, one pooled batch).
- `tables/kofam.parquet`: 39,475 rows = the sum of the 9 per-genome files; 3,870 KOs.
- The 5 genomes also in the 16-genome benchmark have byte-identical files.
- A second launch submitted no task (stored genomes are skipped).

## Batching (kofamBatches in subworkflows/local/BFD_FUNCTIONAL.nf)

Search time follows the distinct residues of a batch, not its genome or sequence count
(32 threads, EPYC 7713):

| batch | distinct residues | search | s per Mres | node |
|---|---|---|---|---|
| C. glabrata | 2.7 M | 274 s | 102 | alone |
| 1 A. fumigatus | 4.9 M | 530 s | 109 | alone |
| 4 A. fumigatus | 11.6 M | 1,004 s | 86 | alone |
| 6 A. fumigatus (pipeline) | 13.6 M | 1,231 s | 90 | shared |
| 3 species (pipeline) | 24.0 M | 1,768 s | 74 | shared |
| 16 A. fumigatus | 20.0 M | 2,872 s | 144 | shared with the next row |
| 8 species | 47.6 M | about 7,800 s (projected) | about 164 | shared |

So about 75-110 s per million distinct residues, up to about 160 on a busy node. Genomes of
species with fewer than 4 genomes: median 5.2 Mres each (p10 2.6, p90 7.5, max 13.5; 120
sampled) and almost no shared sequences.

| parameter | default | meaning |
|---|---|---|
| `kofam_species_min` | 4 | a species with at least this many genomes gets batches of its own |
| `kofam_batch_size_species` | 16 | most genomes per one-species batch, split into nearly equal batches |
| `kofam_batch_size` | 6 | genomes per batch for the other genomes, pooled and sorted by species |

Expected per task: pooled 6 genomes, median ~31 Mres -> 39-57 min (p90 ~45 Mres -> 56-82 min);
16 A. fumigatus genomes ~20 Mres -> 25-37 min; a species with ~50% shared sequences, 16
genomes ~42 Mres -> 52-77 min. These are estimates from the rates above. For the 24,608
genomes in BFD_function_full/samples.csv this gives 1,415 species batches + 1,409 pooled
batches = 2,824 tasks. Check `realtime` in the trace of the first production run.

Queue: the `kofam` label uses `epyc`. On 2026-12-21 a 32-CPU `epyc` job had an estimated
start of 2027-01-05; `intel` 2026-12-23; `short` the same day (but a 2 h limit).

## KOfam release and DeepKOALA (2026-12-22)

Default release is now 2026-11-30 (28,559 KOs in ko_list, 28,036 profiles, 26,682 with a
threshold). The measurements above used 2023-07-11 (24,151 with a threshold). Plan: DeepKOALA
(RUN_DEEPKOALA, docs/DEEPKOALA.md) replaces RUN_KOFAM in later runs.

*C. glabrata* CBS138 against KEGG's own KO assignments (organism `cgr`; 1,364 genes with a KO;
same reference and scoring as docs/DEEPKOALA.md):

| tool | pairs called | correct | precision | recall |
|---|---|---|---|---|
| KOfam 2023-07-11 | 1,245 | 1,145 | 0.920 | 0.839 |
| KOfam 2026-11-30 | 1,293 | 1,202 | 0.930 | 0.881 |
| DeepKOALA 202612 | 1,267 | 1,216 | 0.960 | 0.891 |
| both agree | 1,128 | 1,106 | 0.980 | 0.811 |
| either | 1,432 | 1,312 | 0.916 | 0.962 |

- Per gene, exact McNemar: KOfam 2026-11-30 vs DeepKOALA 96 vs 110 discordant genes, p = 0.37
  (no difference shown). KOfam 2023-07-11 vs 2026-11-30: 25 vs 82, p = 3e-8.
- KOfam calls more than one KO on some genes; DeepKOALA calls one. This lowers KOfam precision.
- One reference genome (a yeast). Both tools are built from KEGG GENES, so both may have seen
  these sequences.
- Cost: KOfam 2026-11-30, C. glabrata + 1 A. fumigatus genome: 22 min on 32 CPUs, 25 GB
  (search 1,311 s; more profiles than 2023-07-11). DeepKOALA: 10 genomes in 22 s on one A100.

## Not done yet (possible next steps)

- A persistent per-species store of results keyed by sequence hash (as `eggnog_cache.py` does)
  would skip sequences already searched in earlier batches. Results here depend only on the
  sequence (score and P-value), so cached rows would be exact. A shared store for several
  BFD tools is the better design.
- Newer pyhmmer (0.11/0.12): not tested; pykofamsearch pins `<0.11` and the pickle format
  follows the pyhmmer version.
- KofamScan's per-KO E-value option (`-E`) is not implemented.
