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

## Batching (kofamBatches in subworkflows/local/BFD_FUNCTIONAL.nf)

Run time follows the number of distinct sequences, not genomes. In the BFD input
(24,394 genomes, 6,483 species) 13,053 genomes are in 166 species with more than 16 genomes,
and 4,509 species have one genome.

| parameter | default | meaning |
|---|---|---|
| `kofam_species_min` | 4 | a species with at least this many genomes gets batches of its own |
| `kofam_batch_size_species` | 24 | most genomes per one-species batch, split into nearly equal batches |
| `kofam_batch_size` | 4 | genomes per batch for the other genomes, pooled and sorted by species |

24 and 4 are estimates for about 1-1.5 h per task, not measured as such. Check `realtime` in
the trace of the first production run and adjust.

## Not done yet (possible next steps)

- A persistent per-species store of results keyed by sequence hash (as `eggnog_cache.py` does)
  would skip sequences already searched in earlier batches. Results here depend only on the
  sequence (score and P-value), so cached rows would be exact. A shared store for several
  BFD tools is the better design.
- Newer pyhmmer (0.11/0.12): not tested; pykofamsearch pins `<0.11` and the pickle format
  follows the pyhmmer version.
- KofamScan's per-KO E-value option (`-E`) is not implemented.
