# DeepKOALA (KEGG Orthology on GPU): RUN_DEEPKOALA

`RUN_DEEPKOALA` (modules/BFD/DEEPKOALA/main.nf) assigns KEGG Orthology (KO) numbers with DeepKOALA
v0.4-beta, a small recurrent neural network with one probability threshold per KO. It is opt-in:
`run_deepkoala: true` in a params file. It does not replace `RUN_KOFAM`.

Accuracy on fungi is checked on one species only (below), and that species is probably in the model's
training data. Do not read it as the accuracy on a new lineage.

## Steps and files

1. `RUN_DEEPKOALA`, one GPU task per batch of genomes: `bin/deepkoala_batch.py` keeps each distinct
   sequence once, runs `deepkoala --detail --description`, and writes
   `results/function/deepkoala/<bucket>/<LOCUSTAG>.deepkoala_<release>.tsv.gz` per genome.
   `<bucket>` is the usual SHA-1 bucket (`hashBucketForType`, 2 hex characters).
2. `MERGE_DEEPKOALA`: DuckDB (`sql/merge/deepkoala.sql`) reads the files named in a manifest and
   writes `tables/deepkoala.parquet`. View `deepkoala` in `BFD.duckdb`.

Per-genome files have one row per protein: `id_protein id_ko probability threshold above_threshold
definition enzyme_commission`. `id_ko` is the best KO. Only rows with `above_threshold = 1` are
assignments, and only those are in the merged table:
`species_prefix protein_id ko probability threshold definition ec model_release`.

DeepKOALA gives at most one KO per protein here. `kofam` can give several.

## Models and image

The image (`deepkoala_sif`, github.com/zhaoxi120/deepkoala tag v0.4-beta, PyTorch 2.9.0 cu128) has no
models. `deepkoala_db_dir` (`/srv/projects/db/deepkoala`) holds one `<YYYYMM>/` folder per release.
To use a new release, set `deepkoala_release`. The release is in the file name, so all genomes run
again and old files stay. `deepkoala.parquet` holds one release (`model_release`).
KEGG terms cover the KO definitions.

## Parameters

| parameter | default | meaning |
|---|---|---|
| `run_deepkoala` | false | run the tool |
| `deepkoala_release` | 202612 | model release |
| `deepkoala_batch_size` | 1500 | genomes per task, sorted by species |
| `deepkoala_gpu` | true | false = CPU; do not mix with GPU results (below) |

## Checks (2026-12-21)

- Two batch settings on an A100, 27,648 proteins: same KO and same call for every protein,
  largest probability difference 0.0004. So pooling genomes does not change a result.
- CPU against GPU, same 27,648 proteins: another best KO for 18 proteins, another call for 3.
- 400 genomes, 3,722,785 proteins, 2,608,619 distinct: 5.2 min on an A100, peak memory 3.6 GB.
- 1,500 genomes (many strains per species), 21,104,548 proteins, 7,003,796 distinct: 14.6 min, peak
  memory 9.5 GB. MERGE_DEEPKOALA of 1,909 genomes: 1 min, 8.7 M rows, 81 MB.
- *C. glabrata* CBS138 against KEGG's own KO assignments (organism `cgr`), for the 2,078 genes that
  KEGG and UniProt cross-references could map to CAGL ids; 1,364 of them have a KEGG KO:

  | tool | gene-KO pairs called | correct | precision | recall |
  |---|---|---|---|---|
  | KOfam 2023-07-11 (`kofam_batch.py`) | 1,245 | 1,145 | 0.920 | 0.839 |
  | DeepKOALA 202612 | 1,267 | 1,216 | 0.960 | 0.891 |

  KOfam 2026-11-30 was not tested. The KEGG assignments are the current ones, which favors the
  newer model.
- Genes with a KO, DeepKOALA against KOfam 2023-07-11 (all genes, no reference):

  | genome | both | same KO | only KOfam | only DeepKOALA |
  |---|---|---|---|---|
  | *C. glabrata* CBS138 | 2,939 | 2,901 | 333 | 502 |
  | *A. fumigatus* 0030661546 | 3,787 | 3,707 | 568 | 677 |

Tests: `python3.12 nextflow/tests/test_deepkoala_batch.py` (fake `deepkoala`, no GPU;
the merge test needs `duckdb` on PATH).
