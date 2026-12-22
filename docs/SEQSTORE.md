# Sequence store: run a per-protein tool once per distinct sequence

Code: `nextflow/bin/seqstore.py` (steps shared by all tools), `nextflow/bin/seqstore_tools/<tool>.py`
(adapter), `nextflow/modules/BFD/SEQSTORE/` (shared processes). First user: `modules/BFD/CAZY_STORE/`,
switched on with `cazy_mode = 'store'`. The steps follow `TARGETP_STORE_PIPELINE.md`. TargetP and
eggNOG keep their own stores.

## Why

Counts over 24,349 proteomes in `samples.csv` (2026-12-21, `cazy_bench/redundancy`):

| Set | Proteins | Distinct within species | Distinct over all |
|---|---|---|---|
| All genomes | 253,855,613 | 123,913,878 (2.05x) | 112,238,153 (2.26x) |
| CAZY still to run (12,866 genomes) | 132,030,429 | 65,615,404 (2.01x) | 61,023,739 (2.16x) |

A store over all species saves more than one store per species, so there is one store per tool.

## Steps

`hash` (100 genomes per task) -> `plan` (distinct sequences not in the store, in equal chunks) -> tool
search per chunk -> `pack` (checks) -> `commit` (every 50 chunks) -> `expand` (per-genome files).

- Key: blake2b-128 of the exact residue string. `--key-len` cuts it for a tool that reads only the N-terminus.
- A sequence that was searched and has no result is stored with an empty payload.
- `pack` stops if a chunk of 5,000 or more sequences has no result, or (with `--require-all`) if any sequence has none.
- `manifest.json` holds the tool, database and options. A commit with another identity is refused:
  use a new store directory for a new database release.
- A genome is written only if every sequence is in the store. Otherwise the report says `incomplete`
  and the next run searches only what is missing.

## CAZY

dbcanlight uses HMMER's default Z, so its E-value is p-value x proteins in the genome. The store keeps
the p-value (search with Z = 1). `expand` multiplies by the genome's protein count, then applies the
1e-15 cutoff and dbcanlight's own overlap filter, substrate map, writer and `conclude`.
The search uses the pressed HMM files (dbCAN-sub loads in about 7 s; `RUN_CAZY` parses the 5.1 GB
text file for every genome, 80-100 s, because its private HOME links only the `.hmm` file).

Checks (2026-12-21, all against stored `RUN_CAZY` output; the order of names inside one Substrate cell
is ignored, because dbcanlight writes it in random order):

- 4 genomes of 4 classes, 2,011 to 12,794 proteins: all 12 files identical.
- 8 *Microsporum canis* genomes: cazymes and substrates identical. 68,370 proteins, 9,601 distinct:
  288 s on 16 CPUs against 2,243 s for the `RUN_CAZY` task.

- 10 genomes of 10 classes through the BFD pipeline with `cazy_mode = 'store'`: all 30 files identical
  (9,156 rows). 97,080 proteins in one chunk: 37 min on 16 CPUs (EPYC Milan), 4.6 GB peak.

Not measured: a run over all genomes, in particular time and memory of `SEQSTORE_PLAN` and the commits
at about 60 million distinct sequences.

## Adding a tool

A tool fits if its result for a protein depends only on that protein, or can be corrected per genome
(as the CAZY E-value is). Write `seqstore_tools/<tool>.py` with a `Renderer` class
(`__init__(args)`, `write(locustag, [(protein_id, payload)], out_dir)`; payload `None` = empty sequence,
`''` = no result) and a `search` command that writes `key<TAB>payload` and an identity JSON. Then copy
`modules/BFD/CAZY_STORE/main.nf`. Verify against per-genome output before use.
