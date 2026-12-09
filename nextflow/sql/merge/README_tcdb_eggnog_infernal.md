# DuckDB merge templates: TCDB, eggNOG (and the Infernal overlap view)

Tested 2026-12-09 with DuckDB CLI v1.1.3 and `bin/duckdb_merge.py`.

## Method

Same as `README_agentA.md`: the `merge_<tool>.py` CSV loaded with
`read_csv_auto(sample_size=-1)` is the reference. The new path is
`duckdb_merge.py --sql sql/merge/<tool>.sql` on the same files.
Checks: row count, column names and types, `EXCEPT ALL` in both directions.
Row order was not compared.

Inputs: every 150th TCDB file (39 files) and every 100th eggNOG file (45 files)
from `BFD_function_full/results/function/` in sorted order.

## Results

| Tool | Template | Rows (Python / SQL) | EXCEPT ALL (ref-new, new-ref) | Types equal |
|---|---|---|---|---|
| TCDB | tcdb.sql | 330,930 / 330,930 | 0, 0 | yes |
| eggNOG | eggnog.sql | 435,353 / 435,353 | 0, 0 | yes |

Not tested: the full file set, empty input files, row order, and the Nextflow
module syntax in a real run (`MERGE_TCDB`, `MERGE_EGGNOG` now call `duckdb_merge.py`).
The eggNOG template keeps the same 14 columns as the Python script. It does not
keep `eggNOG_OGs`, `max_annot_lvl`, the KEGG module/reaction/rclass/BRITE/TC fields
or `BiGG_Reaction`.

## Infernal overlap flag

`infernal.sql` keeps the `olp` column. cmscan `--clanin` with `--fmt 2` flags
lower-scoring overlapping hits but still reports them. `v_infernal_hits`
(`sql/bfd_extra_views.sql`) keeps `olp IN ('*','^')`. On 22 genomes (every 130th
file) it kept 5,983 of 8,473 hits. LSU_rRNA_archaea fell from 476 to 7 hits,
LSU_rRNA_bacteria from 447 to 32 and LSU_rRNA_eukarya from 593 to 563.
The meaning of `*`, `^`, `=`, `$` comes from a check on one genome
(Aureobasidium melanogenum TN3-1, 615 hits), not from the Infernal user guide.
