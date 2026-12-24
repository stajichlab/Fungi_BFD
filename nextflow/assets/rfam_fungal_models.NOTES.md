# rfam_fungal_models.tsv: notes

The Rfam families that `RUN_INFERNAL` searches when `infernal_models: fungal` (the default).
The TSV cannot hold comments. Notes are here.

## What it is, and what it is for

**This is a speed choice for fungal genomes.** Rfam 14.5 has 3,934 families. In 4,745 fungal genomes scanned with all
of them, only 338 families ever won a hit. The other families are bacterial, viral, plant and animal RNAs, and
searching them took about 86% of the CPU time.

- Use `infernal_models: full` for anything that is not a fungus: bacteria, hosts, metagenomes.
- It is **one list for all fungi**, not one list per phylum or class. A family seen in any fungus is searched in every
  fungus.
- It cannot find a family that no scanned fungus has. That is why one genome of every new genus gets a `full` scan first.
- "Not in the table" can mean "not searched". The `# Target file:` line at the end of each `.rfam.tblout.gz` names the
  models used: `Rfam.cm` is all models, `Rfam.fungal-<md5>.cm` is this list. Check it before you report that a lineage
  lost an RNA.
- Some listed families are probably false or borrowed matches in fungi (for example CRISPR repeats, animal miRNAs).
  They are kept: the list decides what is searched, not what is true.

Columns: `accession`, `name`, `clan`, `n_genomes`, `n_genera`, `n_phyla`, `n_hits`. Only `accession` is used by the
pipeline. A hit counts when it wins (`inc` = `!` and `olp` = `*` or `^`).

## Evidence

Rfam 14.5, Infernal 1.1.5, `--cut_ga --rfam --nohmmonly`, AMD Milan nodes, December 2026.

**CPU per Mb** (6 genomes, 151 Mb, 8 CPUs): all models 0.159 CPU-hours, fungal models 0.022. The fungal list missed 8 of
1,670 known hits. All 8 were *Saccharomyces* families, because the test list was made without the genus being tested.

**CPUs per genome** (4 genomes, 672 Mb, fungal models, CPU-hours reserved per Mb): 1 CPU 0.022, 2 CPUs 0.039, 4 CPUs
0.044. The hits were identical. 3 of 2,570 known hits were missed, all in *Neocallimastix* (U8 twice, SNORD65).

**Does one list work for a lineage it has not seen?** Each group was hidden in turn, the list was made from all other
scanned genomes, and the hits of the hidden group that it cannot find were counted:

| Hidden | Groups | Hits missed, of 1,227,739 |
|---|---:|---:|
| genus | 775 | 2,974 (0.24%) |
| order | 137 | 6,033 (0.49%) |
| class | 50 | 8,077 (0.66%) |
| phylum | 14 | 45,080 (3.7%; 44,937 of them when Ascomycota is hidden) |

**Why not a list per lineage?** Same test, genus hidden, list made only from relatives:

| List made from | Hits missed |
|---|---:|
| all fungi | 2,974 (0.24%) |
| the same phylum | 6,803 (0.55%) |
| the same class | 20,431 (1.66%) |

## Update

1. `bin/plan_infernal_scan.py` writes a samples CSV with one genome for each genus that has no all-model scan.
2. Run the pipeline on that CSV with `infernal_models: full`.
3. Run `MERGE_INFERNAL`, then rebuild the list from tables that include the new genomes:

   ```bash
   nextflow/bin/select_rfam_fungal_models.py --infernal tables/infernal_rfam.parquet \
       --species tables/species.parquet --out nextflow/assets/rfam_fungal_models.tsv
   ```
4. Review the diff and commit it. The next `fungal` run builds a new model file by itself (its name has the md5 of the list).

Finished genomes are **not** scanned again when the list or the setting changes (`storeDir`). If a new family matters
for them, delete their `.rfam.tblout.gz` files, or scan them for the added families only.

## This version

Made 2026-12-23 from `infernal_rfam.parquet` (4,745 genomes, 775 genera, 14 phyla). Steps 1-3 have not been run for the
genera that had no scan at that time.
