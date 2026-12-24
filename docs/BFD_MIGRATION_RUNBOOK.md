# BFD genome-key migration and relaunch runbook

Written 2026-12-23. Covers the work between the end of the current
`BFD_function_full` run (Slurm 33441191) and a rebuilt DuckDB.

Goal: every genome-level table keys on `LOCUSTAG`, the key the rest of BFD
joins on, instead of the `<out>` tag. Background and reasoning:
[`ADDING_A_BFD_TOOL.md`](ADDING_A_BFD_TOOL.md), section "Give every table the
same genome key".

All counts below were measured on 2026-12-23. Re-measure before acting: the
CGC store was still being written when this was written.

## 1. What needs migrating, and what does not

| Tool | Store on disk | Migration? |
|---|---|---|
| **Infernal** | 4,747 files, `<out>`-named, no write since 2026-12-11 | **Yes** - 4,733 rename, 14 quarantine |
| **dbCAN CGC** | ~15,700 files, `<out>`-named, growing | **Yes**, plus a module change that is not yet written |
| **CAZY** | 24,347 files | **No.** All 24,347 are LOCUSTAG-named (24,344 eight-hex, 3 nine-hex, each confirmed in `samples.csv`). Migrated 2026-11-21. |
| **tRNAscan** | none; `results/trnascan` does not exist | **No.** The module names by LOCUSTAG since PR #150, so it writes correctly from the first genome. `Fungi_BFD_runs/trnascan_archive/` (348 files) sits outside `params.outdir` and nothing in the repo reads it. |
| **TargetP** | none; `results/function/targetP` does not exist | **No.** Already LOCUSTAG plus `storeDir`. The 9,858 files in `results/function/results_oldtargetp` were set aside on 2026-12-19 and are not part of the new store ([`TARGETP_STORE_PIPELINE.md`](TARGETP_STORE_PIPELINE.md) section 7). Needs a full run, not a migration. |

So: Infernal and CGC only.

**tRNAscan is not the source of `gene_trnas`.** That table is built by
`CALC_GENE_STATS` / `bin/build_genestats_table.py` from the funannotate
annotation, and covers 24,353 genomes already. `MERGE_TRNASCAN` produces a
separate `trnascan.parquet`. Running tRNAscan adds a second, independent set of
tRNA calls; it does not fill a gap in `gene_trnas`.

## 2. Order of PR merges

**Already merged, 2026-12-24.** All three prerequisites are in:

1. **#150** - Infernal and tRNAscan name output by LOCUSTAG, plus the migration
   script. This is why the Infernal migration is now required rather than
   optional: `main` names by LOCUSTAG while the store still holds `<out>`
   names, so a relaunch before the migration re-runs all 4,747 scans.
2. **#153** - truncated-scan flagging. The migration script now refuses to
   rename a scan without cmscan's final `# [ok]`. Needed *before* the
   migration, which is why it had to merge first.
3. **#154** - `MERGE_CAZY_CGC` added to `skip_merges`, so no merge run can
   build `cazy_cgc.parquet` with the truncated key.
4. **#152** - Infernal fungal models (338 of 3,934 families, one CPU).

Step 1 of section 3 is therefore unblocked.

**Still to be written:**

5. **CGC LOCUSTAG naming plus its migration** (not yet written). Sites:
   `modules/BFD/CAZY_CGC/main.nf` lines 64, 67, 98, 120, 121, 145 (`m.id` ->
   `m.locustag`, in both the file name and `hashBucketForType`);
   `subworkflows/local/BFD_FUNCTIONAL.nf:405` (`byId('cazy_cgc', ...)` ->
   `byLocustag`, the same call PR #150 changed for Infernal and tRNAscan); `bin/merge_cazy_cgc.py:29`
   (key off the full basename minus `.cgc.tsv.gz`, as `merge_trnascan.py` now
   does).

   **The code change and the migration must land and run together.**
   `RUN_CAZY_CGC` has no `storeDir`; the caller's existence check is what skips
   finished genomes. Renaming without migrating makes that check find nothing
   and re-runs all ~15,700.

   Do **not** switch CGC to `storeDir`. It is batched - one task handles
   `cazy_cgc_batch_size` genomes, each belonging in its own hash bucket - and
   `storeDir` publishes one task into one directory. It would also lose the
   property the manual store exists for: a failed or preempted batch keeps the
   genomes that finished. `RUN_CAZY` and `RUN_ANTISMASH` use the same manual
   per-genome store. CGC is already consistent with them in mechanism; only its
   key is wrong.

**Before the DuckDB rebuild:**

6. **BFD_dashboard** (not yet written). The new merge emits `species_prefix`
   and **drops `genome_out`**, so three things break rather than merely becoming
   redundant:
   - `sql/bfd_extra_views.sql:322` - `v_infernal_rfam_tagged` joins
     `USING (genome_out)`. It also drops 155 of 4,745 genomes today, because it
     requires `STRAIN IS NOT NULL`, so it should be deleted rather than repaired.
   - `bin/atlas/render_views.py:203` - declares the key as
     `('genome_out', 'infernal_rfam.parquet')`.
   - `bin/intron_rfam_join.py` - joins through `genome_out` throughout.

   Not checked: whether DuckDB rejects the view at `CREATE OR REPLACE` or only
   when it is queried. Do not rely on the rebuild failing loudly.

7. **`model_set` column** on `infernal_rfam`. #152 has merged, so its reduced
   model file name (`Rfam.fungal-<md5>.cm`) is now fixed and this can be written. `sql/merge/infernal.sql` drops every `#` line, which is
   where cmscan's footer records `Target file:`, so the table cannot currently
   distinguish a full scan from a fungal-list one. See section 5.

8. **Remove `MERGE_INFERNAL` and `MERGE_CAZY_CGC` from `skip_merges`** in
   `param_files/params_merge_only.yaml:30`, and set `run_infernal: true`. Both
   entries are guards for work in this runbook; neither should outlive it.

## 3. Steps to run

**0. Confirm the field is clear.** `squeue -u $USER` shows no `nxf_bfd_full`
(33441191), and nothing is writing under `results/function/`.

**1. Infernal migration.** #153 has merged, so this is ready to run:

```bash
cd /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD
python3 scripts/one-off/migrate_infernal_to_locustag.py \
    --runs-root /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs --dry-run
# expect: files 4747, MIGRATE 4733, TRUNCATED 14
python3 scripts/one-off/migrate_infernal_to_locustag.py \
    --runs-root /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs --apply
```

Nothing is deleted; the 14 go to `infernal.superseded_<DATE>/TRUNCATED/`, which
no glob reads. The plan is rebuilt from disk each run and every move is skipped
when its target exists, so re-running after an interruption continues safely.

**2. CGC migration** (after item 5 of section 2). Script does not exist yet.

**3. TargetP full run.** Follow [`TARGETP_STORE_PIPELINE.md`](TARGETP_STORE_PIPELINE.md)
section 7: confirm `targetp_store_dir` is empty or absent, launch with
`run_targetp: true`, then read `results/function/targetP_store_reports/*.expand.tsv`
and run again to finish any `incomplete` genome.

Do the section 7.5 audit, and in particular `pigz -t` every new
`*_summary.targetp2.gz`. `publishDir` copies are not atomic. Infernal lost 14
files to exactly this (section 5), and nothing downstream noticed.

**4. Relaunch** with `run_infernal: true`, `infernal_models: fungal`,
`run_cazy_cgc: true`, `run_targetp: true`. The 4,733 migrated Infernal scans
are skipped by `storeDir`; the 14 quarantined ones re-run.

**5. Merge and rebuild.** `run_BFD_merge.sh`, with `MERGE_INFERNAL` and
`MERGE_CAZY_CGC` removed from `skip_merges` **and** the dashboard PR merged
first.

**6. Verify the keys.** For each of `infernal_rfam` and `cazy_cgc`, count
distinct `species_prefix` values that match no `species.LOCUSTAG`. Expect 0.
This is the audit that found `infernal_rfam` resolving for 0 of 4,745 genomes
while every other genome-level table resolved 99.9-100%.

## 4. Why the `<out>` tag is the problem

`<out>` is `makeSampleTag(SPECIES, STRAIN)`: derived, not stable. A taxonomic
rename rebuilds it, the next run writes a new path, and the merge glob reads the
orphan alongside its replacement - two copies of one genome in the table. CAZY
reached 24 such pairs before it moved to LOCUSTAG buckets on 2026-11-21.

A lookup map does not fix this. It hides it, by resolving both copies to one
key. So does recovering the key from file contents. The fix is to name the file
by `LOCUSTAG`, which does not move when taxonomy does.

The second tooth: several mergers cut the file name at its first `.`. Fungal
names carry dots (`sp.`, `aff.`, `cf.`, `nom. nud.`), so genomes sharing a
prefix collapse into one key - 5 collisions over 12 genomes in the 348-file
tRNAscan archive, 202 over 1,260 genomes in the CGC store.

## 5. Two measured failures worth carrying forward

**14 of 4,747 Infernal scans are truncated.** They lack cmscan's final `# [ok]`.
Eleven are exactly 512K - a block boundary, so a truncated write rather than
cmscan being killed - and they are spread across the whole 2026-12-06 to
2026-12-11 run, so this was a recurring failure near 0.3%, not one kill event.
The cause is not established: the work directories are gone and that run wrote
no trace file.

They do not look truncated. The median complete scan holds 217 rows (sample of
40, range 54-1435); three of the 14 hold 1,604 each. No row-count check would
flag them, and they were already in `infernal_rfam.parquet`. List and evidence:
`scripts/one-off/infernal_truncated_20261223.md`.

**The model set is not recorded in the table.** The 4,747 stored scans used all
3,934 Rfam families; #152 makes 338 the default. `storeDir` keys on file
presence and cannot see that change, so it will never redo them.

For the already-scanned genomes this costs nothing measurable: 60 random scans,
18,740 rows, **0** in a family outside the 338. That follows from how the list
was built - only those 338 ever won a hit in those same genomes - and from
`--cut_ga`, whose per-family bit-score thresholds do not move with database
size. The asymmetry is prospective: `full` scans of one genome per new genus
will later introduce families no `fungal` genome can show.

`assets/rfam_fungal_models.NOTES.md` already states the rule - "'Not in the
table' can mean 'not searched'. Check the `# Target file:` line before you
report that a lineage lost an RNA." The merge drops that line, so the rule
cannot be applied from the table. That is what the `model_set` column fixes.
