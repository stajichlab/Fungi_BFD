# CHANGES — `refactor_modules` → `main`

Summary of the `refactor_modules` branch (70 commits ahead of `main`, ~213 files
changed) being merged into `main`.

## Highlights

### 1. Monolithic Nextflow workflows decomposed into `modules/` + `subworkflows/`

The previous single-file pipelines (`nextflow/BFD.nf`, `nextflow/funannotate.nf`,
`nextflow/compare_ANI.nf`, `nextflow/query_ANI.nf`, `nextflow/comparative_genomics.nf`,
`nextflow/earlgrey_mask.nf`, `nextflow/phyling.nf` — thousands of lines each) were
retired and replaced with:

- `nextflow/main.nf` — single entry point
- `nextflow/workflows/*.nf` — thin top-level workflow definitions (`BFD.nf`,
  `funannotate.nf`, `compare_ANI.nf`, `query_ANI.nf`, `comparative_genomics.nf`,
  `earlgrey_mask.nf`, `backfill_abinitio.nf`)
- `nextflow/subworkflows/local/*.nf` — reusable stages (`FUNANNOTATE_GENOME_PREP`,
  `FUNANNOTATE_PREDICTION`, `FUNANNOTATE_RNASEQ`, `FUNANNOTATE_ANNOTATION`,
  `ANI_SAMPLES`, `ANI_COMPARE_METHOD`, `ANI_REPRESENTATIVE_SELECT`,
  `BFD_GENOME_STATS`, `BFD_FUNCTIONAL`, `BFD_MERGE`, `PHYLING_ALIGN`,
  `PREPARE_COMPARATIVE`, `CLUSTER_MCL`/`CLUSTER_MMSEQS2`/`CLUSTER_ORTHOFINDER`,
  `INPUT_SETUP`)
- `nextflow/modules/{BFD,ani,common,comparative,earlgrey,funannotate,phyling}/**/main.nf`
  — one process per module (~90 new module files)

`nextflow/lib/SampleUtils.groovy` was dropped in favor of `nextflow/modules/common/utils.nf`
and `nextflow/modules/funannotate/utils.nf`.

Uses nf-schema for parameter and `samples.csv` validation (`nextflow/assets/schema_input.json`).

### 2. ANI (Average Nucleotide Identity) pipeline rework

- `compare_ANI` / `query_ANI` migrated to modules, sharing common comparison
  backends: MASH, skani (updated for the v0.3.x API), sourmash, FastANI.
- Representative-strain selection (`PICK_REPRESENTATIVE_STRAIN`,
  `ANI_REPRESENTATIVE_SELECT`) added to pick one strain per species/cluster for
  downstream annotation-parameter reuse, backed by DuckDB for fast load/query
  instead of SQLite.
- `asmid_filter` plumbed through `ANI_SAMPLES`/`compare_ANI`/`query_ANI` so
  `--asmid` filtering is now respected consistently everywhere.
- **cf93c83** — `ANI_SAMPLES` replaced up to two sequential S3
  `file().exists()` checks per genome with a single directory listing, resolved
  in-memory. Verified live on a phylum-scale run (Basidiomycota, 3173 genomes):
  eliminates 20-30+ minutes of serial S3 round-trip latency before the first
  compare task can start.
- **dc086bc** — Same fix applied to `BFD.nf`: its 8 per-genome input channels
  (pep/cds/gff/genome, including `resolveGenomeFile()`'s asm-stats/BUSCO-genome
  callers) now resolve against a cached `dirIndex(genomeDir)` map instead of
  doing up to three `.exists()` calls per genome. Not S3-latency-bound today
  (`profile_BFD.config` points these dirs at local paths), but `genome_dir`
  already shares `input_clean_genomes`'s S3 convention with the ANI k8s
  profile, so the redundant-stat cost is latent, not hypothetical.

### 3. Ab-initio parameter reuse across strains

- `species_reuse_clusters.py` / `backfill_abinitio_params.py` (new
  `nextflow/bin/` scripts) identify ANI-qualified representative strains per
  species and let related strains reuse trained AUGUSTUS/SNAP/GeneMark-ES
  parameters instead of retraining from scratch (`--share_abinitio_params`,
  `--abinitio_reuse_csv`, `--gene_prediction_shared_abinitio`).
- `pick_representative_strain.py` writes per-species
  `abinitio_reuse_assignments.{species}.csv` with an atomic-write + merge
  strategy to avoid clobbering concurrent runs.
- `FUNANNOTATE_RNASEQ` picks its RNA-seq representative from the same
  `abinitioReuseMap`.

### 4. Nautilus / Kubernetes (k8s) offload pilot for `compare_ANI`

New `nextflow/k8/` directory: RBAC/PVC manifests, head-pod config, staging
scripts (`stage_repo.sh`, `stage_data_ani.sh`), and a split
compute/gather-phase design (`run_ani_compute.nf`, `run_ani_gather.nf`) for
distributing ANI comparison work across the Nautilus (NRP) cluster, plus a
`QUICKSTART.md` cheat sheet and `README_compare_ani.md` documenting
operational gotchas (e.g. the namespace's hard 6h `activeDeadlineSeconds`
pod deadline, S3-vs-PVC-vs-pod-local path handling).

### 5. Test/data cleanup

- Removed ~111k lines of vendored AUGUSTUS species-model binaries
  (`lib/augustus/3.5/config/species/**`) that don't belong in version control.
- Reworked `nextflow/tests/data/**` fixtures (funannotate + ANI stub-run test
  data) and extended `run_test.sh` stub-run coverage to `compare_ani` and
  `funannotate`, including `--asmid` filtering assertions.

### 6. Misc fixes folded in

- Deadlocks and shell-escaping bugs in representative-strain picking fixed by
  moving string construction into Groovy instead of interpolating inside
  `script:`/`shell:` blocks.
- `BFD.nf` genome-stats channels now resolve by ASMID when the
  post-annotation `meta.id` naming convention isn't present (raw/clean
  assemblies), instead of silently dropping genomes.
- `CONCAT_ANI_TSVS` no longer loses the ANI manifest to `collectFile()`
  swallowing it.
- `MERGE_AA_FREQ` / `MERGE_CODON_FREQ` nondeterminism fixed.
- Sample identity threaded through `BFD.nf` as a `meta` map rather than ad hoc
  strings.

## Fixes applied while preparing this PR

- `nextflow/subworkflows/local/FUNANNOTATE_GENOME_PREP.nf` includes three
  modules — `GENOME_CLEAN`, `GENOME_CLEAN_BATCH`, `MASKREPEAT_TANTAN_RUN` —
  whose `main.nf` files existed on disk but had never been `git add`ed, so
  `main.nf` failed to parse from a fresh checkout of this branch. Added them
  to this PR; `nextflow main.nf --help` now parses and runs cleanly.
- `BFD_MERGE.nf`'s run-mode `MERGE_INTERGENIC`/`MERGE_GENE_STATS`/
  `MERGE_ASM_STATS` calls passed `.collect()`-ed channels into `toManifest()`,
  which expects one file per emission; `.collect()` emits a single list
  instead, so `toManifest()` crashed trying to `file()` the whole list
  (`No signature of method: nextflow.util.ArrayBag.getFileSystem()`). Fixed
  by dropping `.collect()`, matching the working `MERGE_AA_FREQ`/
  `MERGE_CODON_FREQ` calls beside them.

## Test status

- `nextflow/run_test.sh` stub-run (BFD test profile) — **passing** as of this
  PR, including the `toManifest()` fix above.
- Real HPCC smoke test of a full `BFD.nf`/`funannotate.nf` run — still
  pending before merge.

## Full commit list

See `git log main..refactor_modules` for the complete 70-commit history.

---

# `main` — 2026-08-26: taxonomy misidentification incident + ANI/representative-picking hardening

Separate, later changeset — not part of the `refactor_modules` PR above.
Full narrative, evidence, and open items: `nextflow/docs/DIVERGENT_REPRESENTATIVE_RNASEQ_PLAN.md`.

## What happened

`FUNANNOTATE_TRAIN` crashed for `Saccharomyces_cerevisiae_KCTC_13826BP`
(PASA assigned 36 of 5,186 transcripts to loci) because that genome had been
picked as the species' shared RNA-seq/ab-initio representative. Root-caused
via NCBI's own ANI-taxonomy check + independent minimap2 alignment: the
genome (`GCA_026225675.1`, "KCTC 13826BP") and a second genome
(`GCA_051107375.1`, "MRD-KRBAY") are **not** *Saccharomyces cerevisiae* —
they are misidentified *Nakaseomyces glabratus* (*Candida glabrata*, NCBI
taxid 5478; 99.93% ANI to *N. glabratus* vs. 87.2%/failing to *S. cerevisiae*).
The representative-picker itself worked exactly as designed (ranked KCTC
1st of 1,308 by BUSCO completeness then N50); the two mislabeled genomes
were the actual defect, not the pick logic. No downstream ab-initio
parameters were corrupted — the pipeline's fail-closed blank-ANI semantics
already prevented that — but the shared RNA-seq training resource was wrong
for the whole species group, and the underlying gap (nothing validates a
representative's *species*, and ANI-group storeDir caches don't invalidate
on membership change) is generalizable, not KCTC-specific.

## Data/curation fix

- `data/curation/overrides.csv`: added `SPECIES_IN`/`GENUS`/`SPECIES`/
  `NCBI_TAXONID` overrides for both `GCA_026225675.1_ASM2622567v1` and
  `GCA_051107375.1_ASM5110737v1`, reclassifying them from *Saccharomyces
  cerevisiae* to *Nakaseomyces glabratus* (taxid 5478, confirmed against the
  local NCBI taxdump via `taxonkit`). `samples.csv` regeneration
  (`scripts/create_samples_file.py --overrides data/curation/overrides.csv`)
  and copying the result into `Fungi_BFD_runs/samples.csv` (a separate,
  non-symlinked copy that Nextflow actually reads at runtime) are still
  **pending** — not yet executed as of this writing.

## Code changes

1. **ANI aggregate `storeDir` → `publishDir`** (the actual bug preventing
   automatic recovery from the above): `nextflow/modules/ani/report/MERGE_ANI/main.nf`
   and `nextflow/modules/ani/report/REPORT_ANI/main.nf` used `storeDir`,
   which only checks output-path *existence* — a species/genus group whose
   membership changed (this incident's reclassification, or any future one)
   would have kept silently serving its pre-change merged ANI table/report
   forever, requiring a manual directory move-aside before every affected
   rerun. Switched both to `publishDir` + Nextflow's normal input-hash
   caching, matching the pattern the pairwise `*_COMPARE` modules
   (`SKANI_COMPARE`/`MASH_COMPARE`/`SOURMASH_COMPARE`/`FASTANI_COMPARE`)
   already used for this exact reason. `REPORT_ANI` previously had **both**
   `storeDir` and `publishDir` on the same path — `storeDir`'s existence
   check silently won regardless, making the `publishDir` vestigial; now
   `storeDir` is removed and `publishDir` is the only cache mechanism.
   Verified via stub-run: pre-fix a second invocation logged
   `[skipping] Stored process > COMPARE_ANI:REPORT_ANI`; post-fix the
   identical invocation shows the process actually executing.
2. **skani divide-and-conquer prefilter** (`nextflow/conf/profile_ANI.config`,
   `nextflow/modules/ani/compare/SKANI_COMPARE/main.nf`,
   `nextflow/subworkflows/local/ANI_COMPARE_METHOD.nf`): a
   mash-prefilter → connected-components → confirmatory-comparison cascade
   already existed for `fastani` (gated behind `fastani_prefilter`) but was
   unreachable for `skani`, the actual production `ani_method`. Added a new
   `skani_prefilter` param (default `false`, independent toggle) and
   extracted the shared prefilter/component-explosion logic into a new
   `PREFILTER_COMPONENTS` subworkflow (not a Groovy closure — Nextflow
   disallows process calls inside closures) that both the `fastani` and
   `skani` branches now call, removing the previous duplication.
   `SKANI_COMPARE`'s signature gained a `batch_tag` (mirroring
   `FASTANI_COMPARE`) so per-component invocations don't collide on
   filename; whole-group calls pass `"full"`, preserving today's behavior
   byte-for-byte when the new flag is off (the default). Validated via
   `-stub-run`: default path unchanged, new path fires the full
   sketch→prefilter→components cascade with no channel/type errors. Opt-in;
   intended for `GENUS`-scale comparisons where a single skani-triangle
   job over an entire (large) genus would be wasted compute, and as
   infrastructure a future genus-scale version of the proactive
   misidentification sweep (below) can reuse.
3. **Proactive dataset-wide misidentification sweep** — new script
   `scripts/find_ani_label_mismatches.py`. Reuses the already-computed
   whole-dataset merged ANI table (`results/ANI/skani/SPECIES/all_pairs_merged.tsv`,
   2,195,284 pairs / 1,770 species groups) to flag any claimed-species group
   whose ANI graph splits into more than one connected component at the
   95% cluster threshold — exactly the KCTC/MRD-KRBAY signature (a 2-genome
   cluster at 0.00% ANI to the 1,305-genome majority), reproduced
   automatically with no training crash needed as a tripwire. Tiers findings
   `HIGH`/`REVIEW` confidence using the existing `ani_outlier_threshold`
   (90%) convention. Zero new Nextflow compute (~10s over the full 23k-genome
   dataset). First run: 170 HIGH-confidence + 240 REVIEW-tier candidates
   across 219 species, including 2 dataset-wide candidates beyond
   KCTC/MRD-KRBAY not yet forensically confirmed (`Candidozyma auris`,
   `Macrophomina phaseolina`) — triage tracked as `todo/TODO_REGISTRY.md` T-030.
4. **Documentation fixes**: corrected two factual errors in
   `nextflow/docs/DIVERGENT_REPRESENTATIVE_RNASEQ_PLAN.md` inherited from an
   earlier draft — `pasaTierFor()` actually lives in
   `FUNANNOTATE_RNASEQ.nf` (not `utils.nf`), with real cutoffs `ANI>=97 ->
   stringent, 90<=ANI<97 -> relaxed, <90/null -> skip` (not the
   `ani_reuse_threshold=99.0` value, which is an unrelated parameter feeding
   `reuse_eligible` in `PICK_REPRESENTATIVE_STRAIN`/`BACKFILL_ABINITIO_PARAMS`).

## Not yet done

- `samples.csv` regeneration + sync to `Fungi_BFD_runs/samples.csv` (data fix
  above).
- Re-running `compare_ani` → `PICK_REPRESENTATIVE_STRAIN` →
  `RNASEQ_PREPARE` → `FUNANNOTATE_TRAIN` for *S. cerevisiae* against a
  correctly-picked representative (candidates identified: `GCA_003277715.1`
  "SX6", the picker-native winner, vs. `GCA_947344615.1`/`GCA_003273825.1`
  for far better `reuse_eligible` coverage — see the plan doc's
  "Remediation representative candidate" analysis for the trade-off).
- `RNASEQ_PREPARE`'s own representative-identity `storeDir` sentinel (Option
  2's original scope) — still design-only.
- Option 1 (representative-path alignment floor) and Option 3 (data-driven
  representative exemption) from the plan doc — still design-only, pending
  expert review per the doc's (now-narrowed) evaluation plan.
- Triage of the 410 candidates from `find_ani_label_mismatches.py`'s first
  run (T-030).

---

# `main` — 2026-08-28: paralogoscope pipeline (wgd whole-genome duplication dating)

New standalone Nextflow pipeline that dates whole-genome duplication (WGD)
events per species using [wgd](https://github.com/arzwa/wgd) (Tiley et al.
2021) inside the `container_wgd2_complete` SIF.

## What was added

- **Pipeline**: `nextflow/workflows/paralogoscope.nf` +
  `nextflow/subworkflows/local/PARALOGOSCOPE.nf` — per-species
  `wgd dmd` (DIAMOND all-vs-all + MCL paralog families) → `wgd ksd`
  (per-family Ka/Ks via mafft + codeml, Ks distribution plots) → optional
  `wgd syn` (i-ADHoRe synteny anchors, gated behind `--run_wgd_syn true`).
- **Modules**: `nextflow/modules/comparative/wgd/{WGD_DMD,WGD_KSD,WGD_SYN}/main.nf`.
- **Final merge** (`MERGE_WGD_KSD`, label 'merge'): after the last `wgd ksd`
  task, globs *all* ks.tsv published so far off disk and streams them into
  `tables/wgd.ks.parquet` (`bin/merge_wgd_ks.py`; 16-column schema — genome +
  species_prefix + pair/family/g1/g2/gene1/gene2/node + N/S/dN/dN/dS/dS/
  alignmentlength/t — zstd; ~0.8–1 GB for the full dataset vs ~45 GB raw) +
  per-genome `tables/wgd.ks.summary.parquet`, following the BFD
  MERGE_*/tablesDir() convention. Disk-globbing (and a completion-only gate)
  makes it wave- and `-resume`-safe: a fully-cached rerun still rebuilds the
  merged table. (`node` = wgd tree-node id the pair was dated at; added so
  the Ks-peak summariser can use wgd's own node-averaged mixture models.)
- **BFD duckdb exposure**: `nextflow/bin/build_BFD_duckDB.sh` gained guarded
  optional tables — `wgd_ks` (indexed on species_prefix/genome) and
  `wgd_ks_summary` (unique on genome) are loaded into `db/BFD.duckdb` only
  when `tables/wgd.ks*.parquet` exist (paralogoscope-run pipelines only);
  plain BFD rebuilds print a SKIP line instead of erroring.
- **Per-genome Ks-peak summary framework** (the "number of duplicates + mean
  Ks of the peaks" ask): `analysis/WGD_PERFORMANCE_ANALYSIS/scripts/{
  wgd_ks_mix_fit.py,build_wgd_ksd_summary.py}` derive
  `tables/wgd_ksd_summary.parquet` + `tables/wgd_ksd_density.parquet` from
  the merged `wgd.ks*.parquet` using **wgd's own mixture models** (the CLI's
  `mix`/`peak` never export component means, so the worker calls
  `wgd.mix.fit_gmm` inside the SIF and captures them). wgd.ks schema gained
  `node` (16 cols) so the node-averaging filter reproduces exact `wgd mix`
  semantics. Validated on the 2-genome synb pair (fits match a direct
  in-container fit; arxii 3 peaks 0.080/1.559/3.500, pasadenensis 4 peaks
  0.053/0.853/2.449/3.766). Full-4,365 execution tracked under T-032.
- **Profile/launcher**: `nextflow/conf/profile_paralogoscope.config` +
  `nextflow/run_paralogoscope.sh` (SLURM submit, **preempt** partition —
  `-A preempt -p preempt`, 8 cpus / 32 GB / 24 h per wgd task).
- **Inputs** follow the BFD structure (`input/cds/{Species_Strain}.cds-transcripts.fa`,
  `input/gff3/` for syn); selection mirrors the other pipelines (`--taxon`,
  `--group`, `--ignore`, `--n_test`). Synthetic test fixtures in
  `nextflow/tests/data/input_wgd/{cds,gff3}`.

## Container/runtime fixes (real-data validation)

- **Workdir symlink staging**: Nextflow stages inputs as symlinks into the
  task workdir pointing at `/bigdata/...`; the SIF originally only bound
  `${PWD},${projectDir},$TMPDIR`, so real (non-`tests/`) inputs failed with
  `Path ... does not exist`. All three modules now bind
  `/bigdata:/bigdata,/rhome:/rhome`.
- **Host user-site shadowing**: the container's Python resolved
  `/rhome/<user>/.local/lib/python3.9/site-packages` before `/opt/conda`, so
  a newer host Biopython shadowed the container's Bio 1.76 (`Bio.Alphabet`
  import error). Fixed with `--env PYTHONNOUSERSITE=1`.
- **OpenMPI env hygiene** (syn): `wgd syn` needs
  `LD_LIBRARY_PATH=/opt/conda/lib` and `SLURM_*/PMI_*` env vars stripped
  inside the container, plus `-f mRNA -a ID` for funannotate-style GFF3s.
  "No anchors found" is a legitimate rc=0 (no `anchors.csv` written); the
  module guard tolerates a non-empty `iadhore-out/anchorpoints.txt` instead.

## Output layout (BFD hash sub-folder convention)

`wgd dmd`/`ksd`/`syn` outputs publish via `storeDir` (BFD-style SHA-1 hash
bucket keyed on the stable LOCUSTAG, 256 buckets), so no per-genome dir
accumulates too many files and reruns reuse stored results:

```
paralogoscope/wgd_dmd/{bucket}/{id}.cds-transcripts.fa.tsv
paralogoscope/wgd_ksd/{bucket}/{id}.cds-transcripts.fa.tsv.ks.tsv
paralogoscope/wgd_ksd/{bucket}/{id}.cds-transcripts.fa.tsv.ksd.pdf
paralogoscope/wgd_syn/{bucket}/anchors.csv
```

Natural wgd filenames (which embed the source cds id) are preserved so a
re-annotated sample can never be served a stale `storeDir` hit — the
staleness hazard BFD's `clearIfStale` machinery exists for is avoided by
construction.

## Test status

- Stub-run 6/6 (dmd×2, ksd×2, syn×2) clean.
- Real-data smoke test (2 Aaosphaeria genomes): `wgd dmd` 2/2 exit 0,
  published TSVs confirmed; `wgd ksd` validated in-container (slow on real
  genomes, still running) — full run proceeds via SLURM.

---

# `main` — 2026-09-01: standalone-Trinity fallback for failed genome-guided assemblies

Motivated by a scan (`Fungi_BFD_runs/do_annotation_asco/find_failed_ggtrinity.py`)
that flagged 62 species where genome-guided Trinity (`RNASEQ_PREPARE`) collapsed to
< 2000 transcripts despite tens of millions of normalized reads — including both
parent species of the `Cryptococcus_neoformans_x_Cryptococcus_deneoformans` hybrid,
whose composite Trinity stayed empty because both real-species inputs were bad.
Usually caused by the representative genome being a poor match for the actual
RNA-seq (an existing fix — `rnaseq_representative_override.csv` /
`scripts/pick_rnaseq_representative_override.py` — tries a *different* reference);
this adds the complementary fix of just running Trinity *without* a reference.

## What was added

- **`nextflow/modules/funannotate/rnaseq/COUNT_TRINITY_TRANSCRIPTS/main.nf`** — cheap
  `grep -c '^>'` transcript count on each species' `trinity-GG.fasta`, no `storeDir`
  (deliberately: adding a new required `storeDir` output to `RNASEQ_PREPARE` itself
  would make every already-cached species look incomplete and force a full
  `funannotate train` re-run pipeline-wide on the next pass).
- **`nextflow/modules/funannotate/rnaseq/TRINITY_STANDALONE/main.nf`** — de novo
  (non-genome-guided) `Trinity --no_normalize_reads` on the species' already-normalized
  reads (`rnaseq_reads/*_norm_{R1,R2,SE}.fastq.gz`); own SLURM profile (`cpus 24`,
  memory escalating 64→128→192 GB, time 48h→72h→96h across retries, `preempt`→default
  queue, `c[01-30]` excluded — same AVX2/SIGILL issue as `RNASEQ_PREPARE`/
  `FUNANNOTATE_TRAIN`). Publishes `${tag}.trinity-denovo.fasta` plus a **relative**
  symlink `${tag}.trinity-GG.fasta -> ${tag}.trinity-denovo.fasta` in the same
  `storeDir`, so downstream consumers (`FUNANNOTATE_TRAIN`,
  `BUILD_HYBRID_COMPOSITE_TRINITY`) need zero changes — they keep reading
  `trinity-GG.fasta` and just get the better assembly.
- **`subworkflows/local/FUNANNOTATE_RNASEQ.nf`** — after `RNASEQ_PREPARE`, every
  species' transcript count is checked and branched: below
  `params.train_min_trinity_transcripts` (reused, not a new param — same guard
  `FUNANNOTATE_TRAIN` already applies, so setting it to 0 disables this fallback too)
  routes to `TRINITY_STANDALONE`; everyone else passes through unchanged. Hybrids need
  no special-casing: `BUILD_HYBRID_COMPOSITE_TRINITY` reads each parent's own
  `trinity-GG.fasta`, so fixing a parent here fixes any hybrid composite built from it
  once rebuilt.
- **`conf/profile_funannotate.config`** — `withName` blocks for both new processes.

## Backfill of the 62 already-failing species

Moved the 59 existing bad `trinity-GG.fasta` files aside to `misc/poor_trinity_gg/`
in `Fungi_BFD_runs/` (one, `Cryptococcus_neoformans`, was already gone; `storeDir`
output missing triggers a fresh `RNASEQ_PREPARE` attempt on next run). Two species —
`Sporisorium_graminicola`, `Tetracladium_sp._T11_2_10C` — were excluded from the
scan/backfill: their read `.fastq.gz` were corrupted (`gzip: unexpected end of file`)
and were deleted by hand rather than backfilled; `Tetracladium_sp._T11_2_10C` turned
out to be genuinely single-end SRA data (`SRR15914105`/`106`, `SINGLE` in
`samples.rnaseq_sra.csv`), not a data-quality problem. `Sporisorium_graminicola` is
separately flagged `SE_trinity` in `rnaseq_blacklist.csv`, so its stale/corrupted R1
file was very likely an orphaned pre-blacklist download artifact rather than a live
bug — a `storeDir`-cache-never-invalidates gap shared with the taxonomy-misID
incident above, not fixed here. Chose to let the 59 backfill species pay for one more
(likely-failing) genome-guided attempt before falling through to
`TRINITY_STANDALONE`, rather than building a separate override-CSV bypass — simpler,
uniform logic for a one-time cost on 59 species.

## Test status

- `nextflow lint` clean on all new/edited files (only pre-existing repo-wide style
  warnings, e.g. discouraged `launchDir` in `storeDir`, already present in
  `RNASEQ_PREPARE`).
- `nextflow config -profile funannotate` resolves both new `withName` blocks.
- Not yet run live on SLURM — pending the next full pipeline pass.


---

# `main` — 2026-10-30: BFD fixes (frequency batches, staleness checks) and cleanup

Commits `a6e6111`..`28a4938` (branch `fix/bfd-staleness-and-channels`, fast-forwarded
into `main`). 26 files, +259/−419 lines.

## Bug fixes

- **`BATCH_AA_FREQ` / `BATCH_CODON_FREQ` skipped almost every batch** (`a6e6111`).
  The storeDir output pattern was `*/*.aa_freq.csv.gz`. storeDir treats a task as done
  when its output pattern matches any file in the store, so after the first genome was
  written every later batch was skipped as "Stored". In the `BFD_function` run that
  started 2026-10-28, 469 of 469 aa batches and 468 of 468 codon batches were logged as
  `[skipping] Stored`, and none were submitted. `genome_stats` held 60 `aa_freq` and 110
  `codon_freq` files, against about 19,500 genomes for the other per-genome stats. The
  pattern now names only the batch's own LOCUSTAGs. `globAnyOf()` handles a one-genome
  batch, because Nextflow matches nothing for a one-item `{X}` glob.
  **Impact:** the next BFD run computes aa/codon frequencies for the missing genomes
  (about 19,000). The run that was active at merge time uses the old code and still
  skips them.
- **antiSMASH and tRNAscan-SE checked only the genome FASTA for staleness** (`4e8855c`).
  A newer GFF3 left old output in place. They now check GFF3 and FASTA.
- **dbCAN CGC had no staleness check** (`4e8855c`). It now checks GFF3 and proteins.
- **`-profile test` failed** with a null `.toBoolean()` (`28a4938`), because the
  `run_eggnog` group of switches was defined only in `profile_BFD.config`. `test.config`
  now defines all tool switches and the TCDB/dbCAN DB dirs.

None of antiSMASH, tRNAscan-SE or CGC is enabled in production, and none of their
output directories exist, so the staleness fixes delete nothing there.

## Cleanup

- `staleGuard()` and `bucketedOutputs()` in `modules/common/utils.nf` replace four guard
  helpers in `BFD_FUNCTIONAL.nf` and the inline copies in `BFD_GENOME_STATS.nf`.
- `workflows/BFD.nf` looks up each genome's pep/cds/gff/dna files once (`inputs_ch`) and
  derives each tool's channel from it. ASMID comes from the samples row, not from a
  separate join. A genome with no assembly file logs one warning, not three.
- `BFD_MERGE.nf`: one `statsManifest()` helper builds the input for the seven
  genome-stats merges in both glob and run mode. The `gatedGlobStats` helper is removed.
- `utils.nf`: removed about 90 lines of commented-out copies of `cleanStrain` /
  `makeSampleTag`.
- 15 modules changed `${SCRATCH:-/tmp}` to `${SCRATCH:?...}`, so a job without `$SCRATCH`
  fails instead of writing to `/tmp`.
- New param `busco_lineages_dir` (default `/srv/projects/db/BUSCO/v12/`, the path that was
  hard-coded in `BUSCO_GENOME` / `BUSCO_PEP`). Added to `nextflow_schema.json`.
- `infernal_sif` pinned to `rnacentral/infernal:1.1.5`. It has the same digest as the
  `:latest` tag used before.
- `nextflow.config` now sets the `telomere_terminal_tolerance = 10` default.
- `BFD.nf` uses `error` instead of `throw new Exception`.

## Recompute impact

Every changed process that takes `meta` is storeDir-cached, so script or hash changes do
not re-run finished results. Only the frequency batches that the bug skipped run again.
In glob mode the aa/codon merges now run only when a batch ran in that run.

## Not done

- Manifest input for the `BFD_FUNCTIONAL` merges, and one generic `MERGE_TABLE` process.
  Any `MERGE_*` script change re-runs that merge once (merges are not storeDir-cached).
  The argument length is estimated at about 600 KB at full scale, under the 2 MB limit.
- Nextflow-managed containers (`container` directive) instead of hand-run `apptainer exec`.
- One combined BUSCO module (the two processes use different labels and resources).

## Test status

- `-stub-run` of the old and new code: identical task lists and output file lists in
  4 variants (`merge_all` true/false × two genome directories; 69 and 81 tasks).
- `-profile test -stub-run` alone: 69 tasks, 0 failed.
- Staleness probe with real files: stale antiSMASH and CGC outputs deleted, current
  output kept.
- Frequency fix: 3 consecutive stub runs on one store (1 genome, then 2, then rerun)
  computed 1, then only the new genome, then nothing.
- Not yet run with the real tools.

---

# `main` — 2026-11-13: BATCH_TELOMERES fails loudly; batch plan test

Branch `telomere-batch`. Follows PR #70 (`d7ea96f`: `FIND_TELOMERES` replaced by the
batched `BATCH_TELOMERES`, `telomere_batch_size = 100`, store `telomeres_v2/`).

## Bug fixes

- **`BATCH_TELOMERES` could store a failed genome as "no telomeres".** The process
  shell is `/bin/bash -l` without `-e`. A genome that failed in the middle of a batch
  did not stop the task: the exit status came from the last genome. Test with a corrupt
  genome 2 of 7: `find_telomeres.py` raised `EOFError` but left a header-only output,
  and the task exited 0 with 7 of 7 files. `coverageCheck` in `MERGE_TELOMERES`
  compares row counts with a minimum fraction, so it does not catch this. The script now
  runs `set -euo pipefail` after `module load biopython`. A failure in any genome fails
  the task. storeDir keeps nothing from a failed task, `errorStrategy` retries it, and a
  later run plans the missing genomes again.

## Other changes

- `telomere_batch_size` added to `nextflow_schema.json` (integer, minimum 1, default 100).
- `nextflow_schema.json`: `telomere_both_ends` default corrected to `true` (matches
  `nextflow.config` since `d7ea96f`).
- `README_BFD.md`: `FIND_TELOMERES` entries changed to `BATCH_TELOMERES`; new row for
  `--telomere_batch_size`; store folder is `telomeres_v2/`.

## Test status

- New `nextflow/tests/test_telomere_batch_plan.py` (with `telomere_plan_probe.nf`) runs
  the real `planFreq()` / `batchFreq()` on 23 fake genomes, batch size 5. Each genome to
  compute is in exactly one batch. Current outputs are skipped and emitted on the cached
  channel. A stale output is deleted and recomputed. An output in the wrong bucket is not
  treated as cached.
- Failure test (batch 1's `.command.sh`, genome 2 of 7 replaced by a corrupt gzip):
  with `set -euo pipefail` exit 1 after 1 file; without it exit 0 with 7 files.
- Nextflow run on epyc, `n_test: 20`, `telomere_batch_size: 7`: 3 `BATCH_TELOMERES`
  tasks (7, 7, 6 genomes; 52.7 s, 2 m 5 s, 8 m 7 s), 0 failed. All 20
  `telomeres.tsv.gz` files are byte-identical (gzip bytes and content) to the
  `FIND_TELOMERES` outputs in `results/genome_stats/telomeres/` from the same code.

---

# `main` — 2026-11-28: telomere short-unit gate (top-unit rule, polarity test for 4-5 bp)

Branch `telomere-gate-top-unit` (worktree `Fungi_BFD_wt_telomere_gate`). Not committed, not run in the pipeline.
Evidence: AAFTF `docs/telomere_step_a/RESULTS.md` (A3), impact check `results/a6.txt`.

## Changes (`nextflow/bin/summarize_telomeres.py`)

- **A gated top unit is replaced by a longer one only with evidence.** If the first candidate (most ends)
  is a gated short unit, the first later candidate of >= 4 bp with >= 5 ends and polarity >= 0.80 becomes the
  top unit. Before, 83 genomes labelled `short_unit_*` had such a candidate (A3). A first version that
  replaced the top unit with any non-gated candidate moved 1,135 genomes, 1,083 of them on weak
  evidence (2-4 ends or polarity < 0.80), so it was narrowed (`results/a6_first_variant_promote_any.txt`).
- **Units of 4 and 5 bp need the polarity test** (`POLARITY_TEST_MAX_LEN = 5`, new `is_short_unit()`):
  `denovo_found` only at >= 5 ends with polarity >= 0.80, else a `short_unit_*` class. Basis: unrelated 4- and
  5-bp units were 8.5% and 8.0% polar (units with >= 5 ends), like 3-bp units (5.9%); the genome's own 5- and 6-bp
  motif units were 98.9% and 99.6% polar. No real 4-bp unit exists in the BFD data to confirm the 4-bp cut.
- 8 new tests in `nextflow/tests/test_summarize_telomeres.py` (9 pass).

## Measured effect on the merged 2026-11-20 data (23,578 genomes)

The old logic reproduces the merged table exactly (0 differ). The new logic changes 511 calls:

| Change | Genomes |
|---|---|
| `short_unit_nonpolar` -> `denovo_found` | 75 |
| `short_unit_polar` -> `denovo_found` | 7 |
| `short_unit_few_ends` -> `denovo_found` | 1 |
| `denovo_found` -> `short_unit_few_ends` | 364 |
| `denovo_found` -> `short_unit_nonpolar` | 64 |

`denovo_found` goes from 4,482 to 4,137. `motif_found` (12,191), `strand_biased_only` and `no_terminal_repeat` do not change.

## To apply

The merged tables are unchanged. `telomere_call` is computed in `MERGE_TELOMERES`, so the tables need a merge
(`force_merges: MERGE_TELOMERES`, as in `params_merge_telomeres_only.yaml`), then a DuckDB rebuild. No finder
re-run is needed: the gate reads the existing per-genome files. Do not run it during a live Nextflow run.
Stats from before and after this change are not comparable.

---

# `main` — 2026-11-28: telomere de novo fixes and polarity test for units of every length

Branch `telomere-balanced-unit-kmer-strand` (worktree `Fungi_BFD_wt_telomere_canonical`), stacked on
`telomere-gate-top-unit`. Not run in the pipeline. The same rules are in AAFTF `aaftf/telomere.py`
(branch `feature/telomere-detection`). Evidence: `analysis/telomere_finder/unit_fix_check/` (`UNIT_FIX_CHECK.md`, `outputs/analysis.txt`,
`outputs/analysis_rule3.txt`).

## Finder fixes (`nextflow/bin/denovo_telomere_repeats.py`)

- **One label for a strand-balanced unit.** `canonical()` gave a unit with equal G+T and C+A counts
  (`CT`/`AG`, `TTAGGGTCAACA`, `CCTT`/`AAGG`) a different label on each strand. The ends were split into two
  units and the polarity was 1.0 by construction. The unit now gets the minimum rotation of both strands
  (`AATGTTGACCCT` is now `AACATTAGGGTC`; `CT` is now `AG`).
- **Strand for the k-mer fallback.** `detect_kmer_runs()` returned the canonical unit, so a fallback end always
  counted as one orientation. It now returns the unit in the strand that covers more bases. Of 3,077 fallback
  ends, 3,008 have runs of one strand only, 61 of both strands, 0 are ties.

## Gate (`nextflow/bin/summarize_telomeres.py`), replaces the 4-5 bp rule above

- `denovo_found` now needs a unit of >= 4 bp at >= 5 ends with polarity >= 0.80, for every unit length
  (`is_supported_unit()` replaces `is_short_unit()`; `POLARITY_TEST_MAX_LEN` is removed).
- New classes for a unit of >= 4 bp that fails: `denovo_few_ends` (< 5 ends) and `denovo_nonpolar`
  (>= 5 ends, polarity < 0.80 or no orientation). The `short_unit_*` classes are again for units of <= 3 bp only.
- The top unit is the first candidate that passes the test; without one, the candidate at the most ends.
- Basis: with the fixes and the 4-5 bp gate, 4,169 genomes were `denovo_found`; 1,184 of them had the unit at
  2 ends in opposite orientations and 1,588 had polarity < 0.80.

## Measured effect (23,578 genomes; fixed finder rerun on the 9,671 genomes it can change)

| Call | Production | New |
|---|---|---|
| `motif_found` | 12,191 | 12,191 |
| `denovo_found` | 4,482 | 1,246 |
| `denovo_few_ends` | - | 3,160 |
| `denovo_nonpolar` | - | 190 |
| `no_terminal_repeat` | 3,676 | 3,635 |
| `strand_biased_only` | 1,190 | 1,158 |
| `short_unit_few_ends` | 1,016 | 1,004 |
| `short_unit_nonpolar` | 736 | 944 |
| `short_unit_polar` | 287 | 50 |

Cost, measured with the motif tract as reference: the de novo call alone in the 12,191 `motif_found` genomes is
`denovo_found` in 6,181 and `denovo_few_ends` in 3,126 (4,477 of the 4,780 genomes with >= 10 terminal motif
tracts are `denovo_found`).

## To apply

Both steps must run again: the de novo finder (labels and polarity change) and `MERGE_TELOMERES`. The stored
`telomere_denovo*.tsv` files have the old labels. Stats from before and after are not comparable.
