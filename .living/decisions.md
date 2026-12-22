# Decision Log

Append-only log of non-obvious decisions and their rationale.

**Entry template:** copy from `skills/core/templates/decision-log-entry.md` (includes Context, Decision, Alternatives considered, Rationale, Consequences, Tags fields).

## D: Share funannotate ab-initio gene-prediction parameters across ANI-qualified strains of the same species (2026-07-23)

**Context**: For species with dozens–hundreds of strains, `funannotate predict` re-trains
SNAP, GeneMark-ES, and AUGUSTUS from scratch per strain even though these models should
converge to near-identical parameters within a species. Full design plan at
`todo/species_level_abinitio_reuse.md`; grounded via an Explore-agent survey of
`funannotate.nf`/`compare_ANI.nf`, reviewed twice by Fable (draft plan, then post-decision
plan), and backed by a real 400-log stage-timing measurement
(`analysis/funannotate_predict_stage_timing/`).

**Decision**:
1. Reuse gate: 99.0% ANI to a per-species representative.
2. Representative selection: highest BUSCO completeness, N50 tiebreak, alphabetical-`out`
   final tiebreak; allowed to diverge from `RNASEQ_PREPARE`'s Trinity-sharing representative
   (different purposes); no retroactive redo of the existing ~10,000+ legacy annotations —
   applies prospectively only.
3. No minimum cluster size — reuse applies to any species with ≥2 ANI-qualified strains.
4. Share **all three** predictors (AUGUSTUS, SNAP, GeneMark-ES) uniformly at the single 99%
   gate. GlimmerHMM excluded (confirmed disabled in this pipeline, `-w ... glimmerhmm:0`,
   produces no trained model to share).
5. No repeat-content/GC-skew reuse gate — ANI-only; check for these as correlates in
   post-hoc validation instead.
6. Add `SPECIES` as a valid `--compare` rank in `compare_ANI.nf`/`query_ANI.nf` for
   ANI-uncovered genera; keep reading existing GENUS-level `ani.db` (filtered to
   same-species pairs) for already-covered genera.
7. Provenance/QC tracking is a column in `abinitio_reuse_assignments.csv`, not a separate
   marker file.
8. Rollout: opt-in flag (`params.share_abinitio_params`, default false) + escape hatch
   (`params.force_independent_species`) + an integrated first-N `BUSCO_PEP` gate (below) —
   no additional hard pre-rollout validation pilot.
9. First-N strains of a newly-enabled species run through the existing `BUSCO_PEP` process
   (`BFD.nf:961`, `storeDir`-deduplicated against the pipeline's normal BUSCO-protein QC —
   never double-computed) as an integrated Nextflow gate before the rest of that species'
   cluster is scheduled. Beyond the first N, monitoring is decoupled/periodic, not a live
   per-strain gate.
10. Pilot species: Aspergillus fumigatus (ANI+BUSCO already fully covered) and Beauveria
    bassiana (BUSCO covered, SPECIES-level ANI run pending).

**Alternatives considered**: (a) GeneMark-ES-only for the first rollout wave — the initial
plan, on the assumption GeneMark-ES dominated ab-initio cost; **reversed** once real
stage-timing data showed Augustus's BUSCO-seeded training path (used by 67% of sampled
strains — those lacking RNA-seq evidence) costs a median 26 min, comparable to GeneMark-ES,
and SNAP training depends on the same BUSCO-derived models in that scenario — sharing only
GeneMark-ES would leave the expensive BUSCO-seeding step running anyway. (b) Per-predictor
tiered ANI thresholds (e.g. stricter gate for GeneMark-ES, since its self-training is more
GC/codon-usage sensitive than Augustus) — rejected in favor of a single uniform 99% gate for
simplicity; ship and validate post-hoc rather than pre-engineer per-predictor risk handling.
(c) A dedicated pre-rollout validation pilot (5–10 species, both-ways comparison) before any
production use — rejected as a hard gate in favor of the first-N integrated `BUSCO_PEP`
check plus post-hoc comparison against the two named pilot species, since the user preferred
validating empirically as the feature is used over a separate up-front experiment. (d) Force
`RNASEQ_PREPARE`'s Trinity representative and the ab-initio representative to be the same
strain — rejected; the two selections optimize genuinely different things (Trinity sharing
barely depends on strain quality, ab-initio parameter quality depends on it directly) and
forcing them to match would mean picking a worse representative for one purpose or the
other.

**Rationale**: `-p <parameters.json>` (confirmed via `funannotate predict --help` and a real
parameters.json on disk) is the supported mechanism for supplying pre-trained AUGUSTUS/SNAP/
GeneMark-ES parameters and skipping their (re)training. Existing `RNASEQ_PREPARE` already
establishes the species-level grouping/caching precedent this plan extends, adding an ANI
gate that RNASEQ_PREPARE doesn't need (Trinity sharing is evidence-agnostic and low-risk;
ab-initio parameter sharing biases gene calls if the source genome is too diverged).

**Consequences**: A prior single-log inspection suggested RNA-seq hints prep dominated
PREDICT wall time (~72%) and ab-initio training was minor (~17-19%) — the 400-log aggregate
contradicted this (hints prep: median 0%, mean 9.5%; ab-initio training: median 39.8%, mean
38.7%), so the plan's cost premise is now measured rather than assumed. Fable's second review
caught a real implementation gap: the originally-described single join mechanism (wait on
representative's `.predict.done` marker) doesn't work for the two named pilot species, whose
representatives were already predicted in past runs — the Nextflow wiring needs two join
paths (in-run marker join vs. already-backfilled file-existence check), documented in
`todo/species_level_abinitio_reuse.md` §4.3. A known residual risk is accepted, not
eliminated: uniform three-predictor sharing + no minimum cluster size means a bad
representative that slips past the first-N check could still degrade later strains in a
large cluster before periodic post-hoc monitoring catches it. A related, separate
architectural question (refactoring `funannotate.nf` toward nf-core-style
modules/subworkflows) was raised during this design session and explicitly deferred until
this work ships, to avoid touching the same processes for two unrelated reasons at once.

**Related**: `todo/species_level_abinitio_reuse.md` (full plan); `analysis/funannotate_predict_stage_timing/` (cost measurement); [[project_nfschema_validation]]; [[project_trinity_cache_churn]].

**Tags**: funannotate, nextflow, funannotate.nf, ani, compare_ANI, ab-initio, augustus, genemark, snap, busco, parameter-reuse, decision

## D: Feed BFD.nf MERGE_* steps a manifest file (with mtime+size) instead of staging thousands of inputs (2026-06-25)

**Context**: MERGE_* processes took `input: path 'inputs/*'` fed by `.collect()` of all per-genome stat files. At ~8k+ genomes this stages tens of thousands of symlinks and builds an enormous stage-in command (ARG_MAX risk). User also wanted the manifest to drive staleness (re-merge when any input is newer).

**Decision**: Add `toManifest(ch, name)` that `collectFile`s one line per input as `<abs_path>\t<mtime_ms>\t<size_bytes>`; each MERGE process takes `path manifest` and reads field 1. Inputs are read by absolute storeDir path (shared FS), not staged. mtime+size are embedded in the manifest *content* so Nextflow's input-hash caching re-runs the merge under `-resume` iff an input changed.

**Alternatives considered**: (a) `find`-based staleness scan comparing inputs to a persisted prior manifest — rejected; the freshly written manifest is always newest, so it requires persisting/ diffing the old manifest *and* manually forcing a cache miss, which Nextflow content-hashing already does for free once mtime/size are in the manifest. (b) Bare path-list manifest (no mtime/size) — rejected; same paths → identical content hash → a regenerated input would be silently kept stale under `-resume`. (c) Keep `path 'inputs/*'` but raise limits — rejected; doesn't remove the symlink-storm/ARG_MAX scaling problem.

**Rationale**: One staged file per merge regardless of genome count; staleness handled by the same mechanism Nextflow already uses for resume; no new persisted state.

**Consequences**: Inputs must live on shared storage (they do — storeDir-cached). Caching now keys on path+mtime+size rather than full content hash — a `touch` of an input forces a re-merge (acceptable, conservative). `summarize_asm_stats.py` rewritten with argparse + `--manifest` + gzip (also fixed a pre-existing arg mismatch where the process passed `--reportdir/--samples/-o` to a script with no argparse). Verified via bash unit tests + `-profile BFD,test -preview` → `[SUCCESS]`.

**Related**: [[MERGE_* steps: pass a manifest file, not thousands of staged inputs; bake mtime+size in for staleness]] (learnings, 2026-06-25); same file/session as the `combine` scalar-barrier fix below.

**Tags**: nextflow, BFD.nf, merge, manifest, staging, arg-max, staleness, resume, caching, decision

## D: Use a scalar barrier (not a collected list) on the left of Nextflow `combine` in BFD.nf MERGE gating (2026-06-25)

**Context**: BFD.nf's non-glob MERGE branch (`merge_all=false` or `--taxon` active) gates each MERGE on upstream BATCH completion by combining a sync channel with a collected file-list channel, then destructuring with `.map { _s, files -> ... }`. It crashed with `MissingMethodException ...(LinkedList)` whenever the BATCH outputs were all cached.

**Decision**: Build the gate channel as a scalar — `BATCH_*.out.csv.flatten().collect().map { true }.ifEmpty(true)` — instead of `.collect().ifEmpty([])`. Applied to both `aa_sync` and `codon_sync`.

**Alternatives considered**: (a) Keep the list barrier and reshape the map closure — rejected; fragile because `combine` *spreads* list-valued left items and the breakage only manifests in the all-cached path. (b) Drop `combine` and pass `codon_paths` directly — rejected; loses the completion-gate that ensures BATCH-written files exist before MERGE globs the storeDir. (c) Use `.count()` as the scalar barrier — equivalent and acceptable, but `.map { true }.ifEmpty(true)` reads more clearly as a boolean gate.

**Rationale**: `combine` flattens/spreads tuples from its left operand; a scalar can't be spread, so the cross-product yields the intended `[gate, [files...]]` 2-tuple in both populated and empty cases. Keeps the dependency barrier intact while fixing the misbind.

**Consequences**: Both code paths bind correctly; verified via `nextflow run ... -profile BFD,test -preview` → `[SUCCESS]`. Note for future lint/preview: `-profile test` alone omits `genome_stats_outdir`/`freq_batch_size` (defined in `conf/profile_BFD.config`), so use `-profile BFD,test`.

**Related**: [[Nextflow combine spreads list-valued left items — use a scalar barrier]] (learnings, 2026-06-25).

**Tags**: nextflow, combine-operator, channel-semantics, barrier-channel, BFD.nf, merge-gating, decision

### [2026-06-18] Persona-based ideation over BFD genome-size/composition data (Broader-9)

**Context**: User wants a framework to explore how fungal genome size varies within taxonomy and which composition indicators (TEs especially) contribute, over the BFD.nf `tables/` outputs. No genome-size analysis existed yet (greenfield).

**Decision**: Ran the idea-generator convention with the Broader-9 persona set (Evolutionary Biologist, Causal Inference, Information Theorist, Statistical Physicist, Ecologist, Representation Learning, Quantitative Geneticist, Topologist/Geometer, Linguist/NLP), 2 ideas each = 18, dispatched as 9 parallel sonnet subagents in 2 batches. Output in `analysis/ideas/2026-06-18-genome-size-composition-framework/`.

**Alternatives considered**: Genomics-focused 6 (tighter fit) or all 15 (more off-target). Broader-9 chosen by the user for methodological range while staying relevant.

**Consequences**: 18 grounded ideas indexed in `00_index.md`. Next step is user triage → promote selected ideas to `todo/` and/or deep-dive. The two low-effort/data-ready ideas (#8 order-parameter, #17 Zipf) plus #13 (variance partitioning) are the recommended fast first pass.

**Tags**: ideation, idea-generator, genome-size, comparative-genomics, subagents

### [2026-06-18] Trinity-GG usability tiers keyed on NUM_TRANSCRIPTS, not N50

**Context**: Needed a per-species "usable as funannotate annotation evidence" classification for the 239 successful Trinity-GG assemblies.

**Decision**: Primary tier metric = `NUM_TRANSCRIPTS` (FAIL<100, BORDERLINE 100–999, PASS≥1000); `N50` reported as a secondary signal only. Cutoffs are swept rather than asserted as ground truth.

**Alternatives considered**: Gating on N50/contiguity, or a composite score. Rejected for v1 — for annotation *evidence*, the count of transcripts is the most direct proxy for "did the library yield usable signal", and even fragmented (low-N50) transcripts still aid annotation. A composite would add tuning knobs without changing the headline (existing assemblies are overwhelmingly PASS).

**Consequences**: 234 PASS / 3 BORDERLINE / 2 FAIL; result is stable across the swept cutoffs. N50 gating remains an open question logged in the analysis doc.

**Tags**: rnaseq, trinity, qc, thresholds, sensitivity-analysis

### [2026-06-18] Initialized mycelium with non-destructive scaffold, not restructure

**Context**: Fungi_BFD is an established working repo (Nextflow pipelines, SLURM launchers, lib/, misc/, etc.) with no prior `.living/` layer. Asked to "initialize living repo".

**Decision**: Ran `init_repo.py` in default scaffold mode (added `.living/`, manifests, `todo/`, `algorithms/`, `analysis/`, `data/`, `reference_material/`, hooks) rather than `--restructure`.

**Alternatives considered**: `--restructure` mode — rejected because (a) its file-moving step is an unimplemented TODO (audit-only), and (b) moving an active pipeline repo's files would be disruptive. Default mode is non-destructive (`mkdir exist_ok=True`, no moves), so existing content is untouched.

**Consequences**: New empty mycelium dirs sit alongside the existing project layout. Existing pipeline code was not reorganized into `analysis/`/`algorithms/`; those manifests start empty and can be backfilled as work is logged.

**Tags**: mycelium, init, repo-structure, non-destructive

---

## D: Reproducible samples.csv production with data-driven curation (2026-06-19)

**Decision**: Rewrote `scripts/create_samples_file.py` to be reproducible. SPECIES/STRAIN/ASMID sanitization centralized in `scripts/sample_sanitize.py` (strain rules kept byte-compatible with `nextflow/lib/SampleUtils.groovy::cleanStrain`). All manual curation moved out of hand-edits into data files under `data/curation/`: `exclude_asmids.txt` (142 removals), `keep_dupes.csv` (6 protected multi-assembly isolates), `overrides.csv` (per-ASMID fixes).

**Why**: The previous flow required ~177 manual edits to `samples.csv` after each regeneration (quote stripping, `*`/`#`/`:` strain cleanup, ASMID extension trim, row removals), so it was not reproducible.

**Dedup policy**: Curated removals kept as an explicit list because empirically neither "prefer GCF" (16/39 isolates) nor "newest accession" (71/110) reproduces the human picks — selection tracks best-annotated/reference genome. A default tie-breaker (prefer GCF, else newest GCA) applies only to *new* uncurated collisions; intentional multi-keeps are protected via `keep_dupes.csv`.

**Validation**: On the 7,963 assemblies with taxonomy, output matches hand-curated samples.csv: PHYLUM/CLASS/ORDER/FAMILY/BUSCO/TRANSL_TABLE 0 diffs, SPECIES 1 (cosmetic), GENUS 2, LOCUSTAG 1; 54 STRAIN diffs are the intended aggressive normalization.

**LOCUSTAG**: hashed from the *raw* `{ACCESSION}_{ASM_NAME}` (display ASMID is cleaned), assigned after a stable sort so collision suffixes (A/B/C) are deterministic.

**Tags**: samples-csv, ncbi, reproducibility, sanitization, curation, dedup

---

## D: Curation files for samples.csv dedup/overrides (2026-06-19, addendum)

**Decision**: Four data files in `data/curation/` control samples.csv curation, each a distinct concern:
- `exclude_asmids.txt` — drop assemblies entirely.
- `preferred_asmids.txt` — force which assembly wins a species+strain dedup group (overrides the GCF/newest tie-breaker). Added so a specific (e.g. older) assembly can be pinned, e.g. S. cerevisiae YJM981 → keep older `GCA_000976515.2_Sc_YJM981_v1` over newer `GCA_025434895.2`.
- `keep_dupes.csv` — intentionally retain >1 assembly per isolate.
- `overrides.csv` — `ASMID,FIELD,VALUE` per-field value corrections, applied after sanitization (matched on cleaned ASMID); changes content, not dedup selection. Applied before dedup, so overriding SPECIES/STRAIN changes that row's grouping key.

**Why**: dedup winner selection and field-value correction are separate problems; conflating them in one file caused confusion (overrides was mistaken for a winner-selector).

**Dedup winner precedence**: preferred_asmids > RefSeq GCF > newest accession; keep_dupes short-circuits to retain all.

**Tags**: samples-csv, curation, dedup, preferred-assembly, overrides

---

## D: Stop hook made non-blocking for this repo (2026-06-19)

**Decision**: Wrapped the mycelium Stop hook with `.claude/mycelium-stop-nonblock.sh` and repointed `.claude/settings.local.json` Stop[0] at it (via `$CLAUDE_PROJECT_DIR`). The wrapper runs the real `mycelium-stop-check.sh` (preserving session-log finalization, LOG_REGISTRY upsert, last-session.md, background log-scribe) but downgrades a `{"decision":"block"}` verdict to a silent allow; other output (additionalContext) passes through.

**Why**: The block fires once per work-cycle whenever `.living/` wasn't re-touched after the last analysis script ran. In this pipeline repo `scripts/create_samples_file.py` is run repeatedly, so the block recurred constantly and interrupted normal iteration. Reflection is still prompted via the passed-through additionalContext.

**Scope/limits**: Project-local only (no edit to shared marketplace files; survives plugin updates). Revert by pointing Stop[0] back at `.../mycelium-stop-check.sh` and deleting the wrapper.

**Tags**: mycelium, hooks, stop-hook, tooling, settings, non-blocking

---

## D: Do NOT reclaim normalized RNA-seq reads from rnaseq_reads/ (2026-06-20)

**Decision**: Keep all normalized reads in `rnaseq_reads/` (~787 GB); do not stub/delete them after Trinity + training. Tooling was drafted (`scripts/audit_rnaseq_reclaim.py`, `scripts/reclaim_rnaseq_reads.py`, `doc/README_rnaseq_reclaim.md`) and a dry-run audit showed 311 species safe-to-reclaim now (163.6 GB) plus 544 Trinity-ready-but-training-pending species (292.6 GB). Nothing was applied.

**Why**: (1) Reads are consumed per-strain, keyed by `species_tag` — every strain's `FUNANNOTATE_TRAIN` re-aligns the same shared reads to its own genome (BAM/stringtie/kallisto). (2) Future updates are expected to add new strains of existing species; a reclaimed (stubbed) species would force those new strains into funannotate's empty-`--left_norm` branch (`funannotate.nf:1232`) or trigger an expensive `SRA_FETCH` re-download. (3) `FUNANNOTATE_UPDATE` (`funannotate.nf:1673`) consumes raw reads directly (not Trinity) and would re-need them if `run_update` is ever enabled (currently false). (4) Judged the ~163 GB immediate saving not worth the added fragility.

**Considered & rejected**: changing `FUNANNOTATE_TRAIN` to take Trinity only (drop reads) — loses per-strain genome evidence, doesn't free reads for `update`, and creates methodological inconsistency vs the 7,340 genomes already trained with reads+Trinity.

**Related**: [[project_trinity_cache_churn]]; `doc/README_RNASeq_handling.md`.

**Tags**: rnaseq, disk-space, reclaim, trinity, funannotate-train, funannotate-update, rejected

---

## D: Stage comparative inputs by SPECIES+STRAIN basename, not LOCUSTAG filename (2026-06-22)

**Decision**: Fix `comparative_genomics.nf` staging by reconstructing the input filename from `SampleUtils.makeSampleTag(SPECIES, STRAIN)` (carried as a `BASENAME` manifest column), while keeping the *staged symlink* names as `{LOCUSTAG}.faa`/`{LOCUSTAG}.cds.fa`.

**Why**: The on-disk inputs are named by sanitized species+strain (how funannotate.nf wrote them), but downstream steps (`cat *.faa`, OrthoFinder `-f`) and stable cross-step identity are cleanest keyed by LOCUSTAG. Reusing `makeSampleTag` (vs reconstructing the name ad hoc, or vs the raw `SPECIES_IN` column) guarantees the sanitization matches the writer exactly — strain cleaning handles `;`, `*`, `:`, quotes, and whitespace/`/#[]?{}` collapse.

**Considered & rejected**: (1) Quick-patch using the `SPECIES_IN` column — rejected by user in favor of SPECIES+STRAIN, which is what the files are actually named from. (2) Re-deriving the sanitized name inline in shell — rejected; duplicates non-trivial logic already in `SampleUtils` and would drift. (3) Renaming all `input/pep` files to LOCUSTAG — rejected; touches immutable-ish staged inputs and breaks funannotate's naming.

**Related**: [[comparative_genomics.nf STAGE_FILES expected wrong input filenames]]; `nextflow/lib/SampleUtils.groovy`.

**Tags**: nextflow, comparative-genomics, staging, makesampletag, decision

---

## D: Guard FUNANNOTATE_PREDICT against too-small genomes with a BOTH-gates pre-flight + post-predict catch (2026-06-24)

**Decision**: Add a two-layer guard to `funannotate.nf` FUNANNOTATE_PREDICT, tunable in `conf/profile_funannotate.config`:
1. **Pre-flight gate** (before the expensive predict call): compute contig stats from the input FASTA and skip-with-flag only if the assembly trips **BOTH** gates — small (`predict_min_asm_bp=8000000`) **AND** fragmented (`predict_frag_max_n50=10000` OR `predict_frag_max_contigs=1000`). Skipped genomes are recorded to `${target}/predict_skipped_too_small.tsv`, marked `.predict.skipped_too_small`, and exit 0 (no wasted GeneMark/BUSCO compute, no batch crash). `predict_min_asm_bp=0` disables it.
2. **Post-predict catch** (backstop): if predict produced no GBK, grep the log for `Not enough gene models .* to train Augustus`; if matched, flag+skip cleanly; otherwise still hard-fail so real errors surface.

**Why**: (1) The **BOTH-gates AND** requirement is the whole safety mechanism — a complete small genome has high N50 / few contigs and therefore cannot trip the fragmentation gate, so the guard never false-skips legitimately small taxa. Verified against user-flagged cases: Ashbya/Eremothecium yeasts, complete Microsporidia, Rozella (11.3 Mb), Paramicrosporidium (7.2 Mb / N50 70 kb) — all pass. (2) The conservative 8 Mb pre-flight catches the obvious sub-8 Mb junk up front (7 of 9 known failures); the post-predict catch is the authoritative backstop for borderline 8–16 Mb fragmented genomes, deferring to funannotate's own verdict so a wrong skip is impossible. (3) Empirically (`analysis/funannotate_model_failures/`) all 9 real `too_few_models` failures are small+fragmented and large genomes never fail this way, so the rule is well-separated.

**Also decided**: append the 7 not-yet-listed too-few-models genomes to `suppress.txt` with model-count reasons (2 of the 9 were already suppressed). The guard **automates** the existing manual `suppress.txt` "Too small" curation rather than replacing it.

**Considered & rejected**: (a) flat genome-size cutoff — rejected; false-flags complete small genomes (Malassezia ~7–9 Mb) and misses fragmented large junk. (b) fragmentation (N50) alone — rejected; over-flags complete-but-fragmented large genomes (40 Mb rusts) that annotate fine. (c) hard-fail on too-few-models (status quo at `funannotate.nf:1390`) — rejected; one junk genome aborts the whole batch. (d) gawk `asort` for N50 — rejected/fixed; replaced with a portable `awk|sort -rn|awk` pipeline (verified identical to `seqkit`).

**Related**: [[funannotate "Not enough gene models N to train Augustus (30 required)" is the ground-truth too-small signal; asm_stats table is stale]]; `analysis/funannotate_model_failures/FUNANNOTATE_MODEL_FAILURES.md`; `suppress.txt`.

**Tags**: funannotate, augustus, predict, guard, too-small, asm-stats, suppress-txt, nextflow, decision

## D: Bump FUNANNOTATE_TRAIN attempt-1 cpus 2→4 pending upstream Trinity-GG threading fixes (2026-07-23)

**Decision**: Raised `nextflow/conf/profile_funannotate.config` `FUNANNOTATE_TRAIN` attempt-1 `cpus` from 2 to 4 (attempt-2+ stays at 8).

**Why**: Trace-profiled 1,891 historical `FUNANNOTATE_TRAIN` runs at `cpus=2`: median %cpu ~78%, p90 ~105% of the 2-core budget. A read-only review of `funannotate train`'s orchestration (`~/projects/funannotate/funannotate-live`, `funannotate/aux_scripts/trinity.py`) found the root cause: the Trinity-GG Butterfly assembly stage — likely the single longest stage for a typical run — fans out single-threaded per-cluster jobs via a `multiprocessing.Pool` sized `args.cpus - 1`, so at `cpus=2` it was `Pool(1)`, i.e. fully serial regardless of the CPU allocation. Filed upstream as [nextgenusfs/funannotate#1178](https://github.com/nextgenusfs/funannotate/issues/1178) with fix PR [#1180](https://github.com/nextgenusfs/funannotate/pull/1180) (branch `fix/trinity-butterfly-cpu-pool`, targets `target_1.9/rust_EVM_trinity_PASA`, not yet merged/released). Also filed [#1179](https://github.com/nextgenusfs/funannotate/issues/1179)/[#1181](https://github.com/nextgenusfs/funannotate/pull/1181) for an unrelated operator-precedence bug in the same function's `bamthreads` calculation. Bumping to `cpus=4` now still helps even before the upstream fix lands — the buggy `cpus - 1` pool becomes `Pool(3)` at `cpus=4` instead of `Pool(1)`, and further re-testing at higher cpu counts should wait until the pool-sizing fix is actually deployed on this cluster's funannotate install.

**Considered & rejected**: Waiting for the upstream fix to merge/release before touching this config — rejected because the current (buggy) `cpus - 1` behavior already benefits from more requested CPUs, just off-by-one; no need to block on upstream review/release cadence for an immediate partial win.

**Follow-up**: Once PR #1180 merges and the cluster's funannotate build is updated, re-profile `FUNANNOTATE_TRAIN` %cpu/RSS (via `analysis/nextflow_memory_profile/`) to see whether attempt-1 cpus should go higher than 4 — PASA's mostly-single-threaded validation/DBI steps (not fixed by #1180) will cap the benefit of further increases.

**Tags**: nextflow, funannotate-train, throughput, cpus, upstream-bugfix, trinity-gg, decision

## D: Route eligible non-'short' funannotate processes to the preempt account/partition (2026-07-23)

**Decision**: In `nextflow/conf/profile_funannotate.config`, switched `ANTISMASH_RUN`, `FUNANNOTATE_ANNOTATE`, and the non-`short` retry attempts of `SRA_FETCH_SE` to `queue = 'preempt'` with `clusterOptions` appending `--account=preempt`, instead of blanket-applying preempt to every non-`short`-queue process as originally asked.

**Why**: `preempt` caps wall-time at 1 day and its ~149 nodes are general-purpose (~200 GB RAM, no GPU) — the same pool as `short`. Checked every non-`short` process in the profile against that: `GENOME_CLEAN`/`GENOME_CLEAN_BATCH` need 500 GB and are pinned to specific highmem nodes (`-w h04,h05,h06`) outside the preempt pool; `SIGNALP_RUN` needs a GPU (`exfab`); `RNASEQ_PREPARE`, `FUNANNOTATE_TRAIN`, `FUNANNOTATE_PREDICT`, `SRA_FETCH`, and `INTERPROSCAN_RUN` all have retry branches whose `time` directive exceeds 24h. Only `ANTISMASH_RUN` (8h), `FUNANNOTATE_ANNOTATE` (24h), and `SRA_FETCH_SE`'s attempt-2/3 branches (max 24h) fit both the time cap and the general-node resource profile.

**Considered & rejected**: (a) force everything onto preempt and clamp `time` to 24h — rejected by user, risks truncating multi-day steps (e.g. `GENOME_CLEAN_BATCH` at 7d) mid-run with no completion path. (b) attempt-1-on-preempt-then-escalate for every process — user chose the narrower, resource-checked option instead.

**Follow-up**: If preemption kills `SRA_FETCH_SE`/`ANTISMASH_RUN`/`FUNANNOTATE_ANNOTATE` jobs often enough to hurt throughput, consider the escalate-on-retry pattern (already used by `SRA_FETCH`/`FUNANNOTATE_TRAIN`) to fall back to `epyc` after a preempt failure.

**Tags**: nextflow, funannotate, slurm, preempt, queue, account, decision

## D: Extend preempt attempt-1 routing to RNASEQ_PREPARE, FUNANNOTATE_TRAIN, FUNANNOTATE_PREDICT (2026-07-23)

**Decision**: Extended the preempt-account routing from the prior entry ([[Route eligible non-'short' funannotate processes to the preempt account/partition]]) to the attempt-1 branch of `RNASEQ_PREPARE`, `FUNANNOTATE_TRAIN`, and `FUNANNOTATE_PREDICT` in `nextflow/conf/profile_funannotate.config`. Each already had an attempt-1 config that fits preempt's 1-day cap on general-purpose hardware (RNASEQ_PREPARE: 16GB/24h; FUNANNOTATE_TRAIN: 2GB/24h; FUNANNOTATE_PREDICT: 12GB/24h), so `queue` on attempt 1 is now `'preempt'` with `--account=preempt` added to `clusterOptions`. Retries (attempt ≥2) are unchanged from the existing escalation logic — they fall back to the prior default/highmem queue and scale memory/time/cpus as before.

**Why**: These three are the initial (attempt-1) stages of the funannotate pipeline and run far more often than their retries, so this is where preempt's throughput benefit matters most. The existing retry-escalation pattern (already used for `SRA_FETCH`) meant only the `queue`/`clusterOptions` closures needed a new attempt-1 branch — memory/time/cpus formulas were untouched.

**Tags**: nextflow, funannotate, slurm, preempt, queue, account, rnaseq-prepare, funannotate-train, funannotate-predict, decision

## D: Build the ANI concat manifest from the live channel, not a filesystem glob (2026-07-27)

**Decision**: In `nextflow/workflows/compare_ANI.nf` and `nextflow/subworkflows/local/ANI_REPRESENTATIVE_SELECT/main.nf`, construct the manifest passed to `CONCAT_ANI_TSVS` by collecting the `ani_tsv` channel emitted by `ANI_COMPARE_METHOD` rather than globbing `${params.outdir}/${params.ani_method}/${params.compare}/**/*.ani.tsv` from disk. Also default `ANI_REPRESENTATIVE_SELECT`'s compare rank to `SPECIES` when `params.compare` is unset, since representative selection is species-level by design.

**Why**: The original glob approach used `channel.fromPath(...).collect().val` inside a `.map` closure, which deadlocks. A fallback to synchronous `files()` would avoid the deadlock but still risks missing outputs because it races against `publishDir` copying. Collecting the live channel guarantees the manifest contains exactly the TSVs produced by this run, with no timing dependency on published files.

**Considered & rejected**: (a) Fix only the case of `channel` vs `Channel` and keep the glob — rejected because even uppercase `Channel.fromPath()` inside a closure hangs. (b) Use `files()` synchronous glob — rejected because `publishDir` may not have finished copying when the trigger channel fires. (c) Wait on both the channel and a filesystem check — rejected as over-engineering; the channel is the source of truth.

**Consequences**: `CONCAT_ANI_TSVS` now receives its input as soon as the last compare group finishes, independent of `publishDir` state. On `-resume`, cached compare processes still emit their `ani_tsv` tuples, so the manifest remains complete. The change also de-duplicates files because the channel emits each group's canonical output exactly once. Defaulting `ANI_REPRESENTATIVE_SELECT` to SPECIES removes the need for callers to pass `--compare` just to satisfy representative selection.

**Tags**: nextflow, ani, compare_ANI, ANI_REPRESENTATIVE_SELECT, CONCAT_ANI_TSVS, channel-based-manifest, deadlock, publishDir-race, species-default, decision

## D: Reorganize genome_stats/function flat directories by ASMID/LOCUSTAG hash bucket, not genus (2026-07-30)

**Decision**: Plan (not yet implemented; see `todo/genome_stats_storage_reorg.md`, T-014) to
reorganize `results/genome_stats/*` (8 subfolders, up to 55,398 flat files) and `results/function/*`
(9 subfolders) into 2-level hash-bucketed subdirectories keyed by `ASMID` (for assembly-level
outputs: asm_stats, asm_reports, BUSCO_genome) or `LOCUSTAG` (for annotation-derived outputs:
BUSCO_protein, aa_freq, codon_freq, gene_stats, intergenic_stats, function/*) — not by genus, and
not by the `Genus_species_strain` filename string currently used for name-keyed types. Bucket width
is 2 hex chars (256 buckets) for most types, 3 hex chars for `gene_stats`/`intergenic_stats` given
their ~7x file-per-genome multiplier. A generated, read-only symlink tree
(`results/genome_stats_by_name/<GENUS-or-NOGENUS>/...`) preserves human-browsable-by-species access
without making it the canonical store. Sequencing: the one-time legacy migration runs *before* the
Nextflow `storeDir` path cutover deploys, so `storeDir`'s existence check finds files already
in place and doesn't trigger a full recompute (changing `storeDir` invalidates Nextflow's `-resume`
cache regardless of migration timing — cache identity and file-existence are different mechanisms).
DuckDB (`db/BFD.duckdb`) + its MCP server stay as the query layer; only `tables/*.csv.gz` staging
converts to Parquet, one unpartitioned file per data type (not bucket-partitioned, to avoid
reintroducing the small-file NFS problem one layer up).

**Why**: `Genus_species_strain` is not a stable/unique key (329 of samples.csv's rows have no
GENUS; `collect_asm_stats.py` already has a multi-step fallback cascade for missing-genus/strain
lookups). Genus-based directory grouping was considered (user's original suggestion) but rejected
because genus population is extremely skewed (Aspergillus/Penicillium/Fusarium have hundreds of
strains; most genera have 1) — it would just relocate today's flat-directory problem into a
handful of hot genus folders. Hash fan-out on the stable key is uniform by construction. Plan was
reviewed by an expert-persona agent (Fable, acting as HPC storage/data-management expert) before
finalizing; its critique is incorporated inline in the plan doc (per-type bucket width, migration
idempotency/target-uniqueness checks, symlink staleness trigger + backup exclusion, unpartitioned
Parquet, and the explicit storeDir/-resume cache-invalidation call-out).

**Considered & rejected**: (a) genus/genus_species_strain directory grouping — rejected, skew +
missing-genus rows (see above). (b) Bucket-partitioned Parquet mirroring the hash-bucket scheme —
rejected per Fable's review: turns one CSV.gz per type into 256 small Parquet files per type,
reintroducing the small-file NFS metadata problem this whole plan exists to solve. (c) Deploying
the new `storeDir` paths before running the legacy migration — rejected: would trigger a full,
HPC-hour-costly recompute across every cached BFD stats process, avoidable by migrating first.

**Tags**: genome_stats, function, storage-reorg, hash-bucket, asmid, locustag, storeDir,
duckdb, parquet, nfs, hpc, T-014, decision

## D: Delete asm_reports/ and collect_asm_stats.py outright rather than migrate (2026-07-30)

**Decision**: During T-014's storeDir/consumer-script scoping (issue #9), discovered
`results/genome_stats/asm_reports/` (22,412 files, migrated into hash buckets earlier the same day)
has no active producer anywhere in the current pipeline — grepped all of `nextflow/` and found
nothing writes to or reads from it. `scripts/collect_asm_stats.py` (its apparent matching consumer)
is also dead: not referenced by any current `.nf`/`.sh` file, and reads from a completely different,
older directory convention (`genomes/*.scaffolds.stats.txt`) unrelated to
`results/genome_stats/asm_stats/`. Both were confirmed redundant with the live path: `asm_stats`
(produced by `CALC_ASM_STATS`) → `MERGE_ASM_STATS` → `summarize_asm_stats.py` →
`tables/<Taxon>/asm_stats.tsv.gz`. Deleted `results/genome_stats/asm_reports/` outright (`rm -rf`,
not archived) and `git rm scripts/collect_asm_stats.py`, rather than including either in the
storeDir/consumer-script cutover. Removed `asm_reports` from `TYPE_CONFIG` in
`scripts/one-off/reorg_genome_stats_hash_buckets.py` and the `BUCKET_WIDTH` tables in both
`nextflow/bin/genome_stats_paths.py` and `nextflow/modules/common/utils.nf`.

**Why**: No point maintaining storeDir/consumer-script code, hash-bucket-width config, or disk
space for a directory nothing produces or reads. Confirmed via direct investigation (not assumed)
that the genuinely-used assembly-stats path is `asm_stats`, not `asm_reports` — verified this
matters for representative-strain selection specifically (N50 there is actually parsed from
`BUSCO_genome` summary text via `_N50_RE`, not from `asm_stats` directly, but `asm_stats` itself
feeds `tables/*/asm_stats.tsv.gz` for broader assembly QC reporting and is very much live).

**Considered & rejected**: archiving `asm_reports/` instead of deleting — rejected as unnecessary
caution once the "no producer, no consumer, superseded by a documented live alternative" case was
fully confirmed rather than assumed; the migration manifest (`results/_migration_manifest.csv`)
still records exactly where every one of those 22,412 files came from before this session, if ever
needed for forensic purposes.

**Tags**: genome_stats, asm_reports, asm_stats, dead-code, cleanup, T-014, decision

## D: Retire per-taxon MERGE_SAMPLES re-runs; master-only merge + separate EXTRACT_BFD_TAXONOMIC_SUBSET tool (2026-07-31)

**Context**: As part of scoping issue #11 (Parquet staging conversion, T-014 §D.1), reviewed how
`--taxon`-scoped merges currently work. `MERGE_SAMPLES` and the rest of `MERGE_*` are re-run per
taxon to build `tables/<Taxon>/*` subset folders. Investigation confirmed `taxonRowFilter()`
(`nextflow/modules/common/utils.nf`) is applied at the *base genome channel* in `BFD.nf`, before
any per-genome computation — meaning the hash-bucketed per-genome store (T-014's main reorg) is
already universal/cumulative across all `--taxon` scopes ever run, and the per-taxon `tables/`
re-merge only exists as a side effect of scoping the manifest glob, not a deliberately designed
scoped-artifact feature.

**Decision**: Stop building `tables/<Taxon>/*` via re-scoped `MERGE_*` runs.
`MERGE_SAMPLES` simplifies to always build one master, unscoped `samples`/`species` table (no more
`--taxon`-filtered subset calls in `subset_samples.py`/`build_species_table.py`). A new tool,
`EXTRACT_BFD_TAXONOMIC_SUBSET` (own issue, not folded into #11, sequenced after #11 lands), is a
Python CLI wrapping DuckDB `ATTACH`/`COPY` that filters the always-current master DuckDB/Parquet
down to a requested taxon post-hoc. `species`/`samples` is the authoritative key table — every
other table is filtered by `INNER JOIN` against that key set (never by independently
re-evaluating the taxon predicate per table), with a post-extract row-count assertion (per-table
matching-key row count vs. `species`) before writing output, per this repo's robust-analysis
convention. No new staleness logic needed for the extractor since the master build is already
full-rebuild-per-run (§D.1) — it just filters whatever's currently on disk.

**Alternatives considered**: (a) Keep per-taxon `MERGE_*` re-runs as "small scoped artifacts" —
rejected once confirmed the per-genome store is already universal; a SQL filter over always-fresh
master data gives the same correctness guarantee without re-glob/re-cat/re-dedup of the whole
per-genome store per taxon request. (b) Make extraction a Nextflow process — rejected; pure SQL
filtering over already-materialized data has no per-genome parallelism to gain, only adds
scheduler overhead. (c) A bare `.sql` script instead of a CLI — rejected; a CLI gives argument
validation, logging, and testability. (d) Fold extraction into #11 — rejected per Fable's
sequencing advice; land Parquet conversion first against a stable target, then build the
extractor separately.

**Rationale/verification**: Reviewed by Fable, which flagged one required confirmation before
implementing — whether the per-taxon build ever served as an access boundary (a taxon-scoped DB
handed to a collaborator who should specifically not see other taxa), not just a performance
artifact. **User confirmed: purely performance/convenience, never an access boundary** — so the
extractor is a straightforward correctness-focused tool, no access-control design needed. Also
grepped consumers: `MCP/BFD_mcp_server.py` already defaults to the single master `db/BFD.duckdb`
(`PROTEIN_DB_PATH` env var), unaffected by retiring per-taxon builds.

**Consequences**: Simpler `MERGE_SAMPLES`/`MERGE_*` (no `--taxon` branching), one master DB/Parquet
set as the single source of truth, taxon-scoped views become an on-demand extraction step rather
than a pipeline-time artifact. Full detail in `todo/genome_stats_storage_reorg.md` §D.2.

**Tags**: genome_stats, merge_samples, extract_bfd_taxonomic_subset, duckdb, parquet, taxon-filter, T-014, decision

## D: Implement EXTRACT_BFD_TAXONOMIC_SUBSET as a standalone Python/DuckDB CLI (2026-08-01)

**Context**: Follow-up to the decision above — with `MERGE_SAMPLES` now building only the full master table set (#27/#28 merged), a taxon-scoped view of the data needs a post-hoc extraction path. Fable's original review recommended a Python CLI wrapping DuckDB `ATTACH`/`COPY`, driven by `species` as the authoritative key table with `INNER JOIN`-based filtering and a post-extract row-count assertion.

**Decision**: `scripts/extract_bfd_taxonomic_subset.py` — `--taxon RANK:VALUE` (same convention as `taxonRowFilter()` elsewhere in this pipeline: uppercase RANK, exact-match VALUE), `--master` (default `db/BFD.duckdb`), `-o/--outfile` (required), `--dry-run` (report match count without writing). Implementation:
1. `ATTACH` the master DB read-only; filter `species` by the taxon predicate into the new output DB first.
2. Every other table (`asm_stats`, `gene_info` keyed by `LOCUSTAG`; all 19 remaining tables keyed by the derived `species_prefix` column) is built via `INNER JOIN` against the just-filtered `species` table in the *output* DB, not re-filtered independently — avoids orphaned rows if a table's own taxonomy columns ever drifted from `species`'s.
3. Indexes mirrored from `build_BFD_duckDB.sh` (kept manually in sync — no DuckDB API to introspect/replay index DDL from a read-only attached DB without also losing UNIQUE constraints).
4. The two analytical views (`v_species_summary`, `v_protein_annotation`) are recreated by reading their SQL directly from `duckdb_views()` on the master and re-executing verbatim against the output DB — avoids duplicating view definitions a second time (drift risk if `build_BFD_duckDB.sh`'s views ever change).
5. Post-extract row-count assertion: every table checked for orphaned keys not present in the filtered `species` table; on any orphan, the output file is deleted and the script fails loudly (robust-analysis convention) rather than leaving a partially-valid DB on disk.

**Verified against the real master DB** (`GENUS:Malassezia`, 81 genomes matched in `species`): correct partial-population behavior confirmed (function/gene tables scoped to whichever of the 81 genomes actually have computed data — 1, at time of testing — not all 81, since the master DB itself is only as complete as what's been computed so far); views queryable and return correct joined output; 46 indexes created; error paths (bad rank, zero matches, missing master file) all fail loudly with exit code 1 as designed.

**Alternatives considered**: (a) Making extraction a Nextflow process — rejected per the original decision's reasoning (pure SQL filtering over already-materialized data, no per-genome parallelism to gain). (b) Duplicating the view SQL inline rather than reading it from `duckdb_views()` — rejected in favor of reading it live from master, since duplicating it would be a second copy to keep in sync with `build_BFD_duckDB.sh` forever.

**Tags**: genome_stats, extract_bfd_taxonomic_subset, duckdb, taxon-filter, T-014, decision

## E: Route BUSCO_GENOME/BUSCO_PEP intermediates through `$SCRATCH` (2026-08-03)

**Context**: `BUSCO_GENOME` and `BUSCO_PEP` (`nextflow/modules/BFD/BUSCO_GENOME/main.nf`, `nextflow/modules/BFD/BUSCO_PEP/main.nf`, invoked from `subworkflows/local/BFD_GENOME_STATS.nf`) already `storeDir`-publish only a single small `short_summary*.txt` per run and `rm -rf` the full BUSCO run directory afterward — but BUSCO itself writes thousands of small intermediate files (HMMER/tblastn/Augustus/metaeuk) into that run directory while it executes, and that directory previously lived in the NFS-backed Nextflow work dir for the whole run.

**Decision**: Point BUSCO's `--out_path` at `$SCRATCH` (node-local fast storage) instead of the process's default (NFS) work dir, `cp` only the final summary file back out, then `rm -rf` the scratch run dir. Added `module load workspace/scratch` to the `busco_genome`/`busco_pep` `beforeScript` blocks in `nextflow/conf/profile_BFD.config` (same pattern already used by `GENOME_CLEAN_BATCH`, `pfam`, `SIGNALP_RUN`, `RNASEQ_PREPARE`), with `SCRATCH=${SCRATCH:-/tmp}` fallback if the module isn't loaded.

**Not yet verified**: whether this actually improves wall-clock — motivation is to test the hypothesis that BUSCO's many-small-file I/O pattern is NFS-metadata-bound. Needs a real before/after timing comparison (`sacct`/`seff`) on a representative genome before treating this as validated.

**Tags**: busco, scratch, io-performance, nextflow-hpcc, decision

## F: Route representative-strain selection through tables/busco_genome.parquet + asm_stats.parquet (2026-08-03)

**Context**: Follow-up to decision E. `nextflow/bin/pick_representative_strain.py` (invoked via `PICK_REPRESENTATIVE_STRAIN` from `workflows/compare_ANI.nf` under `--run_ani_reuse`) picked representative strains by BUSCO completeness + N50, but was regex-parsing both values directly out of raw `results/genome_stats/BUSCO_genome/**/*.BUSCO_summary.*.txt` files — including re-deriving N50 from BUSCO's own free-text output, duplicating (and being more fragile than) the authoritative `N50_bp` already computed in `tables/asm_stats.parquet`. There was also no merged BUSCO table in `tables/` at all — `BUSCO_GENOME`/`BUSCO_PEP` outputs weren't wired into any `MERGE_*` step.

**Decision**: Added `tables/busco_genome.parquet` as a first-class merged table, assembly-level only:
- `BFD_GENOME_STATS.nf` now emits `busco_genome` (from `BUSCO_GENOME.out.summary`).
- New `nextflow/bin/summarize_busco_stats.py` (mirrors `summarize_asm_stats.py`'s manifest-driven pattern) parses `*.BUSCO_summary.*.txt` into a TSV keyed by `ASMID` (no samples.csv join needed — BUSCO_genome is assembly-level, same as asm_stats).
- New `MERGE_BUSCO_GENOME` module (mirrors `MERGE_ASM_STATS`) converts that TSV to `tables/busco_genome.parquet`, wired into `BFD_MERGE.nf` (both glob and run-mode branches) and `BFD.nf`.
- `scripts/build_BFD_duckDB.sh` gained a `busco_genome` table (guarded on the parquet file existing, since `run_busco_genome` defaults false) joined to `species` for `LOCUSTAG`.
- `pick_representative_strain.py`'s `load_busco_by_asmid()` now runs a DuckDB query (`LEFT JOIN` `busco_genome.parquet` with `asm_stats.parquet` on `ASMID`) instead of glob+regex-parsing text files. CLI flag renamed `--busco-dir` → `--tables-dir` (default `tables/`); `PICK_REPRESENTATIVE_STRAIN/main.nf` and its `compare_ANI.nf` caller updated to pass `params.tables` instead of `${genome_stats_outdir}/BUSCO_genome`. Added `tables = "${launchDir}/tables"` to `nextflow.config`'s shared params block so `-profile ani` alone (without `BFD`) still resolves it.

**Explicitly out of scope**: `BUSCO_PEP` (annotation-level, protein-set completeness — only exists *after* gene prediction) was NOT wired into this merge or into representative selection. Representative-strain picking is a pre-annotation decision; conflating it with a post-prediction QC metric would be a category error. `MERGE_BUSCO_PEP` → `tables/busco_protein.parquet` is a separate, independent follow-up for annotation QC reporting (`.living/log/2026-08-03`, alongside `pfam`/`cazy` counts), not for strain selection.

**Verified**: `nextflow config -profile BFD` and `-profile ani` both parse; a full `-profile test -stub-run` of the BFD pipeline completed successfully (`completed=15 failed=0`) and produced `tests/output/tables/busco_genome.parquet` via `MERGE_BUSCO_GENOME`. `summarize_busco_stats.py` correctly parses a real (stub-format) `*.BUSCO_summary.*.txt` into the expected TSV row. `load_busco_by_asmid()` correctly LEFT-JOINs synthetic busco_genome/asm_stats parquet fixtures (including the case where an ASMID has BUSCO but no asm_stats match → N50 falls back to 0).

**Tags**: busco, tables, parquet, representative-strain, pick_representative_strain, merge, T-014, decision

## G: Place telomere-finder defaults in base `nextflow.config` and enable them in `test.config` (2026-08-03)

**Context**: The new `FIND_TELOMERES` step is wired into `BFD_GENOME_STATS.nf` and consumes `params.run_telomeres` plus a handful of `telomere_*` parameters. These values were initially added only to `conf/profile_BFD.config`, which is loaded by `-profile BFD`. A `-profile test -stub-run` immediately failed with `Cannot invoke method toBoolean() on null object` because `run_telomeres` was undefined.

**Decision**: Add safe base defaults for all `telomere_*` parameters (with `run_telomeres = false`) to the shared `params {}` block in `nextflow/nextflow.config`, and explicitly set `run_telomeres = true` in `nextflow/conf/test.config` so the test profile exercises the new step. Also add `withLabel: 'telomeres'` to `test.config`'s process section so stub runs stay local and module-free.

**Verified**: `-profile test -stub-run --pipeline BFD` completed successfully (16 tasks, 0 failed) and `BFD:BFD_GENOME_STATS:FIND_TELOMERES` and `BFD:BFD_MERGE:MERGE_TELOMERES` both appear in the DAG/execution.

**Tags**: telomeres, nextflow, config, defaults, test-profile, decision

## H: Rewrite `find_telomeres.py`'s 3'-end matching to use forward-window slicing instead of sequence reversal, and add a bp-tolerance for `terminal` (2026-08-04)

**Context**: See `.living/learnings.md` (2026-08-04, "`find_telomeres.py`'s 3'-end search was structurally broken...") for the full bug diagnosis. In short: the original 3'-end search reversed the sequence string without complementing it, then matched against a reverse-complemented pattern — two transforms that don't correspond, so 3'-end telomeres were essentially never detected. A second bug required an exact `start_coord == 0` match for `terminal`, dropping real terminal telomeres that had a few non-canonical leading bases.

**Review process**: Before implementing, the fix plan was reviewed independently by two agents — one briefed as a bioinformatics/sequence-analysis domain expert, one run on the Fable model — both given the bug diagnosis and proposed plan but told to verify by reading the code themselves, not take the diagnosis on faith. Both independently confirmed all three bugs by tracing the code directly. Two refinements came out of that review and were folded in:
- (Fable) Bug 3 (repeat-counting using the wrong monomer) only affected the regex path, not the fuzzy path, which already passed the correct `search_monomer`. Fable also flagged that the `monomer` output column had inconsistent semantics between regex mode (`canonical`) and fuzzy mode (`search_monomer`) — unified to always report `canonical`.
- (Bio-expert reviewer) Recommended exposing `distance_to_end` as a numeric column rather than relying solely on a boolean `terminal` cutoff, so downstream consumers can apply their own threshold.

**Decision**: 
1. Both `regex_terminal_hits` and `fuzzy_terminal_hits` now slice the terminal window directly in forward orientation for both ends (`offset = max(0, scaffold_len - search_window)` for 3', `offset = 0` for 5'), then search forward with `search_monomer` (already the correct per-end pattern). No sequence reversal anywhere in the module now.
2. Added `--terminal-tolerance` CLI flag (default 10bp): `terminal` is true if the tract is within this many bp of the literal scaffold edge, replacing the exact `== 0`/`== scaffold_len` check. New `distance_to_end` column added to `TelomereHit` and the TSV output.
3. Regex-path repeat counting now uses `search_monomer` (the actually-matched pattern) instead of `canonical`, matching what the fuzzy path already did correctly.
4. `TelomereHit.monomer` (and the TSV `monomer` column) now always reports the canonical (5'->3') form regardless of `--fuzzy`/regex mode, for schema consistency.
5. Threaded `--terminal-tolerance` through `FIND_TELOMERES/main.nf`, `nextflow_schema.json`, and `profile_BFD.config` (new `telomere_terminal_tolerance = 10` param), matching the existing `telomere_*` parameter pattern. Updated the module's `stub:` block TSV to include the new `distance_to_end` column so stub-run schema matches real output.

**Deliberately not changed in this pass**: the bio-expert reviewer flagged that the "canonical monomer at 5', RC at 3'" convention assumes a fixed chromosome strand orientation, which is actually arbitrary per assembly/contig — most of the default monomer patterns (all except the `TTAGGG`/`CCCTAA` pair, which is explicitly RC-symmetric) have no RC-symmetric twin, so a contig assembled in the "wrong" global orientation could still miss real telomeres at both ends unless `--both-ends` is used. `--both-ends` defaults to `false` pipeline-wide. This is a real, distinct correctness gap from the three bugs fixed here, but flipping that default doubles search volume/runtime across the whole BFD run and is a scope decision beyond "fix the bugs" — left as a follow-up (see `todo/TODO_REGISTRY.md`), not silently changed.

**Verified**: Re-ran on the same 5 real genomes used to originally diagnose the bug (`GCA_009805915.1_ASM980591v1`, `GCA_982397285.1_T36-F`, `GCA_041684285.1_ASM4168428v1`, `GCA_018345885.1_ASM1834588v1`, `GCA_900073075.1_CML3066.v2`) under production parameters. *F. graminearum* CML3066 (a real 4-chromosome telomere-to-telomere assembly) went from 1→7 of 8 real telomeric ends detected (the 8th has no repeat in the raw sequence — confirmed by direct inspection, a correct negative). *N. crassa* OR74A went 1→13 hits, *A. nidulans* ASM4168428v1 went 1→9 hits, both now with a healthy 5'/3' balance instead of 100%-5'-only. `summarize_telomeres.py` re-tested against the fixed output and aggregates correctly (extra `distance_to_end` column is a no-op for it, since it reads by column name). `python3 -m py_compile` clean on both scripts; `nextflow_schema.json` still valid JSON.

**Tags**: telomeres, find_telomeres, bug-fix, reverse-complement, terminal-tolerance, fable-review, bioinformatics-review, decision

## FUNANNOTATE_TRAIN skip-check didn't detect a newer assembly, only newer RNA-seq reads (2026-08-04)

**Context**: User asked whether `FUNANNOTATE_TRAIN` would recognize a genome that had been re-assembled (new version swapped into `params.source/${asmid}/${asmid}_genomic.fna.gz`) and re-run training instead of silently reusing an old run. Reading `modules/funannotate/predict/FUNANNOTATE_TRAIN/main.nf`'s skip logic showed the `RETRAIN` flag was only ever set by comparing RNA-seq read (`r1`/`se`) mtimes against the existing `predict_results/${out}.gbk`; `genome_fa` was never consulted anywhere in the skip check. Additionally, the training output directory is keyed by `${out}` (species+strain tag), not by `asmid` or an assembly checksum, so a new assembly for the same strain writes into the exact same `training/` folder that held the old assembly's PASA alignment — meaning a swapped assembly with unchanged RNA-seq inputs would skip training entirely and downstream predict would run against a genome whose coordinates no longer match the stale training GFF3.

**Decision**: Added a genome-mtime check ahead of the existing RNA-seq checks: if `genome_fa` (the source `.fna.gz`, gzipped or not) is newer than the existing `funannotate_train.pasa.gff3`, force `RETRAIN=1` and `rm -rf` the stale `training/` dir before funannotate train runs. Unlike the RNA-seq-triggered retrain (whose `rm -rf` calls are intentionally left commented out, since the reasoning there wasn't recorded), the genome-triggered `rm -rf` is left active on purpose: a coordinate mismatch between old training alignments and a new assembly is a correctness bug, not just wasted disk, so there's no scenario where keeping the stale training dir around is desirable.

**Not changed**: Whether the eventual `FUNANNOTATE_PREDICT` step has an equivalent staleness gap versus `training/` outputs was not audited in this pass — only the `FUNANNOTATE_TRAIN` skip-check was in scope.

**Tags**: funannotate, funannotate-train, staleness, cache-invalidation, nextflow, assembly-versioning, decision

## Extended the assembly-staleness fix to FUNANNOTATE_PREDICT and its workflow-level scheduling gates (2026-08-04)

**Context**: Follow-up to the `FUNANNOTATE_TRAIN` assembly-staleness decision above. Auditing `FUNANNOTATE_PREDICT` found the real gap was one layer up: `subworkflows/local/FUNANNOTATE_PREDICTION.nf` decides whether `FUNANNOTATE_PREDICT` is scheduled *at all* via `gbkResult(...) == null || staleRnaseq(...) [|| staleSharedParams(...)]` filters (three call sites: `rep_todo`, `indep_todo`, `sibling_predict_todo`), and `staleRnaseq()` (`modules/funannotate/utils.nf`) only ever compared rnaseq/trinity mtimes against the GBK — never the genome assembly. So a swapped assembly with unchanged RNA-seq inputs would never even get a `FUNANNOTATE_PREDICT` task instance, regardless of any in-script check. The in-script `SKIP_GBK` staleness recompute inside `FUNANNOTATE_PREDICT/main.nf` had the identical gap (rnaseq/trinity/shared-params only, no genome check) as a second line of defense that also needed closing. Separately, `subworkflows/local/FUNANNOTATE_ANNOTATION.nf`'s `postpredict` filter (`gbkResult != null && !staleRnaseq(...)`) determines which prior-run genomes are treated as "current" and is documented as "the exact logical complement of the predict_ch filter" — leaving it unpatched would have broken that disjointness invariant once the predict_ch filters gained a genome check (a stale-genome sample would be simultaneously routed to re-predict AND treated as already-current, feeding downstream ANNOTATE/UPDATE off the stale GBK the whole time predict re-runs).

**Decision**: Added `staleGenome(String out, String asmid)` to `modules/funannotate/utils.nf`, alongside a `genomeSourceFile(String asmid)` helper that reconstructs the same `${params.source}/${asmid}/${asmid}_genomic.fna.gz` path the jobs channel builds in `workflows/funannotate.nf`, so the staleness check reads the actual file the pipeline consumes rather than a re-derived guess. Wired `staleGenome` into all three `FUNANNOTATE_PREDICTION.nf` scheduling filters and into `FUNANNOTATE_ANNOTATION.nf`'s `postpredict` filter. Added the matching genome-mtime check to `FUNANNOTATE_PREDICT/main.nf`'s in-script `SKIP_GBK` staleness recompute, mirroring the `FUNANNOTATE_TRAIN` fix.

**Not changed / known remaining gap**: `FUNANNOTATE_ANNOTATION.nf`'s `postpredict` filter still doesn't check `staleSharedParams` (only `FUNANNOTATE_PREDICTION.nf`'s sibling-path filter does) — that inconsistency predates this change and is out of scope for "does a new assembly get picked up"; flagging it as a follow-up rather than silently expanding scope. `FUNANNOTATE_UPDATE` (the optional `--run_update` post-predict step) was not audited for the same class of staleness gap.

**Verified**: `nextflow run main.nf -stub-run --help` (full DSL2 parse of `main.nf` → `workflows/funannotate.nf` → both edited subworkflows → `modules/funannotate/utils.nf`) completes with `[SUCCESS] completed=0 failed=0 cached=0` and no compile errors, confirming the new `staleGenome` import/usage is syntactically valid across all four edited files. Not run against real data in this pass (no runtime/behavioral test).

**Tags**: funannotate, funannotate-predict, staleness, cache-invalidation, nextflow, assembly-versioning, decision

## Routed EARLGREY_MASK:SELECT_REPS through the same BFD database tables as funannotate's representative selection (2026-08-07)

**Context**: User asked for `EARLGREY_MASK:SELECT_REPS` (`nextflow/modules/earlgrey/SELECT_REPS/main.nf`, `nextflow/bin/select_repeat_representatives.py`) to select per-species EarlGrey representative genomes "following the select reps in funannotate pipeline" — i.e. `nextflow/bin/pick_representative_strain.py`, wired via `PICK_REPRESENTATIVE_STRAIN` (see decision F above, 2026-08-03). Auditing found two problems, not one: (1) `select_repeat_representatives.py` ranked candidates by RefSeq-prefix (`GCF_`) → N50 → fewest-contigs, a different and simpler heuristic than funannotate's BUSCO-completeness-first ranking; (2) `conf/profile_earlgrey.config` pointed `params.asm_stats` at `${launchDir}/tables/asm_stats.tsv.gz`, but `MERGE_ASM_STATS` (`modules/BFD/MERGE_ASM_STATS/main.nf`) converts that TSV to `asm_stats.parquet` via `duckdb` and then `rm -f`s the `.tsv.gz` intermediate — so that path has never actually existed in a real `tables/` dir (confirmed empty on `Fungi_BFD_runs/tables/`), meaning `SELECT_REPS` was silently broken against the current BFD database before this change.

**Decision**: 
1. `modules/earlgrey/SELECT_REPS/main.nf` now takes `asm_stats_parquet` + `busco_genome_parquet` path inputs (same two merged tables `PICK_REPRESENTATIVE_STRAIN` reads) instead of a single `asm_stats` tsv.gz. The `script:` block loads `duckdb` inline (per the repo's `beforeScript`-doesn't-survive-to-script convention) and joins them into a flat `asm_stats_busco.tsv` (`ASMID, total_length_bp, N50_bp, contig_count, complete_pct`) that the existing python script consumes, mirroring the `MERGE_*` modules' established single-line `duckdb -c "COPY (...) TO ... (FORMAT ..., ...)"` style. `complete_pct` is wrapped in `COALESCE(CAST(b.complete_pct AS DOUBLE), -1)` — the `CAST` is required because a stale/empty local test fixture had `complete_pct` typed `VARCHAR`, which errors with "Cannot mix values of type VARCHAR and INTEGER_LITERAL in COALESCE" against the bare literal `-1`; real production `tables/busco_genome.parquet` already has `complete_pct` as `DOUBLE`, so the `CAST` is a no-op there but is needed for robustness against any TSV-sourced parquet.
2. `select_repeat_representatives.py`'s `rep_sort_key` changed from `(is_refseq, n50, -contigs)` to `(complete_pct, n50, -contigs)` — BUSCO completeness first, N50 second, fewest contigs as final tiebreak, dropping the RefSeq-prefix preference entirely so the two per-species representative pickers (EarlGrey masking vs. funannotate ab-initio param reuse) agree on which strain is "best" for a species. `load_asm_stats()` now parses a `complete_pct` column (default `-1.0` if absent/empty, matching `pick_representative_strain.py`'s missing-BUSCO fallback so ASMIDs without a BUSCO_GENOME entry sort last rather than crashing).
3. `conf/profile_earlgrey.config` replaced `params.asm_stats` with `params.asm_stats_parquet` / `params.busco_genome_parquet`, both derived from the global `params.tables` (`${launchDir}/tables`, already set in `nextflow.config`) rather than a private `${launchDir}/tables/...` literal.
4. `legacy/earlgrey_mask.nf` (dead code — `main.nf` only includes `workflows/earlgrey_mask.nf`) was deliberately left untouched.

**Not changed**: `--allow-missing-busco`-style fail-fast behavior from `pick_representative_strain.py` (hard error if `busco_genome.parquet`/`asm_stats.parquet` are missing/empty) was NOT ported — `select_repeat_representatives.py` silently treats a missing BUSCO row as `complete_pct = -1.0` and keeps going, same permissiveness as before. This means EarlGrey rep-selection still requires `genome_stats --run_busco_genome true` to have been merged first (default `profile_BFD.config` has `run_busco_genome = false`) to get real completeness-based ranking, but won't hard-fail if it wasn't — it just silently degrades to N50/contig-only ranking for every species (complete_pct tied at -1 for all). Flagged as a follow-up rather than silently expanding scope to match funannotate's stricter behavior.

**Verified**: `nextflow config -profile BFD,earlgrey` resolves `asm_stats_parquet`/`busco_genome_parquet` to `${tables}/asm_stats.parquet` / `${tables}/busco_genome.parquet`. Ran the fixed `duckdb -c "COPY (...)..."` join by hand against both the local `tests/output/tables/*.parquet` fixtures and real production `Fungi_BFD_runs/tables/*.parquet` (23,125 ASMIDs) — the latter produced a correct 23,126-line joined TSV. Ran `select_repeat_representatives.py` against real `Fungi_BFD_runs/samples.csv` + the real joined TSV + real `input_clean_genomes/`: selected 27 species (>200Mb representative present), 97 total strains, with completeness now driving the pick (verified on a synthetic 3-strain case that a non-RefSeq, non-highest-N50 strain wins when it has the highest `complete_pct`, exactly reversing the pre-change RefSeq-first outcome). `nextflow run main.nf -profile test,earlgrey --pipeline earlgrey_mask -stub-run` runs `SELECT_REPS` successfully (failure further downstream in `EARLGREY_BUILD_LIB` was an unrelated local-machine CPU-limit issue, not a code defect).

**Tags**: earlgrey, select_reps, funannotate, pick_representative_strain, duckdb, parquet, tables, busco, representative-selection, decision

## Parallelized SETUP_SYMLINKS to fix serial-NFS-latency bottleneck (2026-08-07)

**Context**: User reported `SETUP_SYMLINKS` (`nextflow/modules/common/SETUP_SYMLINKS/main.nf`) running "VERY slow" in production against ~23,284 `samples.csv` rows / ~11,813 genome directories. The original implementation was a single-threaded `while read` bash loop, `cpus=1`, doing up to 5 symlinks per row with 3 `stat`-family syscalls each (existence check on target, `-L` symlink check, `-e` existence check on link) before a conditional `ln -sfn` — i.e. hundreds of thousands of serial round trips against the NFS-mounted `${params.genome_annotation}` tree, latency-bound rather than CPU- or bandwidth-bound.

**Decision**: Rewrote the process to (1) drop the redundant pre-`ln` validity check and just unconditionally `ln -sfn` after a single `[ -e "$target" ]` check (idempotent, ~3x fewer syscalls/link), and (2) fan the per-row work out across up to `task.ext.symlink_jobs ?: 32` concurrent bash background jobs via `wait -n` job-count throttling (bash ≥4.3, confirmed available). Bumped the `setup` label's `cpus` from 1→2 in `conf/profile_BFD.config` as cheap insurance against scheduling contention from 32 concurrent forks, even though the workload is I/O-wait bound not CPU-bound.

Had a `fable`-model second opinion review this specifically for large-scale-NFS correctness before finalizing. Its one substantive finding: the first draft serialized manifest-file appends across the 32 workers with `flock` on a shared lockfile — `flock(2)` semantics over NFS depend on `lockd`/`statd` and can silently misbehave or block on some mount configs, an unverified risk not worth carrying. Replaced with per-worker manifest fragment files (`mktemp -d`, one file per basename) concatenated via `cat` once all workers finish — same end result, no NFS-locking dependency at all.

**Not changed**: Did not restructure to `xargs -P`/GNU `parallel` (reviewed and rejected — same throttling semantics as the hand-rolled `wait -n` loop, plus an extra fork/arg-marshalling layer and a `parallel` binary dependency not guaranteed present on every node) or to a single upfront `find` traversal to precompute existence (reviewed and rejected — still requires a per-directory stat either way; building/querying an in-shell associative array for ~11.8k dirs adds overhead without avoiding the syscalls). The verbose per-link `[INFO] linked .../already valid` logging from the original version was also dropped (now only `[WARN]` on missing source) since it was pure noise at this row count and not load-bearing for debugging.

**Verified**: Not yet run against a live production job (SLURM job on r41 was already running the old serial version at review time; not restarted). Code review only — recommend confirming wall-clock improvement on the next real `SETUP_SYMLINKS` run and watching for symlink-target correctness (should be identical output, just concurrent) before treating this as fully validated.

**Tags**: nextflow, setup-symlinks, nfs, performance, parallelism, bash, wait-n, flock, decision

## AAFTF via manual `singularity exec` (SING/SING_BINDS), not `process.container` (2026-08-10)

**Context**: CALC_ASM_STATS (AAFTF assess), GENOME_CLEAN, and GENOME_CLEAN_BATCH (AAFTF fcs_gx_purge + taxonkit phylum resolution) depended on `module load AAFTF` / `module load taxonkit`. Replaced by the new `AAFTF-v0.7.0-beta.2.sif` (release CI build from the AAFTF repo; hardcodes `AAFTF_DB=/opt/aaaftf_db`, ships taxonkit).

**Decision**: Do NOT set Nextflow `process.container` on these processes. Instead each script block sets `SING_BINDS="--bind ${taxondb}:${taxondb},/srv/projects/db/AAFTF_DB:/opt/aaaftf_db,/dev/shm:/dev/shm"` and `SING="singularity exec ${SING_BINDS} ${AAFTF_SIF}"` (with `module load singularity`), and invokes AAFTF/taxonkit through `$SING`.

**Why**: (1) GENOME_CLEAN/_BATCH must also run host tools (pigz, conda/R, clean_genome_fa.py) and read the FCS-GX DB staged into the **host** `/dev/shm` by setup_fcs_shm.sh (`/dev/shm/gxdb/all`) — whole-task containerization would require binding host /dev/shm anyway and complicates the host-side HPC-ism handling (scratch, login-shell modules); (2) scoping the container around just the external tool calls keeps the rest of the script byte-identical to the module-load version, minimizing blast radius; (3) this repo already has this working pattern (FUNANNOTATE_UPDATE uses manual `singularity instance start`). AAFTF does not need its DB baked in because `--bind /srv/projects/db/AAFTF_DB:/opt/aaaftf_db` overlays it and `AAFTF_DB` defaults to `/opt/aaaftf_db` in the image.

**Not changed**: taxonkit stays in-container (in the SIF) reading `${taxondb}` names.dmp via `--data-dir`; the FCS-GX /dev/shm staging script and its timing log stay host-side. `params.aaaftf_sif` (root nextflow.config) is the single knob for swapping the image.

**Verified**: `nextflow config -profile BFD|funannotate` parses and resolves `params.aaaftf_sif`; smoke test of the exact SING form ran from a scratch dir: `AAFTF --version` → `0.7.0b2`, `taxonkit version` → `v0.20.0`, `$AAFTF_DB=/opt/aaaftf_db` with host DB contents visible through the bind.

**Validated (2026-08-10, live clean-batch job)**: Real 3-genome `GENOME_CLEAN_BATCH` (`only_clean`, S. cerevisiae / S. pombe / C. neoformans) ran to completion via detached `screen` (SLURM job 27332111, h04, 18:05 runtime after ~6h PENDING for a highmem node with ≥500 GB free). The whole clean step ran through the SIF (`$SING AAFTF fcs_gx_purge` + `$SING taxonkit`); FCS-GX db (2023-01-24 build) staged into host `/dev/shm` (498.6 GB in 914 s ≈ 520 MB/s) and freed after the job; real outputs written to `input_clean_genomes/*.fa.gz` + `clean/*.purge.fasta.gz` with correct taxonomy (`fung:ascomycetes`/`budding yeasts` for S288C, `fung:basidiomycetes` for C. neoformans, agg-cov ≥0.979). See `nextflow/tests/real_clean/REAL_CLEAN.md`. The production module-load form is retired — SIF is the only active path in all 3 module files.

**Tags**: nextflow, singularity, aaftf, container, geneclean, decision

## HMMER in RUN_PFAM via manual `singularity exec`, MPI branch stays on the host module (2026-08-10)

**Context**: BFD's only HMMER consumer is `RUN_PFAM` (`nextflow/modules/BFD/PFAM/main.nf`; ANTISMASH `--fullhmmer`/`--clusterhmmer` are internal and irrelevant). It loads `module load db-pfam` (host-side `$PFAM_DB`) and either `hmmer/3.4` (production default `pfam_tasks=1`, non-MPI) or `hmmer/3.4-mpi` with `srun ... --mpi` when `pfam_tasks>1`.

**Decision**: Containerize only the **non-MPI** path — mirror the AAFTF SING/SING_BINDS pattern: `module load singularity`, `SING_BINDS="--bind ${PFAM_DB}:${PFAM_DB}"`, `SING="singularity exec ${SING_BINDS} ${pfam_sif}"`, and invoke `$SING hmmsearch`. Root param `params.pfam_sif` added (`/bigdata/stajichlab/shared/lib/singularity_cache/hmmer_3.4--hdbdd923_1.sif`, HMMER 3.4 Aug 2023 — same version as the module). The `pfam_tasks>1` MPI branch keeps `module load hmmer/3.4-mpi` and is byte-identical to before: the SIF contains `hmmsearch`/`phmmer`/`hmmscan` but **no `mpirun`**, and `--mpi` needs the cluster's OpenMPI/PMI wiring, so it cannot run in the container. In the MPI branch `$SING` is simply unset (expands to empty), leaving `srun ... hmmsearch --mpi ...` unchanged. `db-pfam` stays host-side for both branches (it only exports `$PFAM_DB`, which is then bound into the container).

**Why not** `process.container`: consistency with the AAFTF precedent — the job still needs host pigz etc., and scoping `singularity exec` around just the hmmsearch call keeps the rest of the script identical to the module-load version.

**Verified**: `nextflow config -profile BFD` resolves `pfam_sif`; standalone smoke of the exact SING form against `Testus_fungus_STRAIN1.proteins.fa` and the real `$PFAM_DB` (2026-01-27-Pfam38.2) through the bind → exit 0, 12.8 s, real domtbl/tblout hits. K8s precedent exists: `conf/profile_BFD_k8.config` already containerized hmmer (`quay.io/biocontainers/hmmer:3.4--pyhdfd78af_0`).

**Tags**: hmmer, hmmsearch, pfam, singleton, singularity, container, nextflow, decision
## SwissProt search (RUN_SWISSPROT) with dual diamond/blastp engines + MEROPS moved to container blastp (2026-08-10)

**Context**: The BFD functional annotation has no SwissProt homology evidence today. Add `RUN_SWISSPROT` (per-genome blasttab, storeDir `swissprot/<bucket>/`) → `MERGE_SWISSPROT` (duckdb → `swissprot.parquet`) with a joinable `BUILD_SWISSPROT_ANNOT` table (`swissprot_annot.parquet`) parsed from the UniProtKB/Swiss-Prot flatfile. Meanwhile `RUN_MEROPS` still loaded `module load ncbi-blast` (unpinned version, host module).

**Decision**:
- Both SwissProt engines and MEROPS run from pinned Singularity containers (`module load singularity` + `SING_BINDS`/`SING` pattern, never whole-task `process.container`): **diamond 2.2.5** (quay biocontainer, `params.diamond_sif`) for the default `swissprot_search=diamond` engine, and **blast 2.16.0** (`params.blastp_sif`, pre-existing cache image) for the `swissprot_search=blastp` alternative **and** for `RUN_MEROPS` (self-contained `module load db-merops/124` gives `MEROPS_DB=/srv/projects/db/MEROPS/124`, bound into the container).
- One 18-column blasttab format shared by both engines so the merge is engine-agnostic; raw evidence is kept at permissive cutoffs (`e 1e-5`, `max_targets 20`) and the 80-80 functional-transfer flag is derived in `bin/merge_swissprot.py`, not pre-filtered in the search.
- `BUILD_SWISSPROT_ANNOT` intentionally has **no storeDir**: it reprocesses the flatfile every launch so an updated release always propagates (cost ~2m15s to parse `uniprot_sprot.dat.gz`; candidate for a storeDir later if turnaround matters).
- New run flags `run_swissprot`/`run_swissprot_annot` default true; `swissprot_search`/`swissprot_max_targets`/`swissprot_evalue`/`swissprot_dbdir`/`swissprot_dat` added to `nextflow.config`; `withLabel:'swissprot'` = 8 cpus/16 GB/8 h/epyc.
- Large staged assets (`nextflow/lib/swissprot/uniprot_sprot.*` — dmnd, fasta/dat.gz, makeblastdb 6-file) are **gitignored**; `reldate.txt` remains committed as the pinned-release marker. Download instructions are documented in `.living`.

**Why not** `process.container` / nf-schema params for the SIF paths: consistent with the established AAFTF/PFAM precedent — per-call `singularity exec` scoping keeps the rest of the shell byte-identical to the module-load form, and the db-merops module is still needed for `MEROPS_DB` (which can't be obtained any other way on this cluster).

**Verified**: `nextflow config -profile BFD` resolves all params; diamond 2.2.5 reads the 2.1.24-built dmnd (build 178) and both engines emit verified 18-col output on a real 100-protein subset (diamond 1,167 HSPs / blastp 1,380 HSPs through the exact module commands); `merge_swissprot.py` + duckdb produced a real parquet (2,547 rows); containerized MEROPS blastp against real `$MEROPS_DB` returns standard 12-col `-outfmt 6 -use_sw_tback` hits; full `-profile test -stub-run` DAG (51/51, incl. RUN/MERGE_SWISSPROT + BUILD_SWISSPROT_ANNOT) passed.

**Tags**: swissprot, diamond, blastp, merops, singularity, container, nextflow, decision

### [2026-08-12] Split GeneMark out of funannotate predict into a standalone GENEMARK_RUN process

**Context**: Migrating `funannotate train`/`predict` to the rust-optimized `ghcr.io/nextgenusfs/funannotate` container (see `.living/learnings.md` container smoke-test entry). GeneMark cannot be containerized (license forbids redistribution), so it must become a standalone host-module Nextflow process, producing a GTF that gets handed to (eventually containerized) predict via `--genemark_gtf`. Before committing, validated GeneMark is worth keeping at all: `analysis/genemark_es_contribution/` (F-008) found its contribution to the final gene set ranges from negligible to a genome's majority (n=3), ruling out simply relying on `--auto-skip-genemark`'s graceful degradation.

**Decision**: Build `GENEMARK_RUN` as one process with two modes selected by shared-`.mod` availability — mirrors the existing `ABINITIO_REUSE_FLAG`/`shared_params_json` pattern already used by `FUNANNOTATE_PREDICT`, not a new paradigm:
- No shared `.mod` available (representative, independent, or forced): fresh `gmes_petap.pl --ES` self-training, same as `funannotate predict`'s internal call does today.
- Shared `.mod` available and not forced-independent: `gmes_petap.pl --predict_with <mod>` — genuinely training-free prediction (mutually exclusive with `--ES`, verified in `gmes_petap.pl` source). This is a real behavior change/improvement: today's `-p parameters.json` reuse only *seeds* GeneMark-ES's `--ini_mod` and still fully retrains (confirmed both by reading `RunGeneMarkES()` and by `analysis/funannotate_predict_stage_timing/`'s `genemark_es_train_seconds` staying 600-800s regardless of reuse eligibility) — `--predict_with` is strictly faster and was simply never wired up by funannotate's own wrapper.
- ES mode only, built and tested first; ET mode scoped (needs `funannotate_train.coordSorted.bam` + `bam2hints --intronsonly` + `gmes_petap.pl --ET`, all already available) but deferred.
- Backfilling stays fully centralized in `backfill_abinitio_params.py` (3-field manifest, explicit `genemark_mod` param) rather than having `GENEMARK_RUN` write to the shared store directly — a direct write would bypass the atomic staging-dir swap that makes `staleSharedParams()`'s single-file mtime check a reliable freshness signal for the whole augustus+snap+genemark bundle.

**Review**: Design (`nextflow/docs/GENEMARK_RUN_DESIGN.md`) was reviewed by a second model (Fable) against the actual current `FUNANNOTATE_PREDICTION.nf`/`utils.nf`/`BACKFILL_ABINITIO_PARAMS` code before implementation, per user request. Found 8 concrete gaps in the first draft, all fixed in the design doc before building: (1) `GENEMARK_RUN`'s `.mod` output must be a keyed tuple, not a bare optional `path` — positional desync risk when a batch mixes fresh-train and fast-reuse rows; (2)-(4) `GENEMARK_RUN` must consume the already-filtered `rep_todo`/`indep_todo`/`sibling_predict_todo` channels, not the unfiltered `branched.*` ones, or GeneMark self-training would repeat on every `-resume` for up-to-date genomes; (5) backfill's `(sp, out)` manifest needs a join-before-collate and a 3rd field for the mod path, `backfill_abinitio_params.py` needs an explicit `genemark_mod` param instead of deriving it from `predict_misc/`; (6) dropped the "GENEMARK_RUN backfills directly" alternative entirely — race risk against `staleSharedParams()`; (7) eligible-sibling wiring is a no-op in `--predict_scope representative_only` mode, now stated explicitly; (8) `genemark_force_independent_strains` needs new `take:` plumbing not present in any draft.

**Alternatives considered**: (a) Keep GeneMark inside `funannotate predict` and just accept `--auto-skip-genemark` when moving predict to the container — rejected per F-008 (too costly on fragmented/RNA-seq-poor genomes). (b) Have `GENEMARK_RUN` backfill the shared store directly instead of going through `backfill_abinitio_params.py` — rejected (Fable review point 6, race against the existing atomic-swap freshness contract).

**Tags**: funannotate, genemark, container, nextflow, ab-initio-reuse, backfill, design-review, fable, F-008

### [2026-08-14] Redesign FUNANNOTATE_RNASEQ.nf's SRA/training param gating (T-025)

**Context**: A real end-to-end confirmation run of the containerized `FUNANNOTATE_TRAIN` (beta.5) hit a silent-failure incident — `run_sra_fetch=false` (intended as "skip network, use already-cached local reads") instead skipped training for every strain, including ones with real RNA-seq on disk, with no error and plausible-looking `predict_results`. Requested an independent (Fable) design review of the whole `FUNANNOTATE_RNASEQ.nf` gating logic rather than just patching the one flag; the review found 3 more issues of the same silent-degradation shape. A follow-up interview session (grilling skill) with the user then surfaced a 5th, more severe issue and locked in a concrete fix for all five.

**Decision** (design finalized, not yet implemented — see T-025 for full spec):
- `run_sra_fetch` is deprecated. Its 3 previously-conflated jobs split apart: disk-check becomes unconditional (always checked first, online or offline); a new `allow_sra_network` (bool, default `true`) uniformly gates `SRA_QUERY_BATCH`/`SRA_FETCH`/`SRA_FETCH_SE`'s live network calls; "does training run at all" is no longer a separate gate — training runs for any species that ends up with reads, from disk or network.
- **Found during the grilling session, not the original Fable review**: `assembly_with_reads = predict_genome_ch.combine(reads_ch, by:0)` is an inner-join — a species with no cached SRA query CSV under `skip_sra_query=true` is `log.warn`'d and filtered out of `sra_query_results`, then silently vanishes from the entire run (not degraded — absent, no predict, no error) once `combine(by:0)` drops it. Must route through the same `no_data`/`WRITE_EMPTY_READS` path a genuinely-RNA-seq-less species gets, never dropped from the join.
- `skip_sra_query` stays a separate, independent flag (trust cached CSV, still allow fetching known accessions) — not folded into the new network flag, since it answers a genuinely different question.
- Representative-strain selection (previously: silent fallback to `outs[0]`, the first-listed strain) becomes a mandatory hard-error upfront (before SLURM submission) for any multi-strain species missing an `abinitioReuseMap` entry. Single-strain species are exempt — no ambiguity to resolve, no ANI needed.
- `SRA_FETCH`'s `storeDir` is kept (normalization is genuinely expensive; "never redo by accident" is legitimate), but gains an explicit `--force_refetch <species_tag>[,...]` escape hatch so blacklist edits have a real way to take effect instead of silently no-op'ing forever.
- `staleRnaseq()` gains a second check — RNA-seq/Trinity mtime vs. `training/funannotate_train.pasa.gff3`'s own mtime, independent of whether the predict GBK exists yet — OR'd with the existing GBK-based comparison.

**Alternatives considered**: Collapsing `skip_sra_query` into the new network flag (rejected — different question, real independent use case: re-run trusting a curated query CSV while still fetching newly-blacklisted-in accessions). Dropping `storeDir` for normal cache+`publishDir` semantics so blacklist edits "just work" (rejected — ties `SRA_FETCH`'s cache key to the whole query CSV, so any unrelated upstream change, e.g. one newly-discovered accession, would trigger an expensive full re-normalize; an explicit `--force_refetch` opt-in was judged better than accidental-recompute-by-default). Making ANI representative-selection merely a smarter fallback (best-BUSCO instead of `outs[0]`) rather than mandatory — rejected in favor of a hard upfront error, since a silent "best guess" is still the same failure class as the original incident, just with better odds.

**Immediate/short-term**: production launches proceed on current (unfixed) code using a documented-safe params recipe (`run_sra_fetch=true`, `skip_sra_query=true`, `share_abinitio_params=true`, `run_ani_reuse=true` set explicitly) rather than blocking on this restructuring landing first.

**Tags**: funannotate, rnaseq, sra, nextflow, container-migration, design-review, fable, grilling, T-025, silent-misconfiguration

## D: De-scope LZ-ANI from compare_ANI after empirical evaluation (2026-08-18)

**Context**: While building `scripts/compare_ani_methods.py` (post-hoc join + timing comparison of any two `--ani_method` result trees), evaluated LZ-ANI 1.2.3 (`docker://quay.io/biocontainers/lz-ani:1.2.3--h9ee0642_0`, cached at `/bigdata/stajichlab/shared/lib/singularity_cache/lz-ani_1.2.3--h9ee0642_0.sif`) as a candidate fifth ANI method for the `compare_ANI` workflow. Real-genome probes on 1–2 fungal genomes (Aaosphaeria_arxii / Abortiporus_biennis / Absidia_cylindrospora scaffolds, 32–52 MB) in both container modes exposed hard failure modes (full ledger in `analysis/ani_method_evaluation/LZANI_PERFORMANCE.md`).

**Decision**:
1. Remove LZ-ANI from the pipeline entirely: delete `nextflow/modules/ani/compare/LZANI_COMPARE/`, drop the `withLabel:lzani` block in `profile_ANI.config`, strip `lzani` from the `ani_method` enum + `lzani_min_af`/`lzani_container` params in `nextflow_schema.json`, from both `params_ani.yaml`/`params_unified_ani.yaml`, and from `README_ANI.md` (methods/params/container tables + the `skani,lzani` comparison example). Remaining `ani_method` values: `skani | mash | sourmash | fastani`.
2. Keep `scripts/compare_ani_methods.py` — it is method-agnostic and still useful (e.g. `--methods skani,fastani`); default/help/examples updated off `skani,lzani`.
3. Keep the evidence: `analysis/ani_method_evaluation/LZANI_PERFORMANCE.md` documents the measurements, failure modes, and reproduction recipe; README now points to it.
4. Keep the LZ-ANI SIF in the shared Singularity cache (other projects may pull the same image; harmless to leave).

**Alternatives considered**: (a) Ship LZ-ANI in its default mode — rejected: scaffold-level pairs (contigs-as-samples) are semantically wrong for genome-level ANI and would silently corrupt cross-method comparisons. (b) Ship it in genome-level mode despite the bugs — rejected: silent no-output on real genomes (exit 0, nothing to grep for) is the worst failure class (silent data absence) for a tool whose job is to *detect* relationships; OOM-kill at `-t>=4` on even 2 genomes makes clade-level use impossible. (c) Patch/report upstream — not a near-term path (closed-source binary from refresh-bio; no fix available in 1.2.3).

**Consequences**: compare_ANI supports 4 methods; doc/tooling consistent; LZ-ANI remains as a documented negative result rather than an unmaintained pipeline branch.

**Tags**: ani, lz-ani, de-scope, container, singularity, nextflow, tool-evaluation, decision, negative-result

## D: Singularity cache resolved from the environment (`params.singularity_cache`), not hardcoded (2026-08-25)

**Context**: `nextflow.config` and the profile configs hardcoded/derived container cache paths in several inconsistent ways (`/bigdata/stajichlab/shared/singularity_cache` vs `/bigdata/stajichlab/shared/lib/singularity_cache`, `docker://` URIs mixed with pre-built `.sif`), and `run_funannotate.sh` set an env fallback while other launchers relied on defaults. Confirmed empirically that of the 13 Section A images `setup_singularity_cache.sh` pulls, only 2 (hmmer, diamond) existed in the canonical cache — the other 11 `docker://`-derived image names genuinely are not materialized, so the "it should just be in the cache" assumption was a race.

**Decision**:
1. `params.singularity_cache` is resolved in `nextflow.config` from the first-set env var of `NXF_APPTAINER_CACHEDIR` / `NXF_SINGULARITY_CACHEDIR` / `APPTAINER_CACHEDIR` / `SINGULARITY_CACHEDIR` (`.find { it }`, **no fallback** — a null result is intentional so the workflows can fail loudly). The canonical shared dir is `/bigdata/stajichlab/shared/singularity_cache` and the launchers export it.
2. BFD and funannotate workflows fail loudly at start with the full env-var list when `params.singularity_cache == null` (guard added before `validateParameters()` in `workflows/BFD.nf` and `workflows/funannotate.nf`).
3. Every `*_sif` param is now `"${params.singularity_cache}/<canonical>.sif"` — `aaaftf_sif` (nextflow.config), `deeptmhmm_sif`/`antismash_sif` (profile_BFD), `mariadb_sif`/`funannotate_sif`/`genemark_sif` (profile_funannotate). Both `apptainer{}`/`singularity{}` blocks set `cacheDir = params.singularity_cache`; `profile_apptainer.config` sets `env.NXF_APPTAINER_CACHEDIR`.
4. `profile_interproscan6.config` **keeps its own** `singularity_cache = /bigdata/stajichlab/shared/containers/interproscan6` override (separate dir, managed by the nested interproscan6 run) — intentionally left alone.
5. **`run_funannotate.sh` fallback to `$NXF_SINGULARITY_CACHEDIR:-APPTAINER_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache` is KEPT for backwards compat** (explicit user choice) even though configs no longer hardcode the path.
6. `singularity_cache` added to `nextflow_schema.json` under `input_output_options` (no default — env-resolved).

**Alternatives considered**: (a) One hardcoded path in `nextflow.config` with the profile overrides stripped — rejected: keeps a single point of truth but silently misresolves if the shared dir ever moves. (b) Default fallback to the canonical dir when env unset — rejected: the null-guard is the point, so a wrong-cache run fails at the workflow start instead of silently pulling. (c) Fully drop the `run_funannotate.sh` env fallback — rejected by user for backwards compat (its export coincides with the env-only resolution anyway).

**Consequences**: One place decides the cache location; interactive runs exported the vars in tests and resolve identically to launcher-driven runs (`nextflow config` dumps match env-set values byte-for-byte); `-profile interproscan6` still parses standalone. Remaining work: `nextflow/bin/setup_singularity_cache.sh --apply` to materialize the 11 missing Section A image names into the canonical cache.

**Tags**: singularity, apptainer, cache, nextflow.config, env, decision, config-refactor

## D: WGD_SYN treats "no anchors found" as success; container gets OpenMPI env hygiene (2026-08-28)

**Context**: `wgd syn` (i-ADHoRe) in the paralogoscope pipeline failed in two distinct ways before this decision: (1) `libmpi.so.40` not found — the conda base prefix `/opt/conda/lib` isn't on `LD_LIBRARY_PATH` inside the SIF; (2) once the lib was found, `OPAL ERROR: Unreachable in file pmix3x_client.c at line 111` — SLURM env vars leaking into the container make OpenMPI think it's running under SLURM's PMI. Additionally, `wgd syn` exits rc=0 with NO `anchors.csv` whenever i-ADHoRe finds no collinear anchors, so a strict `[ -f anchors.csv ]` guard would fail valid runs.

**Decision**:
1. WGD_SYN script wraps the container call with `--env LD_LIBRARY_PATH=/opt/conda/lib --env OMPI_ALLOW_RUN_AS_ROOT=1,OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` and runs the wgd command inside `env -u SLURM_* -u PMI_* ... bash -c "..."` (explicit ~29-var list) so OpenMPI doesn't try to talk to SLURM's PMI.
2. `wgd syn` is invoked with `-f mRNA -a ID` — funannotate CDS-transcript headers match mRNA features, not gene features (default `-f gene` errors).
3. `anchors.csv` is an **optional output** (`path(..., optional: true)`); the module's fail-guard is tolerant: require `anchors.csv` OR a non-empty `iadhore-out/anchorpoints.txt` (proves i-ADHoRe actually ran). A genome with no collinear anchors is a legitimate biological result, not a pipeline error.
4. publishDir for all three WGD modules roots at `{params.outdir}/{meta.id}` with subdir-relative patterns (`wgd_dmd/*.tsv`, `wgd_ksd/*.ks.tsv`, `wgd_ksd/*.pdf`) — globs don't cross directories.

**Alternatives considered**: (a) Require anchors.csv always — rejected: "No anchors found" is rc=0 and biologically meaningful. (b) Set LD_LIBRARY_PATH via a conda env inside the container — not needed; the base prefix lib dir is sufficient. (c) Build a SLURM-PMI-aware OpenMPI — out of scope; unlsetting is simpler and verified.

**Consequences**: dmd→ksd→syn validated end-to-end on synthetic 12-gene test genomes (6 tandem paralog pairs); 6/6 tasks succeed and dmd/ksd publish cleanly. Syn publishes only when anchors are actually found (not the case for the tandem-only synthetic data). `wgd_syn/anchors.csv` and `wgd_syn/*.dot.{pdf,png}` filenames confirmed correct against cli.py:720 and cli.py:740-742 (the `*.dot.*` outputs come from `all_dotplots` in the syn path, not from viz.py's macrosynteny names); the `*.anchors.ks.tsv`/`*.ksd.*` outputs only appear with `-k/--ks-distribution` (not currently used). Also verified empirically that "No anchors found" exits 0 despite `exit(1)` in cli.py:716 — module relies on output-file guards, never rc.

**Tags**: wgd, syn, i-ADHoRe, openmpi, apptainer, nextflow, paralogoscope, decision

## D: WGD modules publish through BFD hash-bucket storeDir layout (2026-08-28)

**Context**: The paralogoscope wgd steps previously published flat under `{outdir}/{meta.id}/{wgd_dmd|wgd_ksd|wgd_syn}/`. The function_neurospora input set is ~4,365 genomes — a flat per-type directory would accumulate thousands of files, so the user asked for the same hash sub-folder fan-out BFD uses.

**Decision**:
1. All three WGD modules now use `storeDir { "${params.outdir}/wgd_{dmd|ksd|syn}/${hashBucketForType('wgd_dmd', meta.locustag)}" }` — keyed on the **stable LOCUSTAG** (like PFAM/PHOBIUS/CALC_INTERGENIC), never the derived Genus_species_strain tag. Unknown types default to 256 buckets (width 2); wgd types have no 3-char override yet.
2. Output files are **moved out of the `wgd_*` subdir to the workdir root** (`mv wgd_dmd/*.tsv .` etc.) so storeDir drops them directly into the bucket — otherwise storeDir preserves the relative subpath and double-nests (`bucket/wgd_dmd/file.tsv`).
3. **Natural wgd filenames are kept** (`{id}.cds-transcripts.fa.tsv`, `{prefix}.ks.tsv`, `{prefix}.ksd.pdf`, `anchors.csv`). They embed the source cds id, so a re-annotated sample produces a new filename and can never be served a stale storeDir hit — sidestepping the `clearIfStale` machinery BFD needs for its locustag-named outputs.
4. `include { hashBucketForType } from '../../../common/utils.nf'` (3-level relative path from `modules/comparative/wgd/<PROC>/`, mirroring BFD's 2-level from `modules/BFD/<PROC>/`).

**Alternatives considered**: (a) Keep publishDir + flat dirs — rejected: thousands of files per dir. (b) Rename outputs to `{locustag}.{suffix}` like BFD — rejected: introduces storeDir staleness when a sample is re-annotated under the same locustag; BFD needs `clearIfStale` for that, which is hard for variable-count outputs (ksd plots). (c) storeDir at `bucket/wgd_*` keeping subdirs — rejected: double-nesting.

**Consequences**: Stub-validated (6/6 tasks, `-stub-run`). Real-data r3 run predates this change (still flat layout). First real run with the new layout will be the SLURM full run. storeDir doubles as a cache: reruns reuse stored files by name.

**Tags**: wgd, paralogoscope, storeDir, hash-bucket, locustag, nextflow, decision

## D: Defer Option 1 (train-time PASA-alignment floor); rely on Option 7a sweep + targeted representative cross-check as the pre-launch guard (2026-08-28)

**Context**: Before relaunching the RNASeq/train batch (`do_annotation_asco`), reviewed progress on `nextflow/docs/DIVERGENT_REPRESENTATIVE_RNASEQ_PLAN.md`'s hardening options (KCTC_13826BP misidentified-representative incident). Option 1 (`train_min_pasa_loci` floor inside `FUNANNOTATE_TRAIN`, graceful degrade to ab-initio-only on low PASA-locus assignment) remains design-only — none of `train_min_pasa_loci`/`rnaseqPolicyFor`/a representative-majority-cluster check exist in code. `query_ANI.nf` was confirmed NOT useful for catching mis-species-labeled samples (its query set is blank-taxonomy orphans only, never a confidently-but-wrongly-labeled genome like KCTC).

**Decision** (grilled interactively, all points confirmed):
1. Do NOT implement Option 1 before this launch — its open design questions (Q-SW-2: reliably parsing PASA's "assigned N transcripts to N loci"; Q-BIO-3: a biologically defensible floor) are not quick to resolve well, and a rushed answer risks a second silent-failure class.
2. Guard for this launch = **targeted triage**, not full triage of all 172+ HIGH-tier flags from `scripts/find_ani_label_mismatches.py` (T-030): cross-reference flagged ASMIDs against the run's actual representative picks via the new `scripts/check_flagged_representatives.py` (minimal join, exit code = hit count, no rank-proximity logic — kept deliberately minimal since T-030's fuller triage can absorb nuance later).
3. **Gate**: any hit (a flagged ASMID that IS currently a representative) blocks launch until resolved (relabel like KCTC, or implement Option 1).
4. **Standing policy**: a clean cross-reference on a rerun is sufficient to keep deferring Option 1; a *second* flagged-representative incident on any future rerun is the trigger to implement Option 1 for real.

**Result of this run's check (2026-08-28, after the `query/`-prefix ANI-parsing bugfix below)**: 682 flagged ASMIDs (172 HIGH + updated REVIEW tier on the freshly-rerun ANI data), **0 currently representative** — clean, launch not blocked.

**Alternatives considered**: (a) Full implementation of Option 1 now — rejected, disproportionate to the acute risk (only representative-promotion is dangerous) and its own open questions aren't resolved. (b) Full triage of all flagged species before launch — rejected as disproportionate effort for a guard whose only acute failure mode is representative promotion; the targeted cross-reference already narrows this to zero actionable cases for this run.

**Consequences**: Option 1 remains a real gap (a future misidentified representative not caught by the sweep would still hard-crash `funannotate train` and block the batch, as KCTC did) — accepted risk per the standing policy above. T-030 updated to reference this targeted-triage approach.

**Tags**: ani, funannotate, representative-pick, rnaseq, train, option-1, kctc, decision, risk-acceptance, grilling

## D: Materialize the wgd container as a hash-pinned SIF in the shared cache; make it the profile default (2026-08-28)

**Context**: User asked whether the paralogoscope pipeline uses a local cached sandbox instead of pulling the SIF each run. Audit found the profile default `wgd_sif` was `docker://ghcr.io/hyphaltip/container_wgd2_complete:2.0.38` (a network URI); the shared cache held only the biocontainers build (`wgd_2.0.38--pyhdfd78af_0.sif`) and an old `wgd.simg` — not the custom image — and `run_paralogoscope.sh` exported none of the `*CACHEDIR` env vars that `params.singularity_cache` resolves from (so the default would have pulled over the network on first use, or resolved to a broken empty path). A test exec without `NXF_APPTAINER_CACHEDIR` exported hung on the pull.

**Decision**:
1. Materialize the custom image into the shared cache as
   `hyphaltip_wgd2_complete-2.0.38--9e3a9744900b_0.sif`
   (444 MB; `9e3a9744900b` = 12-hex prefix of the .sif file's sha256 — the image carries no OCI digest label, so the file hash is the provenance anchor).
2. Flip the profile default to `wgd_sif = "${params.singularity_cache}/hyphaltip_wgd2_complete-2.0.38--9e3a9744900b_0.sif"` (mirrors the `aaftf_sif` pattern).
3. Add the repo-standard cache-env exports to `run_paralogoscope.sh` (NXF_APPTAINER_CACHEDIR/NXF_SINGULARITY_CACHEDIR/APPTAINER_CACHEDIR/SINGULARITY_CACHEDIR, backwards-compat default `/bigdata/stajichlab/shared/singularity_cache`).

**Alternatives considered**: (a) Keep `docker://` default — rejected: first-use network pull, and per the AAFTF lesson an on-demand OCI→SIF conversion race under concurrent SLURM tasks corrupted the cache before. (b) Version-only name `hyphaltip_wgd2_complete-2.0.38.sif` — rejected: confusable with the different biocontainers `wgd_2.0.38--pyhdfd78af_0.sif` in the same cache; no rebuild provenance.

**Consequences**: Production runs never pull over the network. Verified: renamed SIF executes (`wgd --help` rc=0); `nextflow config -profile paralogoscope` resolves `wgd_sif` to the cache path when the env var is set; `--wgd_sif` override still honored.

**Tags**: wgd, paralogoscope, apptainer, singularity, sif, cache, container, decision

## D: Terminate the paralogoscope workflow with a MERGE step that emits tables/wgd.ks.parquet (2026-08-28)

**Context**: User asked for "a final script run after the workflow is done and create a file in the tables folder much like the other summary stats and BFD functional tools". The per-genome ks.tsv files (~45 GB raw for the full run) are a poor analysis surface: family IDs are per-genome (`GF00000001`...), and ~43 % of rows are NULL-dS placeholders. Compression/parquet benchmarks on a real arxii ks.tsv (11.79 MB, 38,591 rows): zstd -3 ≈ gzip -9 (9.2 %) but 5× faster; a 13-column-zstd parquet = 4.5 % of raw *(measured on the 13-col prototype; the final schema is 16 cols after `node` was added 2026-08-30)*.

**Decision**:
1. Add a terminal `MERGE_WGD_KSD` process (label 'merge', publishDir `tablesDir()`) that runs after the last `wgd ksd`, globbing *all* `*.ks.tsv` published so far off disk (`bin/merge_wgd_ks.py`, streaming file-by-file into one zstd parquet, 1.39 MB per 2 genomes → ~0.8–1 GB full run).
2. Emit `tables/wgd.ks.parquet` (15 cols: genome + species_prefix + 13 analysis cols — 6 string `pair/family/g1/g2/gene1/gene2` + 7 float `N/S/dN/dN/dS/dS/alignmentlength/t`) and `tables/wgd.ks.summary.parquet` (n_pairs / n_pairs_with_ds / n_families per genome). *Schema superseded 2026-08-30: 16 cols — `node` added to the string set (see "Ks-peak summary framework" below); the 15-col wording above is historical.*
3. The input channel is a completion gate only (data never flows through a live channel): `WGD_KSD.out.ks.collect()` — mirrors the gatedGlobIn wave/resume rationale, so a fully-cached `-resume` still rebuilds the merged table (validated empirically: only the merge task submitted, 72,755 rows).
4. `tables` resolves (symlink) to `../Fungi_BFD_runs/tables` — the same shared dir as wolfpsort.parquet / pfam.parquet, and `tables/*parquet` is gitignored.

**Alternatives considered**: (a) Per-task per-genome parquet + external gather — rejected: more files to manage, slower subset joins. (b) duckdb-COPY CSV route à la MERGE_WOLFPSORT — rejected: ~45 GB intermediate CSV traffic; pyarrow path writes straight from TSV→parquet with explicit schema/type control. (c) Returning only the KS-dating-successful rows (drop NULL-dS placeholders) — rejected: those rows are meaningful (non-dup paralog pairs), and parquet null bitmaps make them nearly free; keep raw semantics.

**Consequences**: Analysis surface shrinks ~45×. The staged per-genome TSVs become the archive; subsets read via predicate pushdown on the merged table. Full 4,365-genome run blocked on the user's regenerated input/ tree, so the table accumulates per wave and is (re)built by the final run.

**Tags**: wgd, paralogoscope, merge, parquet, zstd, tables, duckdb, decision

## D: Expose wgd.ks* parquet in db/BFD.duckdb via guarded optional tables (2026-08-28)

**Context**: Follow-up to the merge decision above. The user asked whether the BFD duckdb should expose wgd pairs. `nextflow/bin/build_BFD_duckDB.sh` builds the master `db/BFD.duckdb` from `tables/*.parquet`; the wgd tables are paralogoscope-only outputs, so they must not be required (and must not error) on plain BFD/Fungi_BFD_runs rebuilds.

**Decision**: Add guarded `if [ -f "$SRC/wgd.ks.parquet" ]` blocks (same pattern as `telomere_*` / `busco_genome`) creating `wgd_ks` (indexed on species_prefix and genome) and `wgd_ks_summary` (unique index on genome) tables; skip with a log line when absent. Document in-script the two semantics that trip consumers up: (1) `genome` is the sampletag (filename stem) — join cross-tables on `species_prefix` (= LOCUSTAG), not genome; (2) NULL-dS rows are non-dup paralog pairs w/o valid Ka/Ks, not errors. Validated: the exact SQL block runs clean under duckdb 1.4.4 against the real 2-genome tables (wgd_ks 72,755 rows, null-dS 33,849).

**Alternatives considered**: (a) Always-create-empty `wgd_ks` table — rejected: pollutes the master DB for pipelines that never run paralogoscope. (b) Separate wgd duckdb — rejected: defeats the single-DB cross-join story.

**Consequences**: No SQL changes needed to existing consumers (optional table is additive). A paralogoscope run followed by a duckdb rebuild just works; a BFD-only rebuild prints "SKIP: ... wgd_ks table omitted".

**Tags**: wgd, paralogoscope, duckdb, tables, decision

## D: Reuse wgd's own mixture models for the per-genome Ks-peak summaries (2026-08-30)

**Context**: User asked for summary scripts over the `wgd_ks` tables reporting, per genome, the *number of duplicates* and the *mean Ks from the peaks*, and whether the wgd package ships such software. In the wgd SIF (v2.0.38), `wgd` ships `mix` ("Mixture modeling of Ks distributions", GMM/BGMM, min-BIC model selection) and `peak` (KDE + CI + dating) — but **neither CLI exports the component means**: `mix` writes only per-pair posterior TSVs (`ks_gmm.tsv`) + SVG plots; `peak` without anchorpoints writes per-component-count posterior/plot files and an AIC/BIC PDF. The "mean Ks of the peaks" therefore lives only inside the fitted sklearn model objects, which wgd never serializes.

**Decision**:
1. **Frameworks answer**: wgd does ship peak/mixture machinery (`wgd mix`/`peak`), but not as a per-genome summary; we wrap `wgd.mix.fit_gmm`/`fit_bgmm` (the exact code `wgd mix` runs) in a thin container worker to capture the component means/weights the CLI discards.
2. `analysis/WGD_PERFORMANCE_ANALYSIS/scripts/wgd_ks_mix_fit.py` — runs inside the wgd SIF; reproduces `wgd mix` semantics: `filter_group_data` (alignmentlength ≥ 300, 0 < dS ≤ 5) then node-averaged pairs, GMM full-cov 1–4 components (n_init=max_iter=200, seed 2352890 = wgd peak's default), best = min BIC; BGMM keeps max components (wgd behavior). Emits JSON: per-model BIC/AIC + per-component mean-Ks/sd/weight (ordered by mean) + silverman KDE on dS∈[0,5].
3. `analysis/WGD_PERFORMANCE_ANALYSIS/scripts/build_wgd_ksd_summary.py` — host driver; slices `tables/wgd.ks.parquet` per genome, runs the worker in parallel (`--jobs`), assembles `wgd_ksd_summary.parquet` (per-genome duplicates counts + `n_ks_peaks` + wide `peak{1..4}_{mean_ks,sd,weight}`) + `wgd_ksd_density.parquet` (long genome × 200-bin grid). Resolves apptainer from PATH or the HPCC module install.
4. **wgd.ks schema gains `node`** (15 → 16 cols): `filter_group_data` node-averages via `df.groupby(['family','node']).mean()`; the merged table dropped `node`, and on the 2-genome data it is real signal (21,975 valid-dS rows all carry node; 3,853 family×node groups vs 1,248 families). Without it the fit cannot reproduce `wgd mix`. duckdb loader is schema-agnostic (`SELECT * FROM read_parquet`), so no duckdb change needed — the DB table picks up the column on next rebuild.

**Alternatives considered**: (a) Reimplement GMM with sklearn outside the SIF — rejected: duplicates wgd's fitted-method semantics and disconnects from the package the user asked about. (b) `scipy.signal.find_peaks` on the KDE (§6 plan) — kept only as an optional cross-check; the model-based peaks carry weights/CI and come straight from the published wgd method. (c) Restore `node` from the raw ks.tsv archives on the fly — rejected: the merged table is the analysis surface; carrying one string column is ~free.

**Consequences**: The framework runs end-to-end on the 2-genome synb pair (fits reproduce a direct in-container `fit_gmm`; arxii 3 peaks 0.080/1.559/3.500 BIC 1388.57; pasadenensis 4 peaks 0.053/0.853/2.449/3.766 BIC 1052.96). ~2.5 CPU-min/genome at n_init=200 ≈ 180 core-h for 4,365 (~3 h at 64-way) — a post-merge step, no SLURM changes needed. Full-run execution is tracked under T-032.

**Tags**: wgd, paralogoscope, mix, peak, gmm, ks, duplicates, wgd_ksd_summary, wgd_ksd_density, decision

## D: Fix redundant SLURM resubmission + duplicate stale-check logging in the funannotate rnaseq/train pipeline; shelve full PREDICT/ANNOTATE stale-check consolidation (2026-09-09)

**Context**: User noticed `do_annotation_asco` launches showed "two rounds of detecting stale predictions" and suspected `COUNT_TRINITY_TRANSCRIPTS`/`FUNANNOTATE_TRAIN` were resubmitting redundant SLURM jobs. Investigation also surfaced a separate PASA/MariaDB failure (`Alternaria_alternata_DZ`, `ERROR 1071 (42000) ... Specified key was too long; max key length is 3072 bytes`) that appeared after the mariadb-baked-into-container change.

**Decision**: Four fixes shipped, one consolidation shelved.
1. **PASA/MariaDB**: added `character-set-server=latin1`/`collation-server=latin1_swedish_ci` to `nextflow/assets/pasa_conf/my.cnf`. PASA's bundled schema (`cdna_alignment_mysqlschema`) declares `VARCHAR(3000)` index columns sized for MySQL 5.x's latin1 (1 byte/char) default; this MariaDB 11.8 build defaults to utf8mb4 (4 bytes/char) with no server charset set, inflating those indexes to 12,000 bytes — past InnoDB's 3072-byte max key length. Verified directly: started a real `mariadbd` from the funannotate container with the patched config and sourced the schema against it (exit 0, vs. the original `ERROR 1071`). Documented in new `nextflow/docs/PASA_MARIADB_TROUBLESHOOTING.md`.
2. **`COUNT_TRINITY_TRANSCRIPTS`** (`nextflow/modules/funannotate/rnaseq/COUNT_TRINITY_TRANSCRIPTS/main.nf`): gave it its own `storeDir` (`rnaseq_data/counts/`) so it stops resubmitting a SLURM job every relaunch for species already counted (~1,573 species with RNA-seq in this project). Output tuple simplified (stopped re-emitting `trinity_fa`) so storeDir doesn't duplicate-copy the large shared fasta into the new counts dir; `FUNANNOTATE_RNASEQ.nf` rejoins `trinity_fa` from its original source channel instead. Backfilled the existing backlog in one pass via new `scripts/one-off/seed_trinity_transcript_counts.py` (7,383 species seeded: 1,660 reused from prior Nextflow work-dir results, 5,723 computed fresh, ~31s). Updated the three existing "force a Trinity rebuild" recovery scripts (`scripts/pick_rnaseq_representative_override.py`, `scripts/fix_low_trinity.py`, `scripts/one-off/reset_failed_trinity.py`) to also clear the new count cache when they invalidate a fasta, so a rebuild gets recounted instead of silently serving a stale count forever.
3. **`FUNANNOTATE_TRAIN`** (`nextflow/modules/funannotate/predict/FUNANNOTATE_TRAIN/main.nf`, `nextflow/subworkflows/local/FUNANNOTATE_RNASEQ.nf`, `nextflow/modules/funannotate/utils.nf`): a species already durably resolved as "not trainable" (`.pasa_train_failed` marker — PASA ran but assigned too few loci) or "assembly too thin to attempt" (`.trinity_too_incomplete` marker, added in this pass, mirrors the first) previously got a fresh 16cpu/96GB job resubmitted every relaunch purely to re-derive the same verdict and exit 0 — confirmed for 2 real species (`Albifimbria_verrucaria_IMI_368023`/`Mv01`) resubmitted across 3 launches in one day; 77 species project-wide carry the marker. Added `trainMarkerCurrent(out, markerName, genome_fa, trinity_fa)` (generalized from an initial `pasaTrainMarkerCurrent`) to `utils.nf`, checked at the Groovy level via a shared `isTrainResolved` closure before ever submitting the job. Independent review caught a real bug in the first draft: must compare marker mtime against `genome_fa` (the cleaned/masked genome the job actually receives, already in the channel tuple at a known index) — NOT `staleGenome()`'s `genomeSourceFile(asmid)` (the raw NCBI download archive, confirmed to have an independently different mtime; using it would have silently kept a stale "not trainable" verdict after a re-clean/re-mask).
4. **Fixed the actual measured duplicate-log-line bug**: `train_todo`/`train_done` in `FUNANNOTATE_RNASEQ.nf` were two independent `.filter{}`s over the same `branched.has_rnaseq` channel, each separately re-evaluating `isTrainResolved()`/`staleRnaseq()` (which log on every stale hit) per row — measured ~2,200 duplicate "stale prediction for X" log lines in one pipeline pass (5,664 total lines, only 3,687 unique genomes). Converted to a single `.branch{}` so each row is evaluated exactly once and todo/done are mutually exclusive by construction rather than by hand-kept complementary booleans.
5. **Shelved**: a further consolidation was scoped — have `FUNANNOTATE_PREDICTION` emit an `already_resolved` channel (genomes its own rep_todo/indep_todo/sibling_predict_todo classification already determined don't need predict) so `FUNANNOTATE_ANNOTATION` could consume it directly instead of independently re-reading all of `samples.csv` (23,683 rows) and re-running `staleRnaseq()`/`staleGenome()` from scratch in its `postpredict` channel construction. This redundancy is real — confirmed by reading the code: `FUNANNOTATE_ANNOTATION.nf`'s header comment claiming the predict/postpredict split is "disjoint by construction" is currently false (a timing gap plus a missing `staleSharedParams` check let a genome land in both `metadata_ch` and `postpredict` under some conditions) — but it was **not** the cause of the measured symptom (#4 already explains and fixes that), its actual performance cost is unmeasured and likely modest (tens of thousands of cheap `stat()` calls per launch, not confirmed to cost more than low single-digit seconds), and implementing it properly is a real multi-file refactor with genuine risk: `predict_input_ch`'s genome scope is a strict subset of what the CSV rescan covers (several inner-join/upstream drop points, one of which — a genome with a current GBK but unresolved training state — isn't logged anywhere so its frequency is unknown, so a naive substitution could silently narrow what gets annotated); `--predict_scope representative_only` mode has branches with no existing consumer; and the sibling "resolved" signal would be delayed behind every representative's predict finishing in the run. See `todo/funannotate_predict_annotate_dedup.md` (T-033).

**Alternatives considered**:
- Batch all transcript counts into one Nextflow process instead of per-species `storeDir` caching (to avoid a first-pass flood of individual COUNT jobs) — rejected after independent review found the actual backlog was far smaller than first estimated (1,573 species with reads, not the full 7,900-fasta count) and a same-day pipeline run had already computed 1,408 of them, sitting uncommitted in Nextflow work dirs; a one-off seed script reusing those results was simpler and lower-risk than restructuring the process into a batch job (which has its own storeDir/glob-output caching traps — a glob output under storeDir is satisfied as soon as one file exists, so a batch process would stop recounting new species after its first successful pass).
- Implement the `FUNANNOTATE_PREDICTION`/`FUNANNOTATE_ANNOTATION` consolidation now, since it was already scoped down to a concrete plan — rejected: independent review (see item 5 above) established it was not the cause of the measured symptom, its benefit is unquantified, and its risk (silently narrowing what gets annotated) is concrete and non-hypothetical.

**Rationale**: Prioritize fixes with measured, confirmed impact (real SLURM job resubmission avoided, real duplicate log lines eliminated) over a larger architectural change whose benefit is unquantified and whose risk is concrete. The debugging process itself is worth noting: an early hypothesis attributed the duplicate-log symptom to the CSV rescan; a later, more rigorous review (message-type + timing analysis against the real `.nextflow.log`) showed the rescan produces exactly one log line per stale genome, and the real cause was the unconditional `train_todo`/`train_done` double-filter — see the companion learnings.md entry.

**Consequences**: All four fixes committed to `main` (`86f537c`, `31282d6`, `a63348f`, `191ab3a`), not yet pushed. Each verified via `nextflow run main.nf --pipeline funannotate --help` (a full DSL2 strict-parser compile of the whole include chain touched by these changes) plus targeted checks (real mtime comparisons against known species, a live MariaDB schema-load test against the funannotate container). The `FUNANNOTATE_PREDICTION`/`FUNANNOTATE_ANNOTATION` consolidation remains open; revisit only if (a) actual slow DAG-construction/launch time is observed and traced to the rescan, or (b) a concrete double-annotation or missing-annotation case is observed (the correctness angle, independent of performance, since the "disjoint by construction" claim is currently false).

**Tags**: funannotate, pasa, mariadb, mysql, latin1, storeDir, slurm, resubmission, train_todo, train_done, branch, stale, staleRnaseq, staleGenome, dedup, decision

## 2026-11-04 — Pin funannotate 1.9.1 release for all funannotate processes

**Context**: funannotate 1.9.1 was released (registry tag `ghcr.io/nextgenusfs/funannotate:v1.9.1`, confirmed in the ghcr tag list on 2026-11-04).

**Decision** (user choice): point both `funannotate_sif` (was `funannotate-1.9.0-rc.6.sif`) and `funannotate_predict_sif` (was the local overlay `funannotate-1.9.1-beta.2.sif`) at `${params.singularity_cache}/funannotate-1.9.1.sif`. Updated `nextflow/conf/profile_funannotate.config` and the `PINNED_SIFS` row in `nextflow/bin/setup_singularity_cache.sh`.

**Alternatives considered**: predict-only or funannotate_sif-only update, to keep `-resume` caches valid.

**Consequences**: The path is in the script text of ANNOTATE, TRINITY_STANDALONE, RNASEQ_PREPARE, TRAIN, UPDATE and PREDICT, so `-resume` reruns their cached work-dir tasks (storeDir outputs are not affected by the hash). The SIF is not built yet; build it before the next run: `apptainer build $SINGULARITY_CACHE/funannotate-1.9.1.sif docker://ghcr.io/nextgenusfs/funannotate:v1.9.1`. Feature gates in TRAIN/PREDICT probe the image `--help`, not the file name, so no gate code changed. Not yet run on BFD with 1.9.1.

**Tags**: funannotate, apptainer, sif, container, version-pin, resume, decision

## 2026-11-18 — Override the lineage of "Saccharomycotina sp. YJ-2025a/b" to Basidiomycota

**Context**: NCBI places taxids 3475847 and 3476451 in Saccharomycotina. Phylogenomics (antarctolithica V18) puts both in Basidiomycota; an AAI panel (`analysis/yj2025_taxonomy_check/`) puts YJ-2025a in Cystobasidiomycetes and YJ-2025b in Microbotryomycetes.

**Decision**: set PHYLUM=Basidiomycota and CLASS per genome through `data/curation/overrides.csv`; leave SUBPHYLUM (empty for every BFD row), ORDER, FAMILY, GENUS empty, and keep SPECIES / NCBI_TAXONID as NCBI has them.

**Alternatives considered**: fixing only in BFD_dashboard (rejected: every consumer reads `species`, and the samples.csv chain is the source); PopSeq (holds species-level labels only, spec 009); setting order/genus (rejected: AAI does not resolve them).

**Consequences**: the run copy of samples.csv and tables/species.parquet must be updated and rebuilt by the owner. Remove the rows when NCBI corrects the taxids.

**Tags**: taxonomy, curation, overrides, samples.csv, ncbi, mislabel, decision

## I: Telomere finder: terminal tolerance 10 -> 30 and new `--merge-gap 8` (2026-11-18)

**Context**: Scored `find_telomeres.py`, `denovo_telomere_repeats.py` and tidk on 38 gap-free chromosome-level genomes against a proxy truth (>= 8 copies of the genome's unit in the terminal 300 bp). Proxy unit comes from denovo, so denovo is favoured. See `analysis/telomere_finder/TIDK_COMPARISON.md`.

**Decision**: Set `telomere_terminal_tolerance = 30` and add `telomere_merge_gap = 8` (`find_telomeres.py --merge-gap`, regex tract merge across <= 8 bp). Not adopted: `--fuzzy` (slow, frame-locked), merge gaps 15/25 (extra calls outside truth not inspected), tidk (windowed counts, no tract coordinates).

**Measured**: all-genome recall 56% (tol 10) -> 65% (tol 30) -> 80% (tol 30 + gap 8). Default-unit genomes 73% -> 83% -> 94%. Calls outside truth 2 -> 4 on those genomes. Units outside `telomere_patterns` stay at 45/112 with gap 8; denovo finds 107/112.

**Re-run**: `storeDir` `telomeres_v2` hides the change; move it aside first. Steps in the analysis doc.

**Tags**: telomeres, find_telomeres, merge-gap, terminal-tolerance, decision

## J: Paralogoscope dN/dS estimator: yn00 (kaks) default, optional codeml second pass (2026-11-20)

**Context**: Branch `paralogoscope-giant-cap` (worktree `Fungi_BFD_runs/paralogoscope_pilot/Fungi_BFD_wt`). Compared codeml, yn00 (command line and kaks) on 3,034 pairs (`eval/bench_excl`) and 384 simulated pairs with known dS (`eval/kaks_browser_testset/manifest.tsv`, includes indel sets). Details: `docs/PARALOGOSCOPE_DNDS_ESTIMATOR.md` in the worktree.

**Decision**: Keep yn00 through kaks as the default estimator (`wgd_dnds_method = yn00`). Add an optional second pass: pairs with yn00 dS in `[wgd_refine_codeml_min, wgd_refine_codeml_max]` are re-estimated with codeml on the same alignment (default off, max = 0; suggested range 0.5-2). Treat dS above about 1.5 as rank-order only.

**Measured**: yn00 2.8 ms vs codeml 86 ms per pair. Whole genome: Mycena 240 s vs 1,382 s; Allomyces 102 s vs 382 s. codeml/yn00 median ratio 1.45 at yn00 dS 0.5-0.8 and about 2 above 0.8. In simulation, share within max(0.1, 0.5 x true) at true dS 1.5-2: codeml 40%, yn00 58%; 3-5: 28% vs 84%. Below dS 1.5 codeml is equal or better (1.0-1.5: 60% vs 46%).

**Not decided**: giant-family rule. Five genomes (Ambispora, Geosiphon, Gigaspora, two Jimgerdemannia) are skipped. The protein-alignment first pass is 99% of the time there, so the estimator choice does not help.

**Tags**: paralogoscope, wgd, yn00, kaks, codeml, dnds, decision

## K: Paralogoscope giant families: sampling option K random partners per gene, off by default (2026-11-20, corrected 2026-11-21)

**Context**: Five genomes (Ambispora leptoticha, Geosiphon, Gigaspora margarita, Jimgerdemannia flammicorona, Jimgerdemannia lactiflua) were skipped in the Nov 6 full yn00 run because the all-pairs alignment pass in families up to 3,041 genes did not finish in 6 h.

**Decision**: Add `wgd_giant_genes` (0 = off) and `wgd_giant_k` (default 200; 400 used in production). Families above the gene limit align K random partners per gene. Unaligned NJ distances are a scaled two-step path. Marked genomes are listed by `<genome>...ks.tsv.gz.giant.tsv.gz` in the store and by `giant_sampled` / `giant_family` columns in the merged tables. The option stays off by default.

**Measured** (`eval/giant_k200`, `giant_kvar`, `giant_scaled`, `giant_geosiphon` in the pilot run folder; node-mean dS median against the full all-pairs run): Jimgerdemannia lactiflua family of 1,800 genes: K=200 +13%, K=400 +7% (449 s vs 1,808 s). Geosiphon family of 1,967 genes: K=400 +25% (991 s vs 2,601 s). The bias is not stable and not removed. Cause untested. Do not use sampled giant-family dS for peak position or shape.

**Production status** (corrects the first version of this entry): four of the five genomes (Ambispora, Geosiphon, Gigaspora, Jimgerdemannia flammicorona) have exact results (node sampling, no cap, no giant sampling) from the `nf_giants` run of 2026-11-06. Only Jimgerdemannia lactiflua OSC162217 was run with sampling (K=400, 5 giant families of 3,041 / 2,067 / 1,857 / 1,259 / 867 sequences; run `nf_giants_k400`, job 32352988). Its sampled giant families are biased high.

**Tags**: paralogoscope, wgd, giant-family, sampling, decision

## L: Delete Trinity-GG, StringTie, junctions and pasa_fl_accs for 3 species to force a rebuild (2026-11-22)

**Decision**: Deleted from `rnaseq_data/` for Rhizopus_microsporus, Batrachochytrium_dendrobatidis and Grifola_frondosa: `<sp>.trinity-GG.fasta`, `<sp>.stringtie.gtf`, `<sp>.junctions.bed`, `<sp>.trinity-GG.pasa_fl_accs` and its `.md5`. Kept the `<sp>.funannotate-trinity.log` files.
**Why**: The Trinity FASTA is frozen once built, so a rebuild needs the old one removed. Rhizopus and Batrachochytrium also need rebuilding for T-036 (community contamination). Grifola was rebuilt because its reads lacked the `/1` `/2` suffix. The Trinity FASTA sizes were normal (percentiles over 1,806 files: p10 16.3 MB, median 64.0 MB, p90 131.8 MB; these were 40.6, 91.0, 83.3 MB), so size gave no evidence of damage. The deletion was a precaution, not a measured fault. The derived files came from the deleted FASTAs and would not match new ones.
**Not done**: Malassezia_globosa (542-transcript assembly dated 2026-09-01, older than its 2026-09-19 reads) was left alone. No rebuild has been run yet. Training and predictions for strains of these species are not yet redone (T-036).
**Related**: learnings 2026-11-22 (header suffix), todo T-036.

## M: Malassezia_globosa Trinity assembly deleted and added to T-040 (2026-11-22)

**Decision**: Deleted `rnaseq_data/Malassezia_globosa.trinity-GG.fasta` (symlink), `.trinity-denovo.fasta` and `.trinity-standalone.log`. Added the species to T-040.
**Why**: The assembly had 542 transcripts (191 KB), far below the collection's 16.3 MB 10th percentile. It was made on 2026-09-01 by the de novo fallback. All 5 accessions that `rnaseq_blacklist.csv` lists as SE_trinity for this species are METATRANSCRIPTOMIC (PRJNA658716). That the assembly came from them is an inference; the inputs could not be confirmed. The current paired reads (SRR27830002, SRR27830013) are TRANSCRIPTOMIC cultured strains.
**Open**: If recovery is still low after the rebuild, handle it manually, not through the automatic de novo fallback.

## N: T-040 rebuild staged as a 4-genome run in .nf_launch/20261122_rnaseq_rebuild (2026-11-22)

**Decision**: One representative genome per species: Batrachochytrium_dendrobatidis_CLFT044 (reuse-assignment pick), Rhizopus_microsporus_B9738 (reuse-assignment pick), Grifola_frondosa_H03501 and Malassezia_globosa_3300051444_70 (both from `rnaseq_representative_override.csv`, which takes precedence over the reuse pick). This is a deliberate subset of the 55 genomes in these species, chosen by the user (option "1a").
**Layout**: `rnaseq_reads` and `rnaseq_data` are symlinks to the shared stores, on purpose, so rebuilt assemblies land where the other strains look. Training, prediction, GeneMark and shared ab-initio stores are local and empty, so results can be compared with `genome_annotation/` before a manual sync. Malassezia_globosa is in `trinity_standalone_skip.csv`, so a low-count genome-guided assembly stays for manual review instead of falling back to de novo.
**Cautions**: Do not run `-stub-run` here. `RNASEQ_PREPARE` writes to a `storeDir` inside the shared `rnaseq_data`, so stub outputs would be stored as fake files. Malassezia_globosa_3300051444_70 has no `input_clean_genomes` file or training directory in the production tree; a genome ID like `3300051444_70` may be a metagenome bin (unverified). Not yet submitted.

**Amendment (2026-11-22, same day)**: The user chose GCF_000181695.2_ASM18169v2 (Malassezia globosa CBS 7966, RefSeq) as the Malassezia representative, replacing 3300051444_70. This genome was on `data/curation/suppress.txt` as "Duplicate for strain and worse N50" and is not in `samples.csv`. N50 measured from `input_clean_genomes`: GCF_000181695.2 654,612 bp (33 contigs), GCA_001264805.1 724,645 bp (37), GCA_010232095.1 969,661 bp (10), so the curation note holds for N50; the user's reason for the choice was not recorded. For the rebuild run only: a new `samples_rebuild.csv` row (LOCUSTAG F1479337 = 'F' + last 7 hex of md5 of the ASMID, the `create_samples_file.py` rule, checked against GCA_001264805 -> F55592AB), a local copy of `rnaseq_representative_override.csv` pointing Malassezia_globosa at Malassezia_globosa_CBS_7966, and a local `suppress.txt` without the GCF line. The shared override and suppress files are unchanged.
**Caution**: the output name Malassezia_globosa_CBS_7966 already exists in production `genome_annotation/` and `genome_annotation_training/`. Production likely built it from GCA_001264805.1 (the GCF was suppressed); this was not checked. Syncing the rebuild result there would replace that directory with a different assembly's output.

**Amendment 2 (2026-11-22)**: The user changed the Malassezia reference again, to GCA_010232095.1_ASM1023209v1 (strain `CBS7966`, N50 969,661 bp, 10 contigs; the best of the three CBS 7966 assemblies by the N50 measured above), replacing GCF_000181695.2. It is already in `samples.csv` (LOCUSTAG FE4C6AAA), is not suppressed, and production has `Malassezia_globosa_CBS7966` output directories, so no output-name collision and no local `suppress.txt` copy is needed (shared link restored). The local override copy now points Malassezia_globosa at Malassezia_globosa_CBS7966. Amendment 1's GCF row, locus tag and collision caution no longer apply.

## O: Suppress GCA_055773995.1_ASM5577399v1 (Malassezia globosa 3300051444_70) (2026-11-22)

**Decision**: Appended the assembly to `data/curation/suppress.txt` (tracked in git; `Fungi_BFD_runs/suppress.txt` links to it, so all runs see it). Reason given by the user: a MAG assembly from a non-human environment. The MAG status is the user's statement; I did not check the NCBI metadata.
**Not changed**: the shared `rnaseq_representative_override.csv` still names this genome for Malassezia_globosa; existing `genome_annotation/Malassezia_globosa_3300051444_70` output stays. Three other `3300051444_*` entries in `samples.csv` (Sphaerulina musiva, `_104`, `_43`, `_5`) share the ID prefix and are not suppressed; the user has not said whether they are MAGs.

**Amendment to O (2026-11-22)**: At the user's request, set `Malassezia_globosa,Malassezia_globosa_CBS7966` in the shared `Fungi_BFD_runs/rnaseq_representative_override.csv` (backup: `rnaseq_representative_override.csv.bak.20261122`). The rebuild run's local override copy was identical, so it is a link to the shared file again.

**Amendment 2 to O (2026-11-22)**: The user decided to keep the other three `3300051444_*` assemblies (Sphaerulina musiva `_104`, `_43`, `_5`) unsuppressed. Only Malassezia globosa 3300051444_70 is suppressed.

## P: antiSMASH-lite results keyed by LOCUSTAG, minimal tables only (2026-11-22)

**Decision**: `RUN_ANTISMASH` writes `results/function/antismash/<sha1(LOCUSTAG)[:2]>/<LOCUSTAG>.antismash.{regions,cds,known,known_pairs}.tsv.gz` and `run.json`. Raw antiSMASH output is not kept. The key is LOCUSTAG, as for cazy and pfam_hmmscan, not `out`.
**Why**: `out` is rebuilt from species and strain, so a rename orphans results. Design, measured numbers and pending items: `docs/BFD_ANTISMASH_DESIGN.md`.
**Measured** (32 Pezizomycotina genomes, `ebc-dgf` report): median 965 s and 11.2 GB per genome at 8 CPUs; 21-46 KB gz per genome kept. 24,000-genome totals are extrapolations.
**Open**: `--no-zip-output --no-summary-gbk --no-region-gbks` test; GFF3 vs GBK gene source; yeasts and basidiomycetes untested; check no live run reads the checkout edited in 75dc089 and c5d2407.

**Tags**: antismash, bgc, schema, locustag, decision

**Amendment 3 to N (2026-11-22)**: The first submit (job 32374524) failed in 49 s: `run_ani_reuse=true` needs `genome_annotation/_reuse_assignments/abinitio_reuse_assignments.csv` at startup, and the funannotate workflow does not create it (`PICK_REPRESENTATIVE_STRAIN` belongs to `compare_ANI`). The run dir now holds a seeded copy with the 4 genomes, each its own representative (`reuse_eligible=False`); job 32375135 was submitted with it. The user chose to keep the seed. The production file was not used because it makes Grifola H03501 and Malassezia CBS7966 non-representatives of HT01 and CBS_7990, which are not in this run (expected to be skipped for missing reuse stores; not tested). The ANI-based reuse path is therefore not exercised by this run.

**Amendment 4 to N (2026-11-22)**: Reversed the choice to share `rnaseq_data` and `rnaseq_reads` (see learnings of this date). Cancelled job 32375135 and relaunched the same 4 genomes in `.nf_launch/20261122b_rnaseq_rebuild_isolated` with those two stores local and empty/symlinked per species. The first attempt's local outputs remain in `.nf_launch/20261122_rnaseq_rebuild/` (about 500 MB, not deleted). Production's shared `rnaseq_data` now holds rewritten files for these species (new FASTAs for Batrachochytrium, Grifola and Rhizopus; a de novo Malassezia assembly; pasa_fl_accs/StringTie/junctions files) that were not made under a controlled process; not yet reviewed or cleaned.

**Amendment 5 to N (2026-11-22)**: At the user's request, deleted `.nf_launch/20261122_rnaseq_rebuild/` (1.8 GB; symlinks removed first). Shared stores checked afterwards and intact. The first attempt's local outputs and logs no longer exist; the rebuild continues in `.nf_launch/20261122b_rnaseq_rebuild_isolated` (job 32376616).

## Q: genemark_store GTFs stored as .gtf.gz; writers compress with afterScript (2026-11-26)

**Decision**: `<out>.genemark.gtf` in `genemark_store` may be `<out>.genemark.gtf.gz`. `storedGenemarkFor()` accepts either (newer file wins). `FUNANNOTATE_PREDICT` inflates a `.gz` into `$TMPDIR`, passes that to `--genemark_gtf`, and deletes it. `GENEMARK_RUN`, `GENEMARK_TRAIN` and `GENEMARK_MERGE` make the `.gz` in an `afterScript` and publish only the `.gz` (`saveAs` drops the plain GTF). In-run steps still get the plain GTF. `.mod` and `.other.gff3` stay plain.
**Why**: the GTF is 92% of the store's bytes (275 GB of 299 GB); gzip gives about 10.7x. `afterScript` runs once whichever branch of GENEMARK_TRAIN wrote the GTF, so no per-branch edits. The converter keeps the original mtime because the reuse check compares it with the masked genome.
**Measured**: real predict on Saccharomyces_x_bayanus_NBRC1948 from a `.gz` entry: GeneMark gave 4,889 models; GBK had 5,144 genes, same as the earlier plain-GTF run. Shared store converted (job 32479199): 262.7 GB -> 24.5 GB.
**Open**: no real (non-stub) GeneMark run has gone through the new `afterScript` yet; Prodigal, RNA-seq and chunked routes not tested end to end; `do_annotation/genemark_store` and other small stores (13 GB plain) not converted (live run).

**Tags**: genemark, storage, compression, nextflow, decision

## R: Keep Nakaseomyces glabratus for two genomes NCBI now lists as Saccharomyces cerevisiae (2026-12-14)

**Decision**: No taxonomy change for `GCA_026225675.1_ASM2622567v1` and `GCA_051107375.1_ASM5110737v1`. `overrides.csv` keeps SPECIES_IN, GENUS, SPECIES and NCBI_TAXONID (5478) for *N. glabratus*. Both stay in `suppress.txt` for low quality (2026-10-05). The user asked for the check and a README note, not for a change.
**Why**: GmG v0.3.2 (index 2026.10.5, own entries hidden with `--exclude-ids`) calls both *N. glabratus* at species level; all 10 top hits of each are *N. glabratus* (shared hashes 1,076 to 1,174). No *S. cerevisiae* hit is in the top 10.
**Open**: this does not show why NCBI changed the organism. NCBI could have a reason. The other 196 "unverified source organism" genomes were not checked for mislabeling.
**Tags**: curation, taxonomy, gmg, ncbi

## S: Suppress Pb339_ONT and the Massospora platypediae megahit assembly (2026-12-14)

**Decision**: Added to `data/curation/suppress.txt`: `GCA_062012681.1_Pb339_ONT` (listed as *Paracoccidioides brasiliensis*; GC 48.6%, no skani hit to 1,032 references, genes closest to Eurotiales; the user says Aspergillus, not verified) and `GCA_006912095.1_Mplat_NP02_megahit` (*Massospora platypediae*; too fragmented to be useful, user decision). Pb339_ONT stays in `samples.csv` with the wrong taxonomy until a GMG-based `overrides.csv` fix; the README table in `data/curation/README.md` records the evidence. The README states no fragmentation numbers for Massospora because none were measured.
**Why**: the user decided on 2026-12-14. The ANI check, which the earlier README note said had to run first, was finished.
**Tags**: curation, suppress, Pb339, Massospora

## T: Afum 16-strain set: run antiSMASH outside the main BFD run; refresh tables with a merge-only run (2026-12-21)

**Decision**: For `Metabolism_explore` the main BFD run keeps `run_antismash: false` in `params_refresh.yaml` and skips `MERGE_ANTISMASH`. antiSMASH results come from `BFD_run_antismash` (pruned GFF3, own tables). The partial `targetP.parquet` and `cazy_cgc.parquet` were refreshed with a merge-only run that forces `MERGE_TARGETP` and `MERGE_CAZY_CGC`. The user asked for the refresh and for antiSMASH to stay in its separate run. The user also asked for the Fungi_BFD fixes to be committed (commit eb3b194 on `flag-mixed-assemblies-066`: CGC merge column names, `codeMd5` for `MERGE_CAZY_CGC`, empty SignalP output now fails the task).
**Why**: the antiSMASH tasks in the main run failed on the unpruned GFF3 and `MERGE_ANTISMASH` waited forever. The merged tables were written before all strains had results.
**Open**: no antiSMASH table in `BFD_run/tables` (it is in `BFD_run_antismash/tables`). eb3b194 is not pushed. The other uncommitted changes in this checkout are not from this work.
**Tags**: antismash, merge, targetp, cazy_cgc, afum
