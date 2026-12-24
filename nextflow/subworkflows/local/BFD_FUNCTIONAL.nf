//
// BFD_FUNCTIONAL — the per-protein and per-genome functional-annotation tools and their merges.
//
// Each tool is independently gated by params.run_<tool>. Every RUN_* process is
// storeDir-cached, so a genome whose outputs already exist is skipped without
// -resume; staleGuard() first deletes any cached output older than one of the
// tool's input files, so a re-annotated genome forces a re-run of every tool.
//
// Merge scope (see MERGE_MODE below):
//   glob mode  — merge every result file in the output dir, including genomes from
//                previous runs. A sync barrier on this run's outputs ensures newly
//                written files are on disk before globbing; if a tool was not run
//                this session the barrier is an immediate Channel.of(true).
//   run mode   — merge only what this run produced.
//

include { RUN_PFAM      } from '../../modules/BFD/PFAM/main.nf'
include { RUN_CAZY      } from '../../modules/BFD/CAZY/main.nf'
include { CAZY_STORE    } from '../../modules/BFD/CAZY_STORE/main.nf'
include { RUN_MEROPS    } from '../../modules/BFD/MEROPS/main.nf'
include { RUN_SIGNALP   } from '../../modules/BFD/SIGNALP/main.nf'
include { RUN_TMHMM     } from '../../modules/BFD/TMHMM/main.nf'
include { RUN_TARGETP   } from '../../modules/BFD/TARGETP/main.nf'
include { TARGETP_STORE } from '../../modules/BFD/TARGETP_STORE/main.nf'
include { RUN_DEEPLOC   } from '../../modules/BFD/DEEPLOC/main.nf'
include { RUN_IDP       } from '../../modules/BFD/IDP/main.nf'
include { RUN_WOLFPSORT } from '../../modules/BFD/WOLFPSORT/main.nf'
include { RUN_PREDGPI   } from '../../modules/BFD/PREDGPI/main.nf'
include { RUN_SWISSPROT } from '../../modules/BFD/SWISSPROT/main.nf'

// ── New functional-annotation tools (2026-08-20 followup) ──────────────────
include { SETUP_KOFAM_DB  } from '../../modules/BFD/SETUP_KOFAM_DB/main.nf'
include { RUN_KOFAM       } from '../../modules/BFD/KOFAM/main.nf'
include { RUN_DEEPKOALA   } from '../../modules/BFD/DEEPKOALA/main.nf'
include { RUN_EGGNOG; COMPACT_EGGNOG } from '../../modules/BFD/EGGNOG/main.nf'
include { RUN_PHOBIUS     } from '../../modules/BFD/PHOBIUS/main.nf'
include { RUN_DEEPTMHMM   } from '../../modules/BFD/DEEPTMHMM/main.nf'
include { SETUP_TCDB_DB   } from '../../modules/BFD/SETUP_TCDB_DB/main.nf'
include { RUN_TCDB        } from '../../modules/BFD/TCDB/main.nf'
include { RUN_ANTISMASH   } from '../../modules/BFD/ANTISMASH/main.nf'
include { RUN_TRNASCAN    } from '../../modules/BFD/TRNASCAN/main.nf'
include { SETUP_RFAM_FUNGAL } from '../../modules/BFD/SETUP_RFAM_FUNGAL/main.nf'
include { RUN_INFERNAL    } from '../../modules/BFD/INFERNAL/main.nf'
include { SETUP_DBCAN_DB  } from '../../modules/BFD/SETUP_DBCAN_DB/main.nf'
include { RUN_CAZY_CGC    } from '../../modules/BFD/CAZY_CGC/main.nf'

include { MERGE_PFAM      } from '../../modules/BFD/MERGE_PFAM/main.nf'
include { MERGE_CAZY      } from '../../modules/BFD/MERGE_CAZY/main.nf'
include { MERGE_MEROPS    } from '../../modules/BFD/MERGE_MEROPS/main.nf'
include { MERGE_SWISSPROT } from '../../modules/BFD/MERGE_SWISSPROT/main.nf'
include { MERGE_SWISSPROT_GATHER } from '../../modules/BFD/MERGE_SWISSPROT_GATHER/main.nf'
include { BUILD_SWISSPROT_ANNOT } from '../../modules/BFD/BUILD_SWISSPROT_ANNOT/main.nf'
include { MERGE_SIGNALP   } from '../../modules/BFD/MERGE_SIGNALP/main.nf'
include { MERGE_TMHMM     } from '../../modules/BFD/MERGE_TMHMM/main.nf'
include { MERGE_TARGETP   } from '../../modules/BFD/MERGE_TARGETP/main.nf'
include { MERGE_DEEPLOC   } from '../../modules/BFD/MERGE_DEEPLOC/main.nf'
include { MERGE_IDP       } from '../../modules/BFD/MERGE_IDP/main.nf'
include { MERGE_WOLFPSORT } from '../../modules/BFD/MERGE_WOLFPSORT/main.nf'
include { MERGE_PREDGPI   } from '../../modules/BFD/MERGE_PREDGPI/main.nf'

include { MERGE_EGGNOG    } from '../../modules/BFD/MERGE_EGGNOG/main.nf'
include { MERGE_KOFAM     } from '../../modules/BFD/MERGE_KOFAM/main.nf'
include { MERGE_DEEPKOALA } from '../../modules/BFD/MERGE_DEEPKOALA/main.nf'
include { MERGE_PHOBIUS   } from '../../modules/BFD/MERGE_PHOBIUS/main.nf'
include { MERGE_DEEPTMHMM } from '../../modules/BFD/MERGE_DEEPTMHMM/main.nf'
include { MERGE_TCDB      } from '../../modules/BFD/MERGE_TCDB/main.nf'
include { MERGE_TF        } from '../../modules/BFD/MERGE_TF/main.nf'
include { MERGE_ANTISMASH } from '../../modules/BFD/MERGE_ANTISMASH/main.nf'
include { MERGE_TRNASCAN  } from '../../modules/BFD/MERGE_TRNASCAN/main.nf'
include { MERGE_INFERNAL  } from '../../modules/BFD/MERGE_INFERNAL/main.nf'
include { MERGE_CAZY_CGC  } from '../../modules/BFD/MERGE_CAZY_CGC/main.nf'

include { gatedGlobIn; toManifest; staleGuard; bucketedOutputs; mergeWanted; hashBucketForType; tablesDir } from '../../modules/common/utils.nf'

// Cached-output paths for staleGuard(). Protein-level tools name their outputs
// by LOCUSTAG (antiSMASH since 2026-11-21, tRNAscan-SE and Infernal since
// 2026-12-22); dbCAN CGC still uses meta.id. All are hash-bucketed under
// params.outdir/<type>/.
def byLocustag(String type, List suffixes) {
    return { m -> bucketedOutputs(params.outdir as String, type, m.locustag as String, suffixes) }
}
def byId(String type, List suffixes) {
    return { m -> bucketedOutputs(params.outdir as String, type, m.id as String, suffixes) }
}
// CAZY was the last type on the old one-subdirectory-per-genome layout keyed by
// meta.id; it moved to LOCUSTAG hash buckets on 2026-11-21 (see
// modules/BFD/CAZY/main.nf for why, and
// scripts/one-off/migrate_cazy_to_hash_buckets.py for the migration), so it is
// now an ordinary byLocustag() type like every other function/* tool.
def cazyOutputs(m) {
    byLocustag('cazy', ['.overview.tsv.gz', '.cazymes.tsv.gz', '.substrates.tsv.gz']).call(m)
}

// Root a gated glob in params.outdir. Globs for the hash-bucketed tools use
// "**/*.ext", not "*.ext" -- these directories are hash-bucketed one level
// deep (T-014); a flat glob would silently match nothing for any bucketed
// genome, the same silent-loss failure class already documented for
// gated-glob-vs-live-channel elsewhere in this repo (.living/learnings.md).
// CAZY is the one exception -- its own pre-existing per-genome-subdirectory
// layout (not a hash bucket) already uses "*/*.ext" and is unaffected.

// The per-genome files a merge reads, one channel item per file: this run's
// outputs, or a glob over everything ever produced (use_glob). `ran` says whether
// the RUN step executed this session -- when it did, its output channel is the
// sync barrier for the glob. Null when there is nothing to merge.
def mergeFiles(boolean useGlob, boolean ran, out_ch, String glob) {
    if (!useGlob) {
        return ran ? out_ch.flatten() : null
    }
    gatedGlobIn(ran ? out_ch.collect() : Channel.of(true), params.outdir, glob)
}

// Merge input for a tool: ONE manifest file that lists mergeFiles(). Every
// MERGE_* process here takes `path manifest`, never the files. Staging the files
// makes Nextflow write one `ln -s` line per file into nxf_stage(); at 48,706
// lines bash dumped core (exit 139, MERGE_IDP, 2026-12-21). One item also means
// one task: a channel of files would start one merge per genome, each
// overwriting the same table. See docs/ADDING_A_BFD_TOOL.md.
def mergeInput(boolean useGlob, boolean ran, out_ch, String glob, String name) {
    def fs = mergeFiles(useGlob, ran, out_ch, glob)
    fs == null ? null : toManifest(fs, "${name}.manifest.txt")
}

// RUN_KOFAM batches from a list of tuple(meta, proteins). A species with at least
// params.kofam_species_min genomes gets batches of its own, of at most
// params.kofam_batch_size_species genomes, split into nearly equal parts (17 genomes at
// 16 -> 9 + 8, not 16 + 1). Genomes of smaller species are pooled, sorted by species, in
// batches of params.kofam_batch_size. Everything is sorted (species, then LOCUSTAG), so
// the batches are the same on -resume.
def kofamBatches(List l) {
    def minSp   = params.kofam_species_min as int
    def bySp    = l.groupBy { it[0].species ?: '' }
    def batches = []
    def pool    = []
    bySp.keySet().sort().each { sp ->
        def items = bySp[sp].sort(false) { a, b -> a[0].locustag <=> b[0].locustag }
        if (sp && items.size() >= minSp) {
            def k = Math.ceil(items.size() / (params.kofam_batch_size_species as int)) as int
            batches.addAll(items.collate(Math.ceil(items.size() / k) as int))
        } else {
            pool.addAll(items)
        }
    }
    batches.addAll(pool.collate(params.kofam_batch_size as int))
    batches.collect { b -> tuple(b.collect { it[0] }, b.collect { it[1] }) }
}

workflow BFD_FUNCTIONAL {
    take:
    proteins_ch   // tuple(meta, proteins)
    genome_ch     // tuple(meta, gff3, genome) -- antiSMASH, tRNAscan-SE, Infernal
    cgc_ch        // tuple(meta, gff3, proteins) -- dbCAN CGC/PUL
    use_glob      // merge_all is set and no --taxon narrowing is active
    skip_merge

    main:
    def run_pfam      = params.run_pfam.toBoolean()
    def run_cazy      = params.run_cazy.toBoolean()
    def run_merops    = params.run_merops.toBoolean()
    def run_signalp   = params.run_signalp.toBoolean()
    def run_tmhmm     = params.run_tmhmm.toBoolean()
    def run_targetp   = params.run_targetp.toBoolean()
    def run_deeploc   = params.run_deeploc.toBoolean()
    def deeploc_model = params.deeploc_model.toString().toLowerCase()
    if (!(deeploc_model in ['fast', 'accurate']))
        error "deeploc_model must be Fast or Accurate, got '${params.deeploc_model}'"
    def run_idp       = params.run_idp.toBoolean()
    def run_wolfpsort = params.run_wolfpsort.toBoolean()
    def run_predgpi   = params.run_predgpi.toBoolean()
    def run_swissprot = params.run_swissprot.toBoolean()
    def run_swissprot_annot = params.run_swissprot_annot.toBoolean()
    def run_eggnog    = params.run_eggnog.toBoolean()
    def run_kofam     = params.run_kofam.toBoolean()
    def run_deepkoala = params.run_deepkoala.toBoolean()
    def run_phobius   = params.run_phobius.toBoolean()
    def run_deeptmhmm = params.run_deeptmhmm.toBoolean()
    def run_tcdb      = params.run_tcdb.toBoolean()
    def run_tf        = params.run_tf.toBoolean()
    def run_antismash = params.run_antismash.toBoolean()
    def run_trnascan  = params.run_trnascan.toBoolean()
    def run_infernal  = params.run_infernal.toBoolean()
    def run_cazy_cgc  = params.run_cazy_cgc.toBoolean()

    // ── Per-species RUN steps ────────────────────────────────────────────────
    if (run_pfam)
        RUN_PFAM(staleGuard(proteins_ch, byLocustag('pfam_hmmscan', ['.domtblout.gz', '.tblout.gz'])))
    // CAZY files of every genome in this run, one item per stored file: the
    // genomes already stored before this run plus the ones RUN_CAZY stores now
    // (RUN_CAZY is batched with a per-genome store and gets only the missing
    // genomes, see modules/BFD/CAZY/main.nf). Same set the old storeDir emitted.
    def cazy_files = Channel.empty()
    if (run_cazy) {
        def cazy_checked = staleGuard(proteins_ch, { m -> cazyOutputs(m) })
            .branch { meta, _prot ->
                done: cazyOutputs(meta).every { f -> f.exists() }
                todo: true
            }
        // 'store' searches each distinct protein once (modules/BFD/CAZY_STORE); 'direct' runs
        // dbcanlight per genome. Same output files either way.
        def cazy_mode = params.cazy_mode.toString()
        if (!(cazy_mode in ['store', 'direct']))
            error "cazy_mode must be store or direct, got '${params.cazy_mode}'"
        def cazy_stored
        if (cazy_mode == 'store') {
            CAZY_STORE(cazy_checked.todo)
            cazy_stored = CAZY_STORE.out.stored
        } else {
            RUN_CAZY(
                cazy_checked.todo
                    .buffer(size: (params.cazy_batch_size ?: 8) as int, remainder: true)
                    .map { batch -> tuple(batch.collect { it[0] }, batch.collect { it[1] }) }
            )
            cazy_stored = RUN_CAZY.out.stored
        }
        cazy_files = cazy_checked.done.flatMap { meta, _prot -> cazyOutputs(meta) }
            .mix(cazy_stored.splitText().map { line -> file(line.trim()) })
    }
    if (run_merops)
        RUN_MEROPS(staleGuard(proteins_ch, byLocustag('merops', ['.blasttab.gz'])))
    if (run_swissprot)
        RUN_SWISSPROT(staleGuard(proteins_ch, byLocustag('swissprot', ['.blasttab.gz'])))
    if (run_signalp)
        RUN_SIGNALP(staleGuard(proteins_ch, byLocustag('signalp', ['.signalp.gff3.gz', '.signalp.results.txt.gz'])))
    if (run_tmhmm)
        RUN_TMHMM(staleGuard(proteins_ch, byLocustag('tmhmm', ['.tmhmm_short.tsv.gz', '.tmhmm_results.tsv.gz'])))
    // TargetP: 'store' (default) runs each distinct 200-residue prefix once and keeps the result
    // in a persistent store; 'direct' runs targetp per genome. Same output files either way.
    def targetp_mode = params.targetp_mode.toString()
    if (!(targetp_mode in ['store', 'direct']))
        error "targetp_mode must be store or direct, got '${params.targetp_mode}'"
    def targetp_summary = null
    if (run_targetp) {
        if (targetp_mode == 'store') {
            TARGETP_STORE(proteins_ch)
            targetp_summary = TARGETP_STORE.out.summary
        } else {
            RUN_TARGETP(staleGuard(proteins_ch, byLocustag('targetP', ['_summary.targetp2.gz'])))
            targetp_summary = RUN_TARGETP.out.summary
        }
    }
    if (run_deeploc)
        RUN_DEEPLOC(staleGuard(proteins_ch, byLocustag('deeploc', [".deeploc_${deeploc_model}.csv.gz"])))
    if (run_idp)
        RUN_IDP(staleGuard(proteins_ch, byLocustag('aiupred', ['.aiupred.txt.gz', '.idp.csv.gz', '.idp_summary.csv.gz'])))
    if (run_wolfpsort)
        RUN_WOLFPSORT(staleGuard(proteins_ch, byLocustag('wolfpsort', ['.wolfpsort.results.txt.gz'])))
    if (run_predgpi)
        RUN_PREDGPI(staleGuard(proteins_ch, byLocustag('predgpi', ['.predgpi.gff3.gz'])))

    // ── New per-species RUN steps (2026-08-20 followup) ─────────────────────
    if (run_eggnog) {
        // Batched: one task takes eggnog_batch_size genomes, so the eggNOG DB copy to
        // node-local scratch is paid once per task, and the species cache can drop
        // sequences already annotated in other strains. storeDir cannot skip single
        // genomes of a batch: only genomes with no stored output go in. staleGuard()
        // first deletes outputs older than their proteins. Genomes are sorted by species
        // (then LOCUSTAG, so the batches are the same for -resume) so strains of one
        // species share a batch and its cache lookups.
        def egg_outs = byLocustag('eggnog', ['.emapper.annotations.gz'])
        def egg_todo = staleGuard(proteins_ch, egg_outs)
            .filter { meta, _prot -> !egg_outs.call(meta)[0].exists() }
        RUN_EGGNOG(
            egg_todo
                .toList()
                .flatMap { l ->
                    def sorted = l.sort(false) { a, b ->
                        ((a[0].species ?: '') <=> (b[0].species ?: '')) ?: (a[0].locustag <=> b[0].locustag)
                    }
                    sorted.collate(params.eggnog_batch_size as int).collect { batch ->
                        tuple(batch.collect { it[0] }, batch.collect { it[1] })
                    }
                }
        )
        // Merge this run's new cache rows into the species snapshots when all tasks are done.
        if (params.eggnog_use_cache.toString().toBoolean() && params.eggnog_compact.toString().toBoolean())
            COMPACT_EGGNOG(RUN_EGGNOG.out.annotations.collect())
    }
    if (run_kofam) {
        // Batched: one task searches the distinct protein sequences of its genomes once
        // (bin/kofam_batch.py). Run time follows the number of distinct sequences, not of
        // genomes: strains of one species share most sequences (16 A. fumigatus genomes:
        // 77% duplicates), genomes of different species almost none (1.9%). So batches
        // are packed by species (kofamBatches, above). Only genomes with no stored output go
        // in; staleGuard() first deletes outputs older than their proteins.
        def kofam_release = file(params.kofam_db_dir).toRealPath().getFileName().toString()
        SETUP_KOFAM_DB(Channel.value(kofam_release))
        def kofam_outs = byLocustag('kofam', ['.kofam.tsv.gz'])
        def kofam_todo = staleGuard(proteins_ch, kofam_outs)
            .filter { meta, _prot -> !kofam_outs.call(meta)[0].exists() }
        RUN_KOFAM(
            kofam_todo
                .toList()
                .flatMap { l -> kofamBatches(l) },
            SETUP_KOFAM_DB.out.pkl
        )
    }
    if (run_deepkoala) {
        // Batched like RUN_KOFAM: each distinct sequence of a batch is predicted once, so genomes
        // are sorted by species. Only genomes with no stored output go in.
        def dk_outs = byLocustag('deepkoala', [".deepkoala_${params.deepkoala_release}.tsv.gz"])
        RUN_DEEPKOALA(
            staleGuard(proteins_ch, dk_outs)
                .filter { meta, _prot -> !dk_outs.call(meta)[0].exists() }
                .toList()
                .flatMap { l ->
                    def sorted = l.sort(false) { a, b ->
                        ((a[0].species ?: '') <=> (b[0].species ?: '')) ?: (a[0].locustag <=> b[0].locustag)
                    }
                    sorted.collate(params.deepkoala_batch_size as int).collect { batch ->
                        tuple(batch.collect { it[0] }, batch.collect { it[1] })
                    }
                }
        )
    }
    if (run_phobius)
        RUN_PHOBIUS(staleGuard(proteins_ch, byLocustag('phobius', ['.phobius.short.txt.gz'])))
    if (run_deeptmhmm)
        RUN_DEEPTMHMM(staleGuard(proteins_ch, byLocustag('deeptmhmm', ['.deeptmhmm.gff3.gz'])))
    if (run_tcdb) {
        SETUP_TCDB_DB()
        // DIAMOND search is about 20 s per genome, so one task takes tcdb_batch_size
        // genomes. storeDir cannot skip single genomes of a batch: only genomes with
        // no stored output go in. staleGuard() first deletes outputs older than inputs.
        def tcdb_outs = byLocustag('tcdb', ['.blasttab.gz'])
        def tcdb_todo = staleGuard(proteins_ch, tcdb_outs)
            .filter { meta, _prot -> !tcdb_outs.call(meta)[0].exists() }
        RUN_TCDB(
            tcdb_todo
                .buffer(size: params.tcdb_batch_size as int, remainder: true)
                .map { batch -> tuple(batch.collect { it[0] }, batch.collect { it[1] }) },
            SETUP_TCDB_DB.out.fasta
        )
    }
    if (run_antismash) {
        // Batched: only genomes with no stored regions table go in, grouped into
        // antismash_batch_size per task (storeDir cannot skip single genomes of a
        // batch). staleGuard() first deletes outputs older than their inputs.
        def as_regions = byLocustag('antismash', ['.antismash.regions.tsv.gz'])
        def as_todo = staleGuard(genome_ch, as_regions)
            .filter { meta, _gff, _dna -> !as_regions.call(meta)[0].exists() }
        RUN_ANTISMASH(
            as_todo
                // Shuffle before batching. genome_ch follows samples.csv order, which is
                // taxonomic, so 10 consecutive rows are often one species and the
                // fragmented genomes of one species land in the same batch. Measured
                // 2026-11-25: 8 of 8 sampled batches were exactly 10 consecutive
                // samples.csv rows; e.g. F62C7CE2 and F863C518 (9,427 and 7,052 contigs,
                // 52,203 together) always shared a batch. Batch death rate at the 2 h
                // wall rises with the largest contig count (74% at >=7,000 contigs).
                // Shuffling spreads the slow genomes across batches.
                // Nextflow 26.04 has no .shuffle() operator, so collect, shuffle with a
                // fixed seed, and re-emit. The fixed seed gives the same order for the
                // same input list. Note: when a genome finishes, the list shrinks and
                // the order changes, so -resume cannot reuse a re-formed RUN_ANTISMASH
                // task. That is cheap here: a batch whose genomes are already stored
                // skips all 10 in seconds ([skip] in the module). Only genomes with no
                // regions table enter this channel.
                .toList()
                .map { l -> def c = new ArrayList(l); Collections.shuffle(c, new Random(42L)); c }
                .flatMap { it }
                .buffer(size: params.antismash_batch_size as int, remainder: true)
                .map { batch -> tuple(batch.collect { it[0] }, batch.collect { it[1] }, batch.collect { it[2] }) }
        )
    }
    if (run_trnascan)
        RUN_TRNASCAN(staleGuard(genome_ch, byLocustag('trnascan', ['.trnascan.no-overlaps.gff3.gz'])))
    if (run_infernal) {
        // Which Rfam models to search: 'fungal' = only families seen in fungi (speed),
        // 'full' = all of Rfam. See modules/BFD/INFERNAL/main.nf.
        def rfam_ch
        if (params.infernal_models == 'full') {
            rfam_ch = Channel.value(["${params.rfam_dbdir}/Rfam.cm", "${params.rfam_dbdir}/Rfam.clanin"])
        } else if (params.infernal_models == 'fungal') {
            def rfam_list = file(params.rfam_fungal_models, checkIfExists: true)
            // The Rfam release and the list decide the model file, so both are in its name.
            def key = ("${params.rfam_dbdir}\n" + rfam_list.text).md5().take(8)
            SETUP_RFAM_FUNGAL(Channel.value(rfam_list), "Rfam.fungal-${key}".toString())
            rfam_ch = SETUP_RFAM_FUNGAL.out.cm
                .combine(SETUP_RFAM_FUNGAL.out.clanin)
                .map { cm, clanin -> [cm.toString(), clanin.toString()] }
                .first()
        } else {
            error "infernal_models must be 'fungal' or 'full', not '${params.infernal_models}'"
        }
        RUN_INFERNAL(
            staleGuard(genome_ch.map { meta, _gff, dna -> tuple(meta, dna) }, byLocustag('infernal', ['.rfam.tblout.gz'])),
            rfam_ch
        )
    }
    def cgc_files = Channel.empty()
    if (run_cazy_cgc) {
        SETUP_DBCAN_DB()
        // RUN_CAZY_CGC reuses RUN_CAZY's dbCAN-sub hits (<locustag>.substrates.tsv.gz),
        // so each genome waits for its stored substrates table. With run_cazy off,
        // the stored file is read from disk; a genome without one is skipped with
        // a warning.
        def subs_ch = run_cazy
            ? cazy_files.filter { f -> f.name.endsWith('.substrates.tsv.gz') }
                        .map { f -> tuple(f.name - '.substrates.tsv.gz', f) }
            : cgc_ch.map { m, _gff, _pep -> tuple(m.locustag as String, cazyOutputs(m)[2]) }
                    .filter { _lt, f ->
                        if (!f.exists()) log.warn "RUN_CAZY_CGC: skipped, no ${f} (run RUN_CAZY first)"
                        f.exists()
                    }
        def cgc_out = byId('cazy_cgc', ['.cgc.tsv.gz'])
        def cgc_checked = staleGuard(
                cgc_ch
                    .map { m, gff, pep -> tuple(m.locustag as String, m, gff, pep) }
                    .join(subs_ch)
                    .map { _lt, m, gff, pep, subs -> tuple(m, gff, pep, subs) },
                cgc_out)
            .branch { m, _gff, _pep, _subs ->
                done: cgc_out.call(m)[0].exists()
                todo: true
            }
        // Batched with a per-genome store, like RUN_CAZY (modules/BFD/CAZY_CGC/main.nf).
        RUN_CAZY_CGC(
            cgc_checked.todo
                .buffer(size: (params.cazy_cgc_batch_size ?: 30) as int, remainder: true)
                .map { batch -> tuple(batch.collect { it[0] }, batch.collect { it[1] }, batch.collect { it[2] }, batch.collect { it[3] }) },
            SETUP_DBCAN_DB.out.db
        )
        cgc_files = cgc_checked.done.map { m, _gff, _pep, _subs -> cgc_out.call(m)[0] }
            .mix(RUN_CAZY_CGC.out.stored.splitText().map { line -> file(line.trim()) })
    }

    // ── MERGE steps ──────────────────────────────────────────────────────────
    // In glob mode a tool is merged even when it did not run this session, so
    // previously-computed genomes still make it into the table. In run mode a
    // tool that did not run has nothing to merge and is skipped.
    //
    // merge_outs collects one output channel from every MERGE_* process
    // actually invoked below, emitted as `sync` so BFD_MERGE can gate
    // BUILD_DUCKDB on it -- otherwise BUILD_DUCKDB's cache key has no
    // dependency on these tables at all, and -resume can reuse a stale
    // BFD.duckdb even after e.g. pfam.parquet changed (see 2026-08-15
    // incident: db/BFD.duckdb:pfam stayed single-strain while
    // tables/pfam.parquet had all 276 genomes).
    def merge_outs = []
    if (!skip_merge) {
        // MERGE_TF reads the same domtblout files, so pfam_in is built when
        // either table needs a merge (see merge_if_stale in utils.nf).
        def pfam_want = mergeWanted(run_pfam, 'MERGE_PFAM', params.outdir as String, ["pfam_hmmscan/**/*.domtblout.gz"], ['pfam.parquet'])
        def tf_want   = run_tf && mergeWanted(run_pfam, 'MERGE_TF', params.outdir as String, ["pfam_hmmscan/**/*.domtblout.gz"], ['tf_inventory.parquet'])
        def pfam_in = (pfam_want || tf_want) ? mergeInput(use_glob, run_pfam, run_pfam ? RUN_PFAM.out.domtbl : null, "pfam_hmmscan/**/*.domtblout.gz", 'pfam') : null
        if (pfam_in && pfam_want) {
            MERGE_PFAM(pfam_in)
            merge_outs << MERGE_PFAM.out.parquet
        }

        if ((use_glob || run_cazy) && mergeWanted(run_cazy, 'MERGE_CAZY', params.outdir as String,
                // One scan: overview/cazymes/substrates are written together.
                ["cazy/**/*.tsv.gz"],
                ['cazy.overview.parquet', 'cazy.cazymes_hmm.parquet'])) {
            def ov_out = run_cazy ? cazy_files.filter { f -> f.name.endsWith('.overview.tsv.gz') } : null
            def ca_out = run_cazy ? cazy_files.filter { f -> f.name.endsWith('.cazymes.tsv.gz') }  : null
            MERGE_CAZY(
                mergeInput(use_glob, run_cazy, ov_out, "cazy/**/*.overview.tsv.gz", 'cazy_overview'),
                mergeInput(use_glob, run_cazy, ca_out, "cazy/**/*.cazymes.tsv.gz", 'cazy_cazymes')
            )
            merge_outs << MERGE_CAZY.out.overview_parquet
            merge_outs << MERGE_CAZY.out.hmm_parquet
        }

        def merops_in = !mergeWanted(run_merops, 'MERGE_MEROPS', params.outdir as String, ["merops/**/*.blasttab.gz"], ['merops.parquet']) ? null : mergeInput(use_glob, run_merops, run_merops ? RUN_MEROPS.out.blasttab : null, "merops/**/*.blasttab.gz", 'merops')
        if (merops_in) {
            MERGE_MEROPS(merops_in)
            merge_outs << MERGE_MEROPS.out.parquet
        }

        // One-shot build of the SwissProt accession -> annotation tables
        // (swissprot_annot, swissprot_subject), independent of the per-genome
        // search engine (or of run_swissprot itself, so it can be refreshed
        // standalone). The hit tables reference swissprot_subject.sp_id, so the
        // subject table built in this run (or the published one) feeds them.
        def subject_ch = Channel.value(file("${tablesDir()}/swissprot_subject.parquet", glob: false))
        if (run_swissprot_annot && mergeWanted(false, 'BUILD_SWISSPROT_ANNOT', params.outdir as String, [], ['swissprot_annot.parquet', 'swissprot_subject.parquet'], [params.swissprot_dat], false)) {
            BUILD_SWISSPROT_ANNOT(Channel.of(file(params.swissprot_dat)))
            subject_ch = BUILD_SWISSPROT_ANNOT.out.subject.first()
            merge_outs << BUILD_SWISSPROT_ANNOT.out.annot_parquet
            merge_outs << BUILD_SWISSPROT_ANNOT.out.subject
        }

        // SwissProt hits: one MERGE_SWISSPROT task per genome bucket writes
        // tables/swissprot_hits/swissprot_hits.<bucket>.parquet, then
        // MERGE_SWISSPROT_GATHER writes swissprot_best + swissprot_subject_summary
        // (design: Fungi_BFD_runs/analysis/swissprot_design/REVIEW.md). A new
        // swissprot_dat changes sp_id, so it is a staleness input here.
        def swissprot_in = !mergeWanted(run_swissprot, 'MERGE_SWISSPROT', params.outdir as String, ["swissprot/**/*.blasttab.gz"], ['swissprot_best.parquet'], [params.swissprot_dat]) ? null : mergeFiles(use_glob, run_swissprot, run_swissprot ? RUN_SWISSPROT.out.blasttab : null, "swissprot/**/*.blasttab.gz")
        if (swissprot_in) {
            // The one merge that stages its files: at most one bucket (1/256 of the
            // genomes) per task, so the staging script stays short.
            def by_bucket = swissprot_in
                .map { f -> tuple(hashBucketForType('swissprot', f.name.tokenize('.')[0]), f) }
                .groupTuple(sort: true)
            MERGE_SWISSPROT(by_bucket.combine(subject_ch))
            MERGE_SWISSPROT_GATHER(MERGE_SWISSPROT.out.hits.collect(), subject_ch)
            merge_outs << MERGE_SWISSPROT.out.hits
            merge_outs << MERGE_SWISSPROT_GATHER.out.best
            merge_outs << MERGE_SWISSPROT_GATHER.out.summary
        }

        def signalp_in = !mergeWanted(run_signalp, 'MERGE_SIGNALP', params.outdir as String, ["signalp/**/*.signalp.gff3.gz"], ['signalp.signal_peptide.parquet']) ? null : mergeInput(use_glob, run_signalp, run_signalp ? RUN_SIGNALP.out.gff3 : null, "signalp/**/*.signalp.gff3.gz", 'signalp')
        if (signalp_in) {
            MERGE_SIGNALP(signalp_in)
            merge_outs << MERGE_SIGNALP.out.parquet
        }

        def tmhmm_in = !mergeWanted(run_tmhmm, 'MERGE_TMHMM', params.outdir as String, ["tmhmm/**/*.tmhmm_short.tsv.gz"], ['tmhmm.parquet']) ? null : mergeInput(use_glob, run_tmhmm, run_tmhmm ? RUN_TMHMM.out.short_tsv : null, "tmhmm/**/*.tmhmm_short.tsv.gz", 'tmhmm')
        if (tmhmm_in) {
            MERGE_TMHMM(tmhmm_in)
            merge_outs << MERGE_TMHMM.out.parquet
        }

        def targetp_in = !mergeWanted(run_targetp, 'MERGE_TARGETP', params.outdir as String, ["targetP/**/*_summary.targetp2.gz"], ['targetP.parquet']) ? null : mergeInput(use_glob, run_targetp, run_targetp ? targetp_summary : null, "targetP/**/*_summary.targetp2.gz", 'targetp')
        if (targetp_in) {
            MERGE_TARGETP(targetp_in)
            merge_outs << MERGE_TARGETP.out.parquet
        }

        // Only the selected model's files are merged (Fast and Accurate never mix).
        def deeploc_in = !mergeWanted(run_deeploc, 'MERGE_DEEPLOC', params.outdir as String, ["deeploc/**/*.deeploc_${deeploc_model}.csv.gz"], ['deeploc.parquet']) ? null : mergeInput(use_glob, run_deeploc, run_deeploc ? RUN_DEEPLOC.out.results : null, "deeploc/**/*.deeploc_${deeploc_model}.csv.gz", 'deeploc')
        if (deeploc_in) {
            MERGE_DEEPLOC(deeploc_in)
            merge_outs << MERGE_DEEPLOC.out.parquet
        }

        if ((use_glob || run_idp) && mergeWanted(run_idp, 'MERGE_IDP', params.outdir as String,
                ["aiupred/**/*.idp.csv.gz", "aiupred/**/*.idp_summary.csv.gz"],
                ['idp.parquet', 'idp_summary.parquet'])) {
            MERGE_IDP(
                mergeInput(use_glob, run_idp, run_idp ? RUN_IDP.out.idp_csv : null, "aiupred/**/*.idp.csv.gz", 'idp'),
                mergeInput(use_glob, run_idp, run_idp ? RUN_IDP.out.idp_summary_csv : null, "aiupred/**/*.idp_summary.csv.gz", 'idp_summary')
            )
            merge_outs << MERGE_IDP.out.idp
            merge_outs << MERGE_IDP.out.summary
        }

        def wolf_in = !mergeWanted(run_wolfpsort, 'MERGE_WOLFPSORT', params.outdir as String, ["wolfpsort/**/*.wolfpsort.results.txt.gz"], ['wolfpsort.parquet']) ? null : mergeInput(use_glob, run_wolfpsort, run_wolfpsort ? RUN_WOLFPSORT.out.results : null, "wolfpsort/**/*.wolfpsort.results.txt.gz", 'wolf')
        if (wolf_in) {
            MERGE_WOLFPSORT(wolf_in)
            merge_outs << MERGE_WOLFPSORT.out.parquet
        }

        def predgpi_in = !mergeWanted(run_predgpi, 'MERGE_PREDGPI', params.outdir as String, ["predgpi/**/*.predgpi.gff3.gz"], ['predgpi.parquet']) ? null : mergeInput(use_glob, run_predgpi, run_predgpi ? RUN_PREDGPI.out.gff3 : null, "predgpi/**/*.predgpi.gff3.gz", 'predgpi')
        if (predgpi_in) {
            MERGE_PREDGPI(predgpi_in)
            merge_outs << MERGE_PREDGPI.out.parquet
        }

        // ── New tools' MERGE steps (2026-08-20 followup) ────────────────────
        def eggnog_in = !mergeWanted(run_eggnog, 'MERGE_EGGNOG', params.outdir as String, ["eggnog/**/*.emapper.annotations.gz"], ['eggnog.parquet']) ? null : mergeInput(use_glob, run_eggnog, run_eggnog ? RUN_EGGNOG.out.annotations : null, "eggnog/**/*.emapper.annotations.gz", 'eggnog')
        if (eggnog_in) {
            MERGE_EGGNOG(eggnog_in)
            merge_outs << MERGE_EGGNOG.out.parquet
        }

        def kofam_in = !mergeWanted(run_kofam, 'MERGE_KOFAM', params.outdir as String, ["kofam/**/*.kofam.tsv.gz"], ['kofam.parquet']) ? null : mergeInput(use_glob, run_kofam, run_kofam ? RUN_KOFAM.out.results : null, "kofam/**/*.kofam.tsv.gz", 'kofam')
        if (kofam_in) {
            MERGE_KOFAM(kofam_in)
            merge_outs << MERGE_KOFAM.out.parquet
        }

        def dk_glob = "deepkoala/**/*.deepkoala_${params.deepkoala_release}.tsv.gz"
        def dk_in = !mergeWanted(run_deepkoala, 'MERGE_DEEPKOALA', params.outdir as String, [dk_glob], ['deepkoala.parquet']) ? null : mergeInput(use_glob, run_deepkoala, run_deepkoala ? RUN_DEEPKOALA.out.results : null, dk_glob, 'deepkoala')
        if (dk_in) {
            MERGE_DEEPKOALA(dk_in)
            merge_outs << MERGE_DEEPKOALA.out.parquet
        }

        def phobius_in = !mergeWanted(run_phobius, 'MERGE_PHOBIUS', params.outdir as String, ["phobius/**/*.phobius.short.txt.gz"], ['phobius.parquet']) ? null : mergeInput(use_glob, run_phobius, run_phobius ? RUN_PHOBIUS.out.short_txt : null, "phobius/**/*.phobius.short.txt.gz", 'phobius')
        if (phobius_in) {
            MERGE_PHOBIUS(phobius_in)
            merge_outs << MERGE_PHOBIUS.out.parquet
        }

        def deeptmhmm_in = !mergeWanted(run_deeptmhmm, 'MERGE_DEEPTMHMM', params.outdir as String, ["deeptmhmm/**/*.deeptmhmm.gff3.gz"], ['deeptmhmm.parquet']) ? null : mergeInput(use_glob, run_deeptmhmm, run_deeptmhmm ? RUN_DEEPTMHMM.out.gff3 : null, "deeptmhmm/**/*.deeptmhmm.gff3.gz", 'deeptmhmm')
        if (deeptmhmm_in) {
            MERGE_DEEPTMHMM(deeptmhmm_in)
            merge_outs << MERGE_DEEPTMHMM.out.parquet
        }

        def tcdb_in = !mergeWanted(run_tcdb, 'MERGE_TCDB', params.outdir as String, ["tcdb/**/*.blasttab.gz"], ['tcdb.parquet']) ? null : mergeInput(use_glob, run_tcdb, run_tcdb ? RUN_TCDB.out.blasttab.flatten() : null, "tcdb/**/*.blasttab.gz", 'tcdb')
        if (tcdb_in) {
            MERGE_TCDB(tcdb_in)
            merge_outs << MERGE_TCDB.out.parquet
        }

        // TF inventory is derived from the same domtblout files as MERGE_PFAM
        // (see bin/merge_tf_domains.py) -- gated on run_tf, but reuses pfam_in
        // computed above rather than re-globbing.
        if (tf_want && pfam_in) {
            MERGE_TF(pfam_in)
            merge_outs << MERGE_TF.out.parquet
        }

        def antismash_glob = "antismash/**/*.antismash.{regions,cds,known,known_pairs}.tsv.gz"
        def antismash_out  = run_antismash ? RUN_ANTISMASH.out.stored.splitText().map { line -> file(line.trim()) }.filter { f -> f.name =~ /\.antismash\.(regions|cds|known|known_pairs)\.tsv\.gz$/ } : null
        def antismash_in = !mergeWanted(run_antismash, 'MERGE_ANTISMASH', params.outdir as String, ["antismash/**/*.antismash.regions.tsv.gz"], ['bgc_cluster.parquet', 'bgc_cluster_gene.parquet', 'bgc_mibig_hit.parquet', 'bgc_mibig_pair.parquet']) ? null : mergeInput(use_glob, run_antismash, antismash_out, antismash_glob, 'antismash')
        if (antismash_in) {
            MERGE_ANTISMASH(antismash_in)
            merge_outs << MERGE_ANTISMASH.out.parquet << MERGE_ANTISMASH.out.gene << MERGE_ANTISMASH.out.hit << MERGE_ANTISMASH.out.pair
        }

        def trnascan_in = !mergeWanted(run_trnascan, 'MERGE_TRNASCAN', params.outdir as String, ["trnascan/**/*.trnascan.no-overlaps.gff3.gz"], ['trnascan.parquet']) ? null : mergeInput(use_glob, run_trnascan, run_trnascan ? RUN_TRNASCAN.out.gff3 : null, "trnascan/**/*.trnascan.no-overlaps.gff3.gz", 'trnascan')
        if (trnascan_in) {
            MERGE_TRNASCAN(trnascan_in)
            merge_outs << MERGE_TRNASCAN.out.parquet
        }

        def infernal_in = !mergeWanted(run_infernal, 'MERGE_INFERNAL', params.outdir as String, ["infernal/**/*.rfam.tblout.gz"], ['infernal_rfam.parquet']) ? null : mergeInput(use_glob, run_infernal, run_infernal ? RUN_INFERNAL.out.tblout : null, "infernal/**/*.rfam.tblout.gz", 'infernal')
        if (infernal_in) {
            MERGE_INFERNAL(infernal_in)
            merge_outs << MERGE_INFERNAL.out.parquet
        }

        def cazy_cgc_in = !mergeWanted(run_cazy_cgc, 'MERGE_CAZY_CGC', params.outdir as String, ["cazy_cgc/**/*.cgc.tsv.gz"], ['cazy_cgc.parquet']) ? null : mergeInput(use_glob, run_cazy_cgc, run_cazy_cgc ? cgc_files : null, "cazy_cgc/**/*.cgc.tsv.gz", 'cazy_cgc')
        if (cazy_cgc_in) {
            MERGE_CAZY_CGC(cazy_cgc_in)
            merge_outs << MERGE_CAZY_CGC.out.parquet
        }
    }

    emit:
    // Gating channel for BUILD_DUCKDB (see comment above merge_outs). Always
    // emits at least one item so downstream .collect()/.mix() callers never
    // stall waiting on an empty channel when skip_merge is set or no tool ran.
    // Under merge_if_stale an empty sync means "no functional table changed",
    // so BUILD_DUCKDB is not triggered by this subworkflow alone.
    sync = merge_outs ? merge_outs.inject(Channel.empty()) { acc, ch -> acc.mix(ch) }
         : (params.merge_if_stale.toBoolean() ? Channel.empty() : Channel.of(true))
}
