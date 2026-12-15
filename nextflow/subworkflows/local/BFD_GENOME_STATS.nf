//
// BFD_GENOME_STATS — per-genome sequence and annotation statistics.
//
// Every process here is storeDir-cached per genome (BUSCO additionally per
// lineage, so switching to a finer-grained lineage produces a distinct file
// without invalidating the coarser one). staleGuard() deletes any cached
// output older than any of its inputs first, so a re-annotated genome recomputes.
//
// The two frequency steps are batched rather than one-job-per-genome to amortise
// SLURM startup: planFreq() decides once, before anything runs, which genomes
// still need computing, and emits the cached ones separately so BFD_MERGE can
// build a merge list that does not race the batch jobs (see plan item 13).
//

include { BATCH_AA_FREQ    } from '../../modules/BFD/BATCH_AA_FREQ/main.nf'
include { BATCH_CODON_FREQ } from '../../modules/BFD/BATCH_CODON_FREQ/main.nf'
include { CALC_INTERGENIC  } from '../../modules/BFD/CALC_INTERGENIC/main.nf'
include { CALC_GENE_STATS  } from '../../modules/BFD/CALC_GENE_STATS/main.nf'
include { CALC_ASM_STATS   } from '../../modules/BFD/CALC_ASM_STATS/main.nf'
include { BATCH_TELOMERES  } from '../../modules/BFD/BATCH_TELOMERES/main.nf'
include { BUSCO_GENOME     } from '../../modules/BFD/BUSCO_GENOME/main.nf'
include { BUSCO_PEP        } from '../../modules/BFD/BUSCO_PEP/main.nf'

include { clearIfStale; staleGuard; bucketedOutputs } from '../../modules/common/utils.nf'

// Split a per-genome frequency channel into genomes whose output already exists
// and genomes that still need computing.
//
// The exists() test happens exactly once, here, at channel-construction time and
// therefore before any BATCH_* task has run — so both the batch contents and the
// merge's file list are deterministic. Previously the merge rebuilt its file list
// by re-testing exists() on expected output paths while BATCH_* was still
// publishing, and publishDir copies asynchronously *after* a task completes, so
// MERGE_AA_FREQ / MERGE_CODON_FREQ fired or not depending on who won the race.
//
// Expected path is keyed by LOCUSTAG (both aa_freq and codon_freq are
// annotation-derived, not assembly-level) inside its hash bucket -- must match
// exactly what BATCH_AA_FREQ/BATCH_CODON_FREQ (#20) actually write, or every
// genome misclassifies as "todo" and gets recomputed regardless of what's
// already on disk.
def planFreq(ch, String subdir, String suffix, String keyField = 'locustag') {
    ch.map { meta, input ->
        def out = bucketedOutputs(params.genome_stats_outdir as String, subdir, meta[keyField] as String, [".${suffix}"])[0]
        clearIfStale(input, [out])
        tuple(meta, input, out, out.exists())
    }
    .branch {
        cached: it[3]
        todo  : !it[3]
    }
}

// Collate the not-yet-computed genomes into jobs of batch_size genomes.
def batchFreq(todo_ch, int batch_size = params.freq_batch_size as int) {
    todo_ch
        .map { meta, input, _out, _cached -> tuple(meta, input) }
        .buffer(size: batch_size, remainder: true)
        .map { batch -> tuple(batch.collect { it[0] }, batch.collect { it[1] }) }
}

workflow BFD_GENOME_STATS {
    take:
    aa_freq_ch       // tuple(meta, proteins)
    codon_freq_ch    // tuple(meta, cds)
    intergenic_ch    // tuple(meta, gff)
    gene_stats_ch    // tuple(meta, gff, genome)
    asm_stats_ch     // tuple(meta, genome)  (meta.asmid set)
    telomeres_ch     // tuple(meta, genome)  (meta.asmid set)
    busco_genome_ch  // tuple(meta, genome)  (meta.lineage set)
    busco_pep_ch     // tuple(meta, proteins)  (meta.lineage set)

    main:
    def stats = params.genome_stats_outdir as String

    def aa_plan    = null
    def codon_plan = null

    if (params.run_aa_freq.toBoolean()) {
        aa_plan = planFreq(aa_freq_ch, 'aa_freq', 'aa_freq.csv.gz')
        BATCH_AA_FREQ(batchFreq(aa_plan.todo))
    }
    if (params.run_codon_freq.toBoolean()) {
        codon_plan = planFreq(codon_freq_ch, 'codon_freq', 'codon_freq.csv.gz')
        BATCH_CODON_FREQ(batchFreq(codon_plan.todo))
    }

    if (params.run_intergenic.toBoolean())
        CALC_INTERGENIC(staleGuard(intergenic_ch, { m ->
            bucketedOutputs(stats, 'intergenic_stats', m.locustag as String, ['.gene_intergenic_distances.csv.gz'])
        }))

    if (params.run_gene_stats.toBoolean())
        CALC_GENE_STATS(staleGuard(gene_stats_ch, { m ->
            bucketedOutputs(stats, 'gene_stats', m.locustag as String,
                ['gene_info', 'gene_exons', 'gene_CDS', 'gene_introns',
                 'gene_transcripts', 'gene_trnas', 'gene_proteins'].collect { t -> ".${t}.csv.gz" })
        }))

    if (params.run_asm_stats.toBoolean())
        CALC_ASM_STATS(staleGuard(asm_stats_ch, { m ->
            bucketedOutputs(stats, 'asm_stats', m.asmid as String, ['.stats.txt'])
        }))

    // Telomeres are batched (several seconds per genome, a few minutes for
    // fragmented assemblies). Keyed by ASMID, in the telomeres directory. The
    // directory was renamed from telomeres_v2 on 2026-12-01 with no regeneration.
    def telomere_plan = null
    if (params.run_telomeres.toBoolean()) {
        telomere_plan = planFreq(telomeres_ch, 'telomeres', 'telomeres.tsv.gz', 'asmid')
        BATCH_TELOMERES(batchFreq(telomere_plan.todo, params.telomere_batch_size as int))
    }

    if (params.run_busco_genome.toBoolean())
        BUSCO_GENOME(staleGuard(busco_genome_ch, { m ->
            bucketedOutputs(stats, 'BUSCO_genome', m.asmid as String, [".BUSCO_summary.${m.lineage}.txt"])
        }))

    if (params.run_busco_pep.toBoolean())
        BUSCO_PEP(staleGuard(busco_pep_ch, { m ->
            bucketedOutputs(stats, 'BUSCO_protein', m.locustag as String, [".BUSCO_summary.${m.lineage}.txt"])
        }))

    emit:
    // Emitted for BFD_MERGE. The *_plan channels carry the genomes that were
    // already cached; the BATCH_* outputs carry the ones this run computed.
    aa_cached      = aa_plan    ? aa_plan.cached.map    { it[2] } : Channel.empty()
    codon_cached   = codon_plan ? codon_plan.cached.map { it[2] } : Channel.empty()
    aa_csv         = params.run_aa_freq.toBoolean()      ? BATCH_AA_FREQ.out.csv    : Channel.empty()
    codon_csv      = params.run_codon_freq.toBoolean()   ? BATCH_CODON_FREQ.out.csv : Channel.empty()
    intergenic_csv = params.run_intergenic.toBoolean()   ? CALC_INTERGENIC.out.csv  : Channel.empty()
    asm_stats      = params.run_asm_stats.toBoolean()    ? CALC_ASM_STATS.out.stats : Channel.empty()
    telomeres_cached = telomere_plan ? telomere_plan.cached.map { it[2] } : Channel.empty()
    telomeres      = params.run_telomeres.toBoolean()    ? BATCH_TELOMERES.out.tsv  : Channel.empty()
    busco_genome   = params.run_busco_genome.toBoolean() ? BUSCO_GENOME.out.summary : Channel.empty()
    gene_stats     = params.run_gene_stats.toBoolean()
        ? CALC_GENE_STATS.out.gene_info
              .mix(CALC_GENE_STATS.out.gene_exons)
              .mix(CALC_GENE_STATS.out.gene_CDS)
              .mix(CALC_GENE_STATS.out.gene_introns)
              .mix(CALC_GENE_STATS.out.gene_transcripts)
              .mix(CALC_GENE_STATS.out.gene_trnas)
              .mix(CALC_GENE_STATS.out.gene_proteins)
        : Channel.empty()
}
