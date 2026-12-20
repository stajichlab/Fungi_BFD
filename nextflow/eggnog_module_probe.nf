#!/usr/bin/env nextflow
//
// Throwaway probe that runs the real RUN_EGGNOG module (no other BFD step) on the genomes
// listed in --genomes: a TSV with header LOCUSTAG, SPECIES, PROTEINS. It repeats the batching
// of BFD_FUNCTIONAL.nf (sort by species then LOCUSTAG, collate by eggnog_batch_size). Used to
// compare the cache + scratch-DB output with existing emapper output, see
// Fungi_BFD_runs/BFD_function_full/eggnog_bench/cache_e2e.
//
nextflow.enable.dsl = 2

include { RUN_EGGNOG } from './modules/BFD/EGGNOG/main.nf'

params.genomes = null

workflow {
    if (!params.genomes) error "--genomes is required"
    def ch = Channel.fromPath(params.genomes)
        .splitCsv(header: true, sep: '\t')
        .map { r -> tuple([locustag: r.LOCUSTAG, species: r.SPECIES], file(r.PROTEINS)) }
    RUN_EGGNOG(
        ch.toList().flatMap { l ->
            def sorted = l.sort(false) { a, b ->
                ((a[0].species ?: '') <=> (b[0].species ?: '')) ?: (a[0].locustag <=> b[0].locustag)
            }
            sorted.collate(params.eggnog_batch_size as int).collect { batch ->
                tuple(batch.collect { it[0] }, batch.collect { it[1] })
            }
        }
    )
}
