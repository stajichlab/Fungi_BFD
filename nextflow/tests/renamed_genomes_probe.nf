#!/usr/bin/env nextflow
// Probe for test_renamed_genomes.py: calls assertNoRenamedGenomes() on `LOCUSTAG<TAB>name` lines.
nextflow.enable.dsl = 2
include { assertNoRenamedGenomes } from '../modules/common/utils.nf'

workflow {
    assertNoRenamedGenomes(file(params.rows_file).readLines().collect { l ->
        def (tag, id) = l.split('\t')
        [locustag: tag, id: id]
    })
    println 'CHECK_PASSED'
}
