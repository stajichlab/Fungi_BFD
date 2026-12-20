// Test harness for TARGETP_STORE (not part of the pipeline).
//   nextflow run targetp_store_test.nf -c conf/test_targetp_store.config --test_list genomes.tsv --outdir OUT
// genomes.tsv: id TAB locustag TAB protein_fasta
nextflow.enable.dsl = 2
include { TARGETP_STORE } from './modules/BFD/TARGETP_STORE/main.nf'

workflow {
    ch = Channel.fromPath(params.test_list)
        .splitCsv(sep: '\t')
        .map { r -> tuple([id: r[0], locustag: r[1]], file(r[2])) }
    TARGETP_STORE(ch)
    TARGETP_STORE.out.summary.view { "written: ${it.name}" }
}
