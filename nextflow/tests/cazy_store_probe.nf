// Runs CAZY_STORE alone on a two-column TSV (locustag, protein FASTA).
// nextflow run tests/cazy_store_probe.nf -c nextflow.config -profile BFD --probe_genomes g.tsv --outdir out --cazy_store_dir store
include { CAZY_STORE } from '../modules/BFD/CAZY_STORE/main.nf'
workflow {
    CAZY_STORE(Channel.fromPath(params.probe_genomes).splitCsv(sep: '\t').map { r -> tuple([id: r[0], locustag: r[0]], file(r[1])) })
    CAZY_STORE.out.stored.splitText().view { it.trim() }
}
