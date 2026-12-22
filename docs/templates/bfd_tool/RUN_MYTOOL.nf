// Copy to nextflow/modules/BFD/MYTOOL/main.nf and replace MYTOOL / mytool.
// One genome per task. If a genome takes only minutes, batch genomes instead
// (about 1-1.5 h per task): copy modules/BFD/TCDB/main.nf.
include { hashBucketForType; plainName; gzInflate; codeMd5 } from '../../common/utils.nf'

process RUN_MYTOOL {
    tag        "${meta.locustag}"
    label      'mytool'
    // One file per genome, in a hash bucket. Name the output by LOCUSTAG:
    // the merge filter and staleGuard() look files up by that name.
    storeDir   { "${params.outdir}/mytool/${hashBucketForType('mytool', meta.locustag)}" }

    input:
        tuple val(meta), path(proteins)

    output:
        path("${meta.locustag}.mytool.tsv.gz"), emit: results

    script:
    def plain = plainName(proteins)
    """
    set -euo pipefail
    ${gzInflate(proteins)}
    module load mytool
    mytool --threads ${task.cpus} ${plain} > ${meta.locustag}.mytool.tsv
    pigz ${meta.locustag}.mytool.tsv
    """

    stub:
    """
    printf 'protein_id\\thit\\tscore\\n' | gzip > ${meta.locustag}.mytool.tsv.gz
    """
}
