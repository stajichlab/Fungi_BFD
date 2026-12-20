include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'
include { tflibSetup } from '../TARGETP_STORE/main.nf'

process RUN_TARGETP {
    tag        "${meta.locustag}"
    label      'targetp'
    storeDir   { "${params.outdir}/targetP/${hashBucketForType('targetP', meta.locustag)}" }

    input:
        tuple val(meta), path(proteins)

    output:
        path("${meta.locustag}_summary.targetp2.gz"), emit: summary

    script:
    def proteins_plain = plainName(proteins)
    """
    set -euo pipefail
    ${gzInflate(proteins)}
    module load targetp
    ${tflibSetup()}
    SC="\${SCRATCH:-}"; if [ -z "\$SC" ] || [ ! -d "\$SC" ]; then SC="\$PWD"; fi
    TMPD=\$(mktemp -d -p "\$SC")
    trap 'rm -rf "\$TMPD"' EXIT
    targetp -batch 50 -tmp \$TMPD -format short \\
        -fasta ${proteins_plain} -org non-pl -prefix ${meta.locustag}
    pigz -f ${meta.locustag}_summary.targetp2
    """

    stub:
    """
    printf '# TargetP-2.0\\n' | gzip > ${meta.locustag}_summary.targetp2.gz
    """
}
