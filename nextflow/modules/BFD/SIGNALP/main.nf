include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'

process RUN_SIGNALP {
    tag        "${meta.locustag}"
    label      'signalp'
    storeDir   { "${params.outdir}/signalp/${hashBucketForType('signalp', meta.locustag)}" }

    input:
        tuple val(meta), path(proteins)

    output:
        path("${meta.locustag}.signalp.gff3.gz"),         emit: gff3
        path("${meta.locustag}.signalp.results.txt.gz"),  emit: results

    script:
    def proteins_plain = plainName(proteins)
    """
    ${gzInflate(proteins)}
    module load signalp/6-gpu
    OUTD=\$(mktemp -d)
    signalp6 -od \$OUTD -org euk --mode fast -format none \\
        -fasta ${proteins_plain} --write_procs ${task.cpus} -bs 100
    # signalp6 can exit 0 without output (for example when torch has no kernel for the GPU:
    # "no CUDA device was found"). Without this check, pigz stores empty .gz files in storeDir
    # and the task looks successful. Fail the task instead so that errorStrategy can retry it.
    for f in output.gff3 prediction_results.txt; do
        if [ ! -s "\$OUTD/\$f" ]; then
            echo "ERROR: signalp6 produced no \$f for ${meta.locustag} on \$(hostname)" >&2
            exit 1
        fi
    done
    pigz -c \$OUTD/output.gff3             > ${meta.locustag}.signalp.gff3.gz
    pigz -c \$OUTD/prediction_results.txt  > ${meta.locustag}.signalp.results.txt.gz
    rm -rf \$OUTD
    """

    stub:
    """
    printf '##gff-version 3\\n' | gzip > ${meta.locustag}.signalp.gff3.gz
    printf '# SignalP-6.0\\n'   | gzip > ${meta.locustag}.signalp.results.txt.gz
    """
}
