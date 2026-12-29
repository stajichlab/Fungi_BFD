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
    # The pipeline shell is "bash -l": without this line a failed command does not stop the script.
    # Set after the module load, and without -u, because environment scripts use unset variables.
    set -eo pipefail
    OUTD=\$(mktemp -d)
    trap 'rm -rf "\$OUTD"' EXIT
    signalp6 -od \$OUTD -org euk --mode fast -format none \\
        -fasta ${proteins_plain} --write_procs ${task.cpus} -bs 100
    # signalp6 can exit 0 without output (no usable GPU). storeDir never redoes a stored file, so check the
    # .gz files here: one result row per protein, gff3 agrees with the results (bin/check_signalp_output.py).
    pigz -c \$OUTD/output.gff3             > \$OUTD/gff3.gz
    pigz -c \$OUTD/prediction_results.txt  > \$OUTD/results.txt.gz
    python3 ${projectDir}/bin/check_signalp_output.py --fasta ${proteins_plain} \\
        --results \$OUTD/results.txt.gz --gff3 \$OUTD/gff3.gz || {
        echo "ERROR: SignalP output of ${meta.locustag} rejected on \$(hostname)" >&2; exit 1; }
    # Only checked files get the names that Nextflow stores.
    mv \$OUTD/gff3.gz        ${meta.locustag}.signalp.gff3.gz
    mv \$OUTD/results.txt.gz ${meta.locustag}.signalp.results.txt.gz
    """

    stub:
    """
    printf '##gff-version 3\\n' | gzip > ${meta.locustag}.signalp.gff3.gz
    printf '# SignalP-6.0\\n'   | gzip > ${meta.locustag}.signalp.results.txt.gz
    """
}
