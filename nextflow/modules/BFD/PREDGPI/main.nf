include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'

process RUN_PREDGPI {
    tag        "${meta.locustag}"
    label      'predgpi'
    storeDir   { "${params.outdir}/predgpi/${hashBucketForType('predgpi', meta.locustag)}" }

    input:
        tuple val(meta), path(proteins)

    output:
        path("${meta.locustag}.predgpi.gff3.gz"), emit: gff3

    script:
    def proteins_plain = plainName(proteins)
    """
    ${gzInflate(proteins)}
    module load predgpi
    # predgpi.py stops with an error at the first protein that has a '*' (in-frame stop) in its last
    # 40 residues, so clean_proteins.py drops a final '*' and recodes an internal one to X. The
    # task shell has no -e: without the checks below the partial table was kept as a finished
    # genome (1,802 of 24,354 genomes, 2026-12-21).
    python3 ${projectDir}/bin/clean_proteins.py -i ${proteins_plain} -o predgpi_in.faa || exit 1
    predgpi.py -f predgpi_in.faa -m gff3 -o ${meta.locustag}.predgpi.gff3 \\
        || { echo "[ERROR] predgpi.py failed for ${meta.locustag}" >&2; exit 1; }
    NSEQ=\$(grep -c '^>' predgpi_in.faa)
    NOUT=\$(grep -v '^#' ${meta.locustag}.predgpi.gff3 | cut -f1 | sort -u | wc -l)
    if [ "\$NSEQ" -ne "\$NOUT" ]; then
        echo "[ERROR] ${meta.locustag}: \$NSEQ proteins but \$NOUT in the PredGPI table" >&2; exit 1
    fi
    rm -f predgpi_in.faa
    pigz ${meta.locustag}.predgpi.gff3
    """

    stub:
    """
    printf '##gff-version 3\\n' | gzip > ${meta.locustag}.predgpi.gff3.gz
    """
}
