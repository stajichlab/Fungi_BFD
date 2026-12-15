include { hashBucketForType; gzInflate } from '../../common/utils.nf'

process CALC_GENE_STATS {
    label    'genestats'
    tag      "${meta.locustag}"
    storeDir { "${params.genome_stats_outdir}/gene_stats/${hashBucketForType('gene_stats', meta.locustag)}" }

    input:
    tuple val(meta), path(gff_file), path(dna_file)

    output:
    path "${meta.locustag}.gene_info.csv.gz",        emit: gene_info
    path "${meta.locustag}.gene_exons.csv.gz",       emit: gene_exons
    path "${meta.locustag}.gene_CDS.csv.gz",         emit: gene_CDS
    path "${meta.locustag}.gene_introns.csv.gz",     emit: gene_introns
    path "${meta.locustag}.gene_transcripts.csv.gz", emit: gene_transcripts
    path "${meta.locustag}.gene_trnas.csv.gz",       emit: gene_trnas
    path "${meta.locustag}.gene_proteins.csv.gz",    emit: gene_proteins

    script:
    """
    set -euo pipefail
    ${gzInflate(dna_file)}
    source /etc/profile.d/modules.sh 2>/dev/null || true
    module load biopython
    module load bedtools/2.30.0
    python3 ${projectDir}/bin/build_genestats_table.py \\
        ${gff_file} \\
        -d . \\
        ${params.trna_dir ? "--trna_dir ${params.trna_dir}" : ''} \\
        -o .
    pigz gene_info.csv gene_exons.csv gene_CDS.csv gene_introns.csv \\
         gene_transcripts.csv gene_trnas.csv gene_proteins.csv
    for f in gene_info gene_exons gene_CDS gene_introns gene_transcripts gene_trnas gene_proteins; do
        mv \${f}.csv.gz ${meta.locustag}.\${f}.csv.gz
    done
    """

    stub:
    """
    for f in gene_info gene_exons gene_CDS gene_introns gene_transcripts gene_trnas gene_proteins; do
        printf 'id\\n' | gzip > ${meta.locustag}.\${f}.csv.gz
    done
    """
}
