include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'

// Phobius has no public container -- it's an academic-license binary
// (phobius.binf.ku.dk), not redistributable on bioconda/biocontainers, so
// unlike the other new tools in this batch it stays on the host Lmod module
// (phobius/1.01, confirmed present) rather than singularity. Same constraint
// funannotate's own phobius/1.01 dependency (see profile_funannotate.config's
// `Loading requirement: ... phobius/1.01 ...`) already lives with.
process RUN_PHOBIUS {
    tag        "${meta.locustag}"
    label      'phobius'
    storeDir   { "${params.outdir}/phobius/${hashBucketForType('phobius', meta.locustag)}" }

    input:
        tuple val(meta), path(proteins)

    output:
        path("${meta.locustag}.phobius.short.txt.gz"), emit: short_txt

    script:
    def proteins_plain = plainName(proteins)
    """
    ${gzInflate(proteins)}
    module load phobius
    # phobius.pl rejects the whole file (exit 100) if one sequence holds a '*' (in-frame stop), so
    # clean_proteins.py drops a final '*' and recodes an internal one to X. The task shell has no
    # -e: without the checks below that failure left a header-only table that storeDir kept as a
    # finished genome (6,274 of 24,354 genomes, 2026-12-21).
    python3 ${projectDir}/bin/clean_proteins.py -i ${proteins_plain} -o phobius_in.faa || exit 1
    phobius.pl -short phobius_in.faa > ${meta.locustag}.phobius.short.txt \\
        || { echo "[ERROR] phobius.pl failed for ${meta.locustag}" >&2; exit 1; }
    NSEQ=\$(grep -c '^>' phobius_in.faa)
    NROW=\$(( \$(wc -l < ${meta.locustag}.phobius.short.txt) - 1 ))
    if [ "\$NSEQ" -ne "\$NROW" ]; then
        echo "[ERROR] ${meta.locustag}: \$NSEQ proteins but \$NROW Phobius rows" >&2; exit 1
    fi
    rm -f phobius_in.faa
    pigz ${meta.locustag}.phobius.short.txt
    """

    stub:
    """
    printf 'SEQENCE_ID  TM  SP  Prediction\\n' | gzip > ${meta.locustag}.phobius.short.txt.gz
    """
}
