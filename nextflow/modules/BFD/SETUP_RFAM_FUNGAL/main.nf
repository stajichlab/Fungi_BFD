// Build the reduced Rfam model file that RUN_INFERNAL searches when
// params.infernal_models is 'fungal'.
//
// Why: only 338 of the 3,934 Rfam 14.5 families ever win a hit in 4,745 fungal
// genomes. The rest are bacterial, viral, plant and animal families, and
// searching them takes about 85% of the cmscan CPU time (benchmark in
// assets/rfam_fungal_models.NOTES.md). This is a speed choice for FUNGAL
// genomes only. Do not use it for bacteria, hosts or metagenomes.
//
// The list is one list for all fungi (assets/rfam_fungal_models.tsv), never a
// list per lineage.
//
// The file name carries the md5 of the list, so an edited list builds a new
// model file here and the footer of every tblout ("# Target file:") records
// which models that genome was searched with. A family that is absent from a
// table can mean "not searched": check the footer before reporting a loss.
process SETUP_RFAM_FUNGAL {
    label 'setup'

    storeDir { params.rfam_fungal_dbdir }

    input:
        path models
        val  tag

    output:
        path("${tag}.cm"),        emit: cm
        path("${tag}.cm.i1*"),    emit: index
        path("${tag}.clanin"),    emit: clanin
        path("${tag}.tsv"),       emit: list

    script:
    """
    set -euo pipefail
    module load apptainer
    export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
    RUN="apptainer exec --bind ${params.rfam_dbdir}:${params.rfam_dbdir},\${PWD}:\${PWD},\$TMPDIR:\$TMPDIR ${params.infernal_sif}"
    cp ${models} ${tag}.tsv
    awk -F'\\t' 'NR > 1 { print \$1 }' ${tag}.tsv > accessions.txt
    WANT=\$(wc -l < accessions.txt)
    \$RUN cmfetch -o ${tag}.cm -f ${params.rfam_dbdir}/Rfam.cm accessions.txt
    GOT=\$(grep -c '^INFERNAL1' ${tag}.cm)
    if [ "\$WANT" -eq 0 ] || [ "\$GOT" -ne "\$WANT" ]; then
        echo "ERROR: \$GOT models fetched for \$WANT listed families" >&2; exit 1
    fi
    \$RUN cmpress ${tag}.cm
    # cmscan stops when the clan file names a model that is not in the CM file.
    awk 'NR == FNR { if (\$1 == "NAME") have[\$2] = 1; next }
         { line = \$1; n = 0; for (i = 2; i <= NF; i++) if (\$i in have) { line = line "\\t" \$i; n++ } if (n) print line }' \\
        ${tag}.cm ${params.rfam_dbdir}/Rfam.clanin > ${tag}.clanin
    """

    stub:
    """
    cp ${models} ${tag}.tsv
    touch ${tag}.cm ${tag}.cm.i1f ${tag}.cm.i1i ${tag}.cm.i1m ${tag}.cm.i1p ${tag}.clanin
    """
}
