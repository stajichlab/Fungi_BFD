include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'

// CAZyme Gene Cluster (CGC) / Polysaccharide Utilization Locus (PUL)
// prediction -- item #7 (dbCAN CGC/PUL) from the functional-annotation
// followups. dbcanlight (RUN_CAZY's tool) has no cgc mode, so this runs the
// full run_dbcan CLI instead, via dbCAN 5.2.9 (params.dbcan_cgc_sif -- see
// profile_BFD.config for why this isn't the originally-suggested
// haidyi/run_dbcan:latest image), against the separate full DB set
// SETUP_DBCAN_DB stages.
//
// CLI verified 2026-08-20 by pulling the real image and running
// `run_dbcan easy_CGC --help`; it matches nf-core/funcscan's
// RUNDBCAN_EASYCGC module (same image version).
//
// Rewritten 2026-12-19 (branch cazy-cgc-fix):
//  * GFF dialect. Until this date every cgc.tsv.gz was header-only (8,627 of
//    8,627). --gff_type NCBI_prok expects gene -> CDS; funannotate GFF3 is
//    gene -> mRNA -> CDS, so no gene was mapped and cgc_finder found nothing.
//    Now: NCBI_euk, plus protein_id=<Parent> added to each CDS line, so the
//    CDS maps to the protein ID in the FASTA (the mRNA ID, e.g. XXX_000001-T1).
//  * Fungal TF search. run_dbcan defaults to --no-fungi --prokaryotic (no
//    fungal TF HMM, bacterial TF DIAMOND). Fungi need --fungi --no-prokaryotic.
//  * Reused dbCAN-sub hits. The dbCAN-sub search (53,411 HMMs) was 86% of the
//    easy_CGC time, and RUN_CAZY already runs the same search with dbcanlight.
//    This process takes RUN_CAZY's <locustag>.substrates.tsv.gz, writes it as
//    run_dbcan's dbCANsub_hmm_results.tsv, and runs only CAZyme_annotation
//    (DIAMOND + dbCAN.hmm), gff_process and cgc_finder. Test on Alternaria
//    alternata H15 with V15 DBs (job 33342910): every stock-easy_CGC CAZyme
//    (655) and every CGC protein (1,347) is also found here; this run finds
//    6 more CAZymes and 4 more CGCs (290 of 291 stock CGCs identical). Time
//    132 s against 967 s for stock easy_CGC (8 CPUs).
//    RUN_CAZY and SETUP_DBCAN_DB must read the same release
//    (params.dbcan_cazy_src).
process RUN_CAZY_CGC {
    tag        "${meta.id}"
    label      'cazy_cgc'
    storeDir   { "${params.outdir}/cazy_cgc/${hashBucketForType('cazy_cgc', meta.id)}" }

    input:
        tuple val(meta), path(gff3), path(proteins), path(substrates)
        path(dbcan_db)

    output:
        path("${meta.id}.cgc.tsv.gz"), emit: cgc

    script:
    def gff3_plain = plainName(gff3)
    def proteins_plain = plainName(proteins)
    // run_dbcan's dbCANsub_hmm_results.tsv header (dbCAN 5.2.9). dbcanlight's
    // substrates.tsv has the same 13 columns in the same order; run_dbcan adds
    // a 14th, the HMM file name.
    def sub_header = ['Subfam Name', 'Subfam Composition', 'Subfam EC', 'Substrate', 'HMM Length',
                      'Target Name', 'Target Length', 'i-Evalue', 'HMM From', 'HMM To',
                      'Target From', 'Target To', 'Coverage', 'HMM File Name'].join('\\t')
    """
    set -o pipefail
    ${gzInflate(gff3)}
    ${gzInflate(proteins)}
    module load apptainer
    export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
    # ${proteins_plain} may be a symlink Nextflow staged from outside \$PWD;
    # bind its real parent dir too, or apptainer won't see the target.
    PROT_REAL_DIR=\$(dirname \$(readlink -f ${proteins_plain}))
    # SETUP_DBCAN_DB links the CAZy files in dbcan_dbdir to a local CAZyDB
    # release (params.dbcan_cazy_src). Bind the parent of the real release dir.
    # With no source set, the dbcan_dbdir bind already covers everything.
    CAZY_SRC="${params.dbcan_cazy_src ?: ''}"
    if [ -n "\$CAZY_SRC" ]; then CAZY_REAL_DIR=\$(dirname \$(readlink -f "\$CAZY_SRC")); else CAZY_REAL_DIR=${params.dbcan_dbdir}; fi
    SING_BINDS="--bind \${PWD}:\${PWD},${params.dbcan_dbdir}:${params.dbcan_dbdir},\${CAZY_REAL_DIR}:\${CAZY_REAL_DIR},\${PROT_REAL_DIR}:\${PROT_REAL_DIR},\$TMPDIR:\$TMPDIR"
    RUN="apptainer exec \${SING_BINDS} ${params.dbcan_cgc_sif} run_dbcan"

    # GFF3: add protein_id=<Parent> to each CDS (see the module comment).
    awk -F'\\t' 'BEGIN{OFS="\\t"} \$3=="CDS"{ if (match(\$9,/Parent=[^;]+/)) { p=substr(\$9,RSTART+7,RLENGTH-7); sub(/;?\$/,";protein_id="p";",\$9) } } {print}' \\
        ${gff3_plain} > cgc_input.gff3

    OUTD=\$(mktemp -d -p \$PWD cgc_out.XXXXXX)
    # dbcanlight substrates.tsv -> run_dbcan dbCANsub_hmm_results.tsv. run_dbcan
    # separates EC numbers and substrates with ';' (dbcanlight: '|' and ',').
    {
        printf '%b\\n' '${sub_header}'
        zcat -f ${substrates} | awk -F'\\t' 'BEGIN{OFS="\\t"} NR>1{gsub(/\\|/,";",\$3); gsub(/,/,";",\$4); print \$0,"dbCAN-sub"}'
    } > \${OUTD}/dbCANsub_hmm_results.tsv

    \$RUN CAZyme_annotation \\
        --input_raw_data ${proteins_plain} \\
        --mode protein \\
        --methods diamond,hmm \\
        --output_dir \${OUTD} \\
        --db_dir ${params.dbcan_dbdir} \\
        --threads ${task.cpus}
    \$RUN gff_process \\
        --fungi --no-prokaryotic \\
        --input_gff cgc_input.gff3 \\
        --gff_type NCBI_euk \\
        --output_dir \${OUTD} \\
        --db_dir ${params.dbcan_dbdir} \\
        --threads ${task.cpus}
    \$RUN cgc_finder --output_dir \${OUTD}

    test -s \${OUTD}/cgc_standard_out.tsv
    pigz -c \${OUTD}/cgc_standard_out.tsv > ${meta.id}.cgc.tsv.gz
    rm -rf \${OUTD} cgc_input.gff3
    """

    stub:
    """
    printf 'CGC_id\\n' | gzip > ${meta.id}.cgc.tsv.gz
    """
}
