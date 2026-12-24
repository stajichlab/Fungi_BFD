include { hashBucketForType } from '../../common/utils.nf'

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
//  * BATCHED: one task handles params.cazy_cgc_batch_size genomes,
//    params.cazy_cgc_batch_parallel at a time, each with
//    task.cpus / cazy_cgc_batch_parallel CPUs. PER-GENOME STORE, no storeDir
//    (same pattern as RUN_ANTISMASH and RUN_CAZY): each genome's
//    <LOCUSTAG>.cgc.tsv.gz is written to params.outdir/cazy_cgc/<bucket>/ as soon
//    as it finishes (temp name + mv), so a failed or preempted batch keeps the
//    finished genomes. The caller drops genomes with a stored table before
//    batching. Output `stored` lists the stored paths of the batch.
//  * Named by LOCUSTAG since 2026-12-23, like every other per-genome tool; before
//    that by meta.id, the `<out>` tag, which a taxonomic rename changes.
//    scripts/one-off/migrate_cgc_to_locustag.py renames the stored files. That
//    script and this module go together: the caller skips a genome when its file
//    exists, so either one alone re-runs every genome (24,317 stored files).
process RUN_CAZY_CGC {
    tag        "${metas instanceof List ? metas[0].id + '+' + (metas.size() - 1) : metas.id}"
    label      'cazy_cgc'
    // No storeDir: the script writes to the store itself (see above).

    input:
        tuple val(metas), path(gff3s), path(proteins), path(substrates)
        path(dbcan_db)

    output:
        path("stored.txt"), emit: stored   // absolute paths of the stored files, one per line

    script:
    def metaList = metas instanceof List ? metas : [metas]
    def gffList  = gff3s instanceof List ? gff3s : [gff3s]
    def protList = proteins instanceof List ? proteins : [proteins]
    def subList  = substrates instanceof List ? substrates : [substrates]
    def par  = Math.max(1, (params.cazy_cgc_batch_parallel ?: 1) as int)
    def cpus_each = Math.max(1, task.cpus.intdiv(par))
    def store = "${params.outdir}/cazy_cgc"
    // One line per genome: LOCUSTAG GFF3 PROTEINS SUBSTRATES BUCKET (xargs -n 5).
    def rows = [metaList, gffList, protList, subList].transpose().collect { m, g, p, su ->
        "${m.locustag} ${g.name} ${p.name} ${su.name} ${hashBucketForType('cazy_cgc', m.locustag as String)}"
    }.join('\n')
    def stored = metaList.collect { m ->
        "${store}/${hashBucketForType('cazy_cgc', m.locustag as String)}/${m.locustag}.cgc.tsv.gz"
    }.join('\n')
    // run_dbcan's dbCANsub_hmm_results.tsv header (dbCAN 5.2.9). dbcanlight's
    // substrates.tsv has the same 13 columns in the same order; run_dbcan adds
    // a 14th, the HMM file name.
    def sub_header = ['Subfam Name', 'Subfam Composition', 'Subfam EC', 'Substrate', 'HMM Length',
                      'Target Name', 'Target Length', 'i-Evalue', 'HMM From', 'HMM To',
                      'Target From', 'Target To', 'Coverage', 'HMM File Name'].join('\\t')
    """
    module load apptainer
    export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
    # SETUP_DBCAN_DB links the CAZy files in dbcan_dbdir to a local CAZyDB
    # release (params.dbcan_cazy_src). Bind the parent of the real release dir.
    # With no source set, the dbcan_dbdir bind already covers everything.
    # Proteins are inflated or copied into the work dir, so no input symlink
    # target needs a bind.
    CAZY_SRC="${params.dbcan_cazy_src ?: ''}"
    if [ -n "\$CAZY_SRC" ]; then CAZY_REAL_DIR=\$(dirname \$(readlink -f "\$CAZY_SRC")); else CAZY_REAL_DIR=${params.dbcan_dbdir}; fi
    export CG_RUN="apptainer exec --bind \${PWD}:\${PWD},${params.dbcan_dbdir}:${params.dbcan_dbdir},\${CAZY_REAL_DIR}:\${CAZY_REAL_DIR},\$TMPDIR:\$TMPDIR ${params.dbcan_cgc_sif} run_dbcan"
    export CG_DB='${params.dbcan_dbdir}'
    export CG_STORE='${store}'
    export CG_CPUS=${cpus_each}
    export CG_ROOT=\$PWD
    export CG_SUBHDR='${sub_header}'

    # Process one genome: 1. skip if already stored, 2. run in the task work dir,
    # 3. write the table to the store (temp file + mv).
    one() {
        set -euo pipefail
        local id=\$1 gff=\$2 prot=\$3 subs=\$4 bucket=\$5
        local dest=\$CG_STORE/\$bucket
        if [ -s "\$dest/\$id.cgc.tsv.gz" ]; then
            echo "[skip] \$id already stored"
            return 0
        fi
        local w=\$CG_ROOT/g_\$id
        rm -rf \$w; mkdir -p \$w/out
        if [[ \$prot == *.gz ]]; then pigz -dc "\$prot" > \$w/in.faa; else cp -L "\$prot" \$w/in.faa; fi
        # GFF3: add protein_id=<Parent> to each CDS (see the module comment).
        zcat -f "\$gff" | awk -F'\\t' 'BEGIN{OFS="\\t"} \$3=="CDS"{ if (match(\$9,/Parent=[^;]+/)) { p=substr(\$9,RSTART+7,RLENGTH-7); sub(/;?\$/,";protein_id="p";",\$9) } } {print}' > \$w/in.gff3
        # dbcanlight substrates.tsv -> run_dbcan dbCANsub_hmm_results.tsv. run_dbcan
        # separates EC numbers and substrates with ';' (dbcanlight: '|' and ',').
        {
            printf '%b\\n' "\$CG_SUBHDR"
            zcat -f "\$subs" | awk -F'\\t' 'BEGIN{OFS="\\t"} NR>1{gsub(/\\|/,";",\$3); gsub(/,/,";",\$4); print \$0,"dbCAN-sub"}'
        } > \$w/out/dbCANsub_hmm_results.tsv
        \$CG_RUN CAZyme_annotation --input_raw_data \$w/in.faa --mode protein --methods diamond,hmm \\
            --output_dir \$w/out --db_dir \$CG_DB --threads \$CG_CPUS
        \$CG_RUN gff_process --fungi --no-prokaryotic --input_gff \$w/in.gff3 --gff_type NCBI_euk \\
            --output_dir \$w/out --db_dir \$CG_DB --threads \$CG_CPUS
        \$CG_RUN cgc_finder --output_dir \$w/out
        test -s \$w/out/cgc_standard_out.tsv
        mkdir -p "\$dest"
        pigz -c \$w/out/cgc_standard_out.tsv > "\$dest/.\$id.cgc.tsv.gz.tmp.\$\$"
        mv "\$dest/.\$id.cgc.tsv.gz.tmp.\$\$" "\$dest/\$id.cgc.tsv.gz"
        rm -rf \$w
        echo "[done] \$id"
    }
    export -f one

    cat > genomes.list <<'LIST_EOF'
${rows}
LIST_EOF

    # xargs keeps running the other genomes when one fails and exits 123 at the end.
    xargs -a genomes.list -P ${par} -n 5 bash -c 'one "\$@"' _

    # Every genome of the batch must now be in the store.
    cat > stored.txt <<'STORED_EOF'
${stored}
STORED_EOF
    while read -r f; do test -s "\$f" || { echo "[ERROR] missing \$f" >&2; exit 1; }; done < stored.txt
    """

    stub:
    // Stub writes under stub_store/ in the task dir, never into the real store.
    def metaList = metas instanceof List ? metas : [metas]
    def cmds = metaList.collect { m ->
        def d = "stub_store/${hashBucketForType('cazy_cgc', m.locustag as String)}"
        "mkdir -p ${d} && printf 'CGC_id\\n' | gzip > ${d}/${m.locustag}.cgc.tsv.gz && echo \"\$PWD/${d}/${m.locustag}.cgc.tsv.gz\" >> stored.txt"
    }.join('\n')
    """
    : > stored.txt
    ${cmds}
    """
}
