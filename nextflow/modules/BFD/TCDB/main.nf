include { hashBucketForType; globAnyOf } from '../../common/utils.nf'

// Transporter classification: DIAMOND search of each proteome against TCDB
// (Transporter Classification Database, tcdb.org).
//
// Replaces the per-genome blastp task (about 10 min median, 5,025 tasks in the
// 2026-12-06 trace). DIAMOND --very-sensitive searches one proteome in about
// 20 s, so one task now processes tcdb_batch_size genomes (storeDir cannot skip
// single genomes of a batch, so the caller passes only genomes with no stored
// output, see BFD_FUNCTIONAL.nf). Same pattern as BATCH_AA_FREQ.
//
// Settings were chosen from the benchmark in Fungi_BFD_runs/BFD_function_full/tcdb_bench:
//   --masking 0        the default query masking (--masking 1) drops strong hits
//                      (bitscore >= 100) that blastp finds; masking 0 does not.
//   (no --comp-based-stats 0)  turning it off adds many hits blastp does not report.
//   --max-target-seqs  tcdb_max_hits (default 25). Top 5 filled the cap for 47% of
//                      queries; ranks 6-25 add a new TC family for 16% of queries.
// Output keeps the 12 blast tabular columns (-outfmt 6), one file per genome:
// <outdir>/tcdb/<bucket>/<locustag>.blasttab.gz, the same path as before, so
// MERGE_TCDB and merge_tcdb.py are unchanged. Results are NOT identical to the
// old blastp output: do not mix old and new files in one table.
process RUN_TCDB {
    tag        "${metas.size()} genomes, first ${metas[0].locustag}"
    label      'tcdb'
    storeDir   "${params.outdir}/tcdb"

    input:
        tuple val(metas), path(proteins)
        path(tcdb_fasta)

    output:
        // Name this batch's LOCUSTAGs in the pattern: storeDir treats a task as
        // done when its output pattern matches anything already in the store, so a
        // bare "*/*.blasttab.gz" would skip every batch after the first.
        path "*/${globAnyOf(metas.collect { m -> m.locustag })}.blasttab.gz", emit: blasttab

    script:
    def locustagList = metas.collect { m -> m.locustag }
    def protList     = proteins instanceof List ? proteins : [proteins]
    def cmds = [locustagList, protList].transpose().collect { locustag, prot ->
        def bucket = hashBucketForType('tcdb', locustag)
        def staged = prot.name
        def plain  = "${locustag}.query.faa"
        // Inflate/copy the staged (symlinked) proteome into the work dir, so the
        // container only needs the work dir bound, not each symlink's real parent.
        def get = staged.endsWith('.gz') ? "pigz -dc '${staged}' > ${plain}" : "cp -L '${staged}' ${plain}"
        """
        ${get} || { echo "[ERROR] cannot read ${staged}" >&2; exit 1; }
        mkdir -p ${bucket}
        apptainer exec --bind \${PWD}:\${PWD} ${params.tcdb_diamond_sif} diamond blastp \\
            -q ${plain} -d tcdb_dmnd \\
            -o ${bucket}/${locustag}.blasttab \\
            -p ${task.cpus} --very-sensitive --masking 0 \\
            --max-target-seqs ${params.tcdb_max_hits} \\
            -e ${params.tcdb_evalue} \\
            --outfmt 6 -t \${PWD} --quiet \\
            || { echo "[ERROR] diamond failed for ${locustag}" >&2; rm -f ${bucket}/${locustag}.blasttab; exit 1; }
        [ -f ${bucket}/${locustag}.blasttab ] || { echo "[ERROR] diamond wrote no output for ${locustag}" >&2; exit 1; }
        pigz ${bucket}/${locustag}.blasttab || { echo "[ERROR] pigz failed for ${locustag}" >&2; exit 1; }
        rm -f ${plain}
        """.stripIndent()
    }.join('\n')
    """
    # The task shell is 'bash -l' without -e, so every step checks its own status.
    # Without that, a failed search could leave an empty table that gets
    # compressed and cached by storeDir as a finished genome.
    module load apptainer
    cp -L ${tcdb_fasta} tcdb_local.fasta
    apptainer exec --bind \${PWD}:\${PWD} ${params.tcdb_diamond_sif} diamond makedb \\
        --in tcdb_local.fasta -d tcdb_dmnd --quiet \\
        || { echo "[ERROR] diamond makedb failed" >&2; exit 1; }
    ${cmds}
    """

    stub:
    def locustagList = metas.collect { m -> m.locustag }
    """
    ${ locustagList.collect { locustag ->
        def bucket = hashBucketForType('tcdb', locustag)
        "mkdir -p ${bucket} && printf '' | gzip > ${bucket}/${locustag}.blasttab.gz"
    }.join('\n') }
    """
}
