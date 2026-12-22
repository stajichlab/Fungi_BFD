include { hashBucketForType; globAnyOf; codeMd5 } from '../../common/utils.nf'

// KOfam (KEGG Orthology HMM) annotation, KofamScan-equivalent, with pyhmmer.
//
// One task takes a batch of genomes (params.kofam_batch_size, sorted by species so strains
// of one species share a batch). bin/kofam_batch.py:
//   1. reads every protein of the batch and keeps each distinct sequence once
//      (sha256 of the upper-case sequence, trailing '*' removed, as in bin/eggnog_cache.py);
//   2. loads the serialized KOfam DB (SETUP_KOFAM_DB) once and runs one threaded pyhmmer
//      hmmsearch of every KO HMM that has a threshold against the distinct sequences;
//   3. writes one <bucket>/<locustag>.kofam.tsv.gz per genome: the KOs at or above their
//      ko_list bit-score threshold, with E-values computed for that genome's own size.
//
// Same result as KofamScan 1.3.0 (exec_annotation, which runs hmmsearch -T 0 once per KO):
// C. glabrata CBS138, 5,311 proteins, KOfam 2023-07-11 -- see the kofam_batch.py docstring
// for the rules and docs/KOFAM.md for the checks and timings. It is not pykofamsearch's own
// CLI: that drops hits with E > 0.01 before the threshold test, which can lose hits for the
// 169 KOs whose threshold is below 30 bits, and it loads the DB once per genome.
//
// Image: params.kofam_sif (~/projects/containers/pykofamsearch_container, pyhmmer 0.10.15).
// The DB is not in the image; the pickle and the protein files are bound in.
process RUN_KOFAM {
    tag        "${metas.size()} genomes, first ${metas[0].locustag}"
    label      'kofam'
    storeDir   "${params.outdir}/kofam"

    input:
        tuple val(metas), path(proteins)
        path(pkl)

    output:
        // Name this batch's LOCUSTAGs in the pattern: storeDir treats a task as done when
        // its output pattern matches anything already in the store, so a bare
        // "*/*.kofam.tsv.gz" would skip every batch after the first.
        path "*/${globAnyOf(metas.collect { m -> m.locustag })}.kofam.tsv.gz", emit: results

    script:
    def protList = proteins instanceof List ? proteins : [proteins]
    def manifest = [metas, protList].transpose().collect { m, p ->
        "${m.locustag}\t${p.name}\t${hashBucketForType('kofam', m.locustag)}/${m.locustag}.kofam.tsv.gz"
    }.join('\n')
    """
    # code md5 (task cache key): ${codeMd5(['bin/kofam_batch.py'])}
    set -euo pipefail
    cat > genomes.tsv <<'KOFAM_MANIFEST_EOF'
${manifest}
KOFAM_MANIFEST_EOF
    module load apptainer
    # Protein files and the pickle may be symlinks to other /bigdata dirs: bind their real
    # parent dirs too, or apptainer cannot follow them.
    BINDS="\${PWD}:\${PWD},${projectDir}/bin:${projectDir}/bin"
    for f in ${protList.collect { it.name }.join(' ')} ${pkl}; do
        d=\$(dirname "\$(readlink -f "\$f")")
        case ",\$BINDS," in *",\$d:\$d,"*) ;; *) BINDS="\$BINDS,\$d:\$d" ;; esac
    done
    apptainer exec --bind "\$BINDS" ${params.kofam_sif} \\
        python ${projectDir}/bin/kofam_batch.py --db ${pkl} --manifest genomes.tsv \\
        --threads ${task.cpus} --threshold-scale ${params.kofam_threshold_scale} --stats kofam_stats.tsv
    cat kofam_stats.tsv
    """

    stub:
    def cmds = metas.collect { m ->
        def bucket = hashBucketForType('kofam', m.locustag)
        "mkdir -p ${bucket} && printf 'id_protein\\tid_ko\\tthreshold\\tscore\\tevalue\\tscore_type\\tdefinition\\tenzyme_commission\\n' | gzip > ${bucket}/${m.locustag}.kofam.tsv.gz"
    }.join('\n')
    """
    ${cmds}
    """
}
