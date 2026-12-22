include { hashBucketForType; globAnyOf; codeMd5 } from '../../common/utils.nf'

// DeepKOALA (github.com/zhaoxi120/deepkoala): KEGG Orthology assignment with a small GRU network.
//
// One task takes a batch of genomes (params.deepkoala_batch_size, sorted by species so strains of
// one species share a batch). bin/deepkoala_batch.py keeps each distinct sequence once, runs
// deepkoala on them, and writes one <bucket>/<locustag>.deepkoala_<release>.tsv.gz per genome with
// one row per protein. See docs/DEEPKOALA.md.
//
// The model release is part of the file name, so releases never mix in the store or in
// MERGE_DEEPKOALA's glob. The models are not in the image (KEGG terms); they are bound in.
process RUN_DEEPKOALA {
    tag        "${metas.size()} genomes, first ${metas[0].locustag}"
    label      'deepkoala'
    storeDir   "${params.outdir}/deepkoala"

    input:
        tuple val(metas), path(proteins)

    output:
        // Name this batch's LOCUSTAGs: storeDir treats a task as done when its pattern matches
        // anything already stored (see RUN_KOFAM).
        path "*/${globAnyOf(metas.collect { m -> m.locustag })}.deepkoala_${params.deepkoala_release}.tsv.gz", emit: results

    script:
    def protList = proteins instanceof List ? proteins : [proteins]
    def manifest = [metas, protList].transpose().collect { m, p ->
        "${m.locustag}\t${p.name}\t${hashBucketForType('deepkoala', m.locustag)}/${m.locustag}.deepkoala_${params.deepkoala_release}.tsv.gz"
    }.join('\n')
    def gpu = params.deepkoala_gpu.toBoolean()
    """
    # code md5 (task cache key): ${codeMd5(['bin/deepkoala_batch.py'])}
    set -euo pipefail
    cat > genomes.tsv <<'DEEPKOALA_MANIFEST_EOF'
${manifest}
DEEPKOALA_MANIFEST_EOF
    module load apptainer
    # Protein files may be symlinks to other dirs, which apptainer can only follow if they are
    # bound. Bind the top-level dir of each real path (/bigdata), not every genome's own dir: a
    # list of 1,500 dirs is longer than the 128 KB limit for one environment variable.
    TMPD=\${SCRATCH:-\$PWD}
    BINDS="\$PWD,${projectDir}/bin,\$TMPD,${params.deepkoala_db_dir}:/opt/deepkoala/resources:ro"
    BINDS="\$BINDS,\$(cut -f2 genomes.tsv | xargs -d '\\n' readlink -f | cut -d/ -f1-2 | sort -u | paste -sd,)"
    export APPTAINER_BIND="\$BINDS"
    apptainer exec ${gpu ? '--nv' : ''} ${params.deepkoala_sif} \\
        python ${projectDir}/bin/deepkoala_batch.py --manifest genomes.tsv \\
        --release ${params.deepkoala_release} --device ${gpu ? 'cuda' : 'cpu'} \\
        --tmp "\$TMPD" --stats deepkoala_stats.tsv
    cat deepkoala_stats.tsv
    """

    stub:
    def cmds = metas.collect { m ->
        def bucket = hashBucketForType('deepkoala', m.locustag)
        "mkdir -p ${bucket} && printf 'id_protein\\tid_ko\\tprobability\\tthreshold\\tabove_threshold\\tdefinition\\tenzyme_commission\\n' | gzip > ${bucket}/${m.locustag}.deepkoala_${params.deepkoala_release}.tsv.gz"
    }.join('\n')
    """
    ${cmds}
    """
}
