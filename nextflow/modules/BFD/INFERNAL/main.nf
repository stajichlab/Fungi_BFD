include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'

// ncRNA (non-coding RNA) gene calling against Rfam covariance models --
// complements RUN_TRNASCAN (tRNAs specifically) with rRNAs, snoRNAs,
// riboswitches, and other structured ncRNA families. Reuses the already
// cmpress'd shared Rfam 14.5 DB at /srv/projects/db/rfam/14.5 (Rfam.cm +
// Rfam.clanin both confirmed present 2026-08-20) -- no download needed.
// Follows the standard genome-wide Rfam annotation recipe: cmscan --cut_ga
// (trusted per-family bit-score thresholds, not a single global E-value) with
// --rfam (heuristic filters tuned for whole-genome scans) and --clanin
// (keeps only the best-scoring member of each overlapping clan, e.g. the many
// SSU/LSU rRNA subfamilies).
// Outputs are named and bucketed by LOCUSTAG, not by meta.id (the `<out>` tag).
// `<out>` is makeSampleTag(SPECIES, STRAIN): derived, so a taxonomic rename
// rebuilds it, the next run writes a NEW path, and the merge glob reads the
// orphan alongside its replacement -- two copies of one genome in the table.
// CAZY accumulated 24 such pairs before moving to LOCUSTAG buckets on
// 2026-11-21. LOCUSTAG does not move when taxonomy does, and it is the key the
// rest of BFD joins on, so the merge reads it straight off the file name.
// Existing results were migrated in place by
// scripts/one-off/migrate_infernal_to_locustag.py -- that script and this
// module must be applied TOGETHER, or storeDir points at a path with no files
// and cmscan re-runs for every genome.
process RUN_INFERNAL {
    tag        "${meta.id}"
    label      'infernal'
    storeDir   { "${params.outdir}/infernal/${hashBucketForType('infernal', meta.locustag)}" }

    input:
        tuple val(meta), path(genome)

    output:
        path("${meta.locustag}.rfam.tblout.gz"), emit: tblout

    script:
    // The genome may be <id>.scaffolds.fa.gz (bgzip, FUNANNOTATE_PREDICT since 2026-11-07).
    // Inflate it into the task dir: this tool may not read gzip.
    def genome_plain = plainName(genome)
    def genome_rm = genome.name.endsWith('.gz') ? "rm -f '${genome_plain}'" : ''
    """
    ${gzInflate(genome)}
    module load apptainer
    export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
    # ${genome_plain} may be a symlink Nextflow staged from outside \$PWD (e.g. a
    # shared genome_annotation dir elsewhere under /bigdata); bind its real
    # parent dir too, or apptainer won't see the symlink target inside the
    # container.
    GENOME_REAL_DIR=\$(dirname \$(readlink -f ${genome_plain}))
    SING_BINDS="--bind ${params.rfam_dbdir}:${params.rfam_dbdir},\${GENOME_REAL_DIR}:\${GENOME_REAL_DIR},\${PWD}:\${PWD},\$TMPDIR:\$TMPDIR"
    apptainer exec \${SING_BINDS} ${params.infernal_sif} cmscan \\
        --cut_ga --rfam --nohmmonly \\
        --clanin ${params.rfam_dbdir}/Rfam.clanin \\
        --fmt 2 \\
        --tblout ${meta.locustag}.rfam.tblout \\
        --cpu ${task.cpus} \\
        ${params.rfam_dbdir}/Rfam.cm ${genome_plain} > /dev/null
    pigz ${meta.locustag}.rfam.tblout
    ${genome_rm}
    """

    stub:
    """
    printf '#target name\\n' | gzip > ${meta.locustag}.rfam.tblout.gz
    """
}
