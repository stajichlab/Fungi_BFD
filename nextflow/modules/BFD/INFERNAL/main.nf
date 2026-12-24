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
//
// TARGETED TO FUNGI FOR SPEED (params.infernal_models):
//   'fungal' (default)  only the Rfam families already seen in fungal genomes,
//                       built by SETUP_RFAM_FUNGAL from assets/rfam_fungal_models.tsv.
//                       About 7x less CPU than all models. One list for all
//                       fungi, not one per lineage. It cannot find a family that
//                       has never been seen in a fungus.
//   'full'              all Rfam models. Use it for one genome of every new genus
//                       (bin/plan_infernal_scan.py picks them), then rebuild the
//                       list, and for anything that is not a fungus.
// Evidence and update steps: assets/rfam_fungal_models.NOTES.md.
// Changing the setting or the list does NOT redo finished genomes (storeDir). The
// '# Target file:' line in each tblout names the models that genome was searched with.
//
// One CPU per genome on purpose: threads made cmscan cost about twice the CPU
// hours (label 'infernal' in conf/profile_BFD.config). '--cpu 0' means no worker threads.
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
        tuple val(cm), val(clanin)   // absolute paths; the cmpress index files sit next to the .cm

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
    CM_DIR=\$(dirname ${cm})
    SING_BINDS="--bind \${CM_DIR}:\${CM_DIR},\${GENOME_REAL_DIR}:\${GENOME_REAL_DIR},\${PWD}:\${PWD},\$TMPDIR:\$TMPDIR"
    apptainer exec \${SING_BINDS} ${params.infernal_sif} cmscan \\
        --cut_ga --rfam --nohmmonly \\
        --clanin ${clanin} \\
        --fmt 2 \\
        --tblout ${meta.locustag}.rfam.tblout \\
        --cpu ${task.cpus > 1 ? task.cpus : 0} \\
        ${cm} ${genome_plain} > /dev/null
    # A scan that stopped early has no final [ok] line; do not store it.
    tail -n 1 ${meta.locustag}.rfam.tblout | grep -q '^# \\[ok\\]'
    pigz ${meta.locustag}.rfam.tblout
    ${genome_rm}
    """

    stub:
    """
    printf '#target name\\n' | gzip > ${meta.locustag}.rfam.tblout.gz
    """
}
