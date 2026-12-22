include { hashBucketForType; plainName; gzInflate } from '../../common/utils.nf'

// tRNA gene calling, run standalone in BFD instead of reusing funannotate's
// cached tRNAscan-SE output -- keeps BFD's functional-annotation stack
// self-contained and independently re-runnable. Mirrors funannotate predict's
// own tRNA handling (funannotate/library.py runtRNAscan()+validate_tRNA()):
//   1. tRNAscan-SE on the genome FASTA (containerized, not `module load`, per
//      the "less HPCC-dependent" direction).
//   2. NCBI length rule (50-150 bp) + drop Pseudo/Sup/Undet calls, done by
//      bin/trnascan2gff3.pl (ported verbatim from funannotate's aux_scripts/,
//      so the exact same filtering logic is reused, not reimplemented).
//   3. bedtools intersect -v against the existing protein-coding gene GFF3 --
//      drops any tRNA gene model that overlaps a predicted gene, same as
//      funannotate's validate_tRNA(). No assembly-gap track here (BFD's
//      cleaned assemblies are the same ones already gap-filtered upstream by
//      GENOME_CLEAN), so only the gene-overlap intersection is applied.
// Outputs are named and bucketed by LOCUSTAG, not by meta.id (the `<out>` tag).
// `<out>` is makeSampleTag(SPECIES, STRAIN): derived, so a taxonomic rename
// rebuilds it, the next run writes a NEW path, and the merge glob then reads the
// orphan alongside its replacement -- two copies of one genome in the table.
// That is measured, not theoretical: CAZY accumulated 24 such pairs before it
// moved to LOCUSTAG buckets on 2026-11-21 (scripts/one-off/migrate_cazy_to_hash_buckets.py).
// LOCUSTAG does not move when taxonomy does, and it is the key every BFD table
// joins on, so the merge reads it straight off the file name with no map.
process RUN_TRNASCAN {
    tag        "${meta.id}"
    label      'trnascan'
    storeDir   { "${params.outdir}/trnascan/${hashBucketForType('trnascan', meta.locustag)}" }

    input:
        tuple val(meta), path(gff3), path(genome)

    output:
        path("${meta.locustag}.trnascan.no-overlaps.gff3.gz"), emit: gff3

    script:
    def gff3_plain = plainName(gff3)
    // The genome may be <id>.scaffolds.fa.gz (bgzip, FUNANNOTATE_PREDICT since 2026-11-07).
    // Inflate it into the task dir: this tool may not read gzip.
    def genome_plain = plainName(genome)
    def genome_rm = genome.name.endsWith('.gz') ? "rm -f '${genome_plain}'" : ''
    """
    ${gzInflate(gff3)}
    ${gzInflate(genome)}
    module load apptainer
    export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
    # ${gff3_plain}/${genome} may be symlinks Nextflow staged from outside \$PWD (e.g.
    # a shared genome_annotation dir elsewhere under /bigdata); bind their real
    # parent dirs too, or apptainer won't see the symlink targets inside the
    # container.
    GFF3_REAL_DIR=\$(dirname \$(readlink -f ${gff3_plain}))
    GENOME_REAL_DIR=\$(dirname \$(readlink -f ${genome_plain}))
    SING_BINDS="--bind \${PWD}:\${PWD},${projectDir}:${projectDir},\${GFF3_REAL_DIR}:\${GFF3_REAL_DIR},\${GENOME_REAL_DIR}:\${GENOME_REAL_DIR},\$TMPDIR:\$TMPDIR"
    apptainer exec \${SING_BINDS} ${params.trnascan_sif} tRNAscan-SE -o ${meta.id}.tRNAscan.out --thread ${task.cpus} ${genome_plain}

    awk -F'\\t' 'NR<=3 {print; next} {len=(\$3>\$4)?\$3-\$4:\$4-\$3; if (len>=50 && len<=150) print}' \\
        ${meta.id}.tRNAscan.out > ${meta.id}.tRNAscan.len-filtered.out

    apptainer exec \${SING_BINDS} ${params.trnascan_sif} perl ${projectDir}/bin/trnascan2gff3.pl \\
        --input ${meta.id}.tRNAscan.len-filtered.out > ${meta.id}.trnascan.raw.gff3

    module load bedtools/2.30.0
    bedtools sort -i ${meta.id}.trnascan.raw.gff3   > ${meta.id}.trnascan.sorted.gff3
    bedtools sort -i ${gff3_plain}                        > ${meta.id}.genes.sorted.gff3
    bedtools intersect -sorted -v \\
        -a ${meta.id}.trnascan.sorted.gff3 \\
        -b ${meta.id}.genes.sorted.gff3 > ${meta.locustag}.trnascan.no-overlaps.gff3

    pigz ${meta.locustag}.trnascan.no-overlaps.gff3
    ${genome_rm}
    """

    stub:
    """
    printf '##gff-version 3\\n' | gzip > ${meta.locustag}.trnascan.no-overlaps.gff3.gz
    """
}
