include { plainName; gzInflate; hashBucketForType } from '../../common/utils.nf'

// CAZY stores one file per genome per output type, hash-bucketed by LOCUSTAG,
// the same layout every other function/* type uses (todo/genome_stats_storage_reorg.md
// §A: "LOCUSTAG for ... all of results/function/*", width 2).
//
// It was the last type on the old one-subdirectory-per-genome layout keyed by
// meta.id (Genus_species_strain). That key is NOT stable: it is rebuilt from
// SPECIES and STRAIN, so any taxonomic rename moved a genome to a fresh
// directory and orphaned the old one, which the merge glob then kept reading.
// By 2026-11-21 that had produced 24 genomes present under two names at once
// -- a silent double count in cazy.overview.parquet on any merge_all build --
// plus 8 directories for genomes no longer in samples.csv. LOCUSTAG does not
// change when taxonomy does, so the rewrite now lands on the same path and the
// failure cannot recur. Migrated by scripts/one-off/migrate_cazy_to_hash_buckets.py.
//
// storeDir is the cache here, not just a published copy: Nextflow skips this
// process when the declared output files already exist under it. The migration
// and this module therefore have to be applied together -- either one alone
// leaves storeDir looking at an empty path and re-runs dbCAN for every genome.
process RUN_CAZY {
    tag        "${meta.locustag}"
    label      'cazy'
    storeDir   { "${params.outdir}/cazy/${hashBucketForType('cazy', meta.locustag as String)}" }

    input:
        tuple val(meta), path(proteins)

    output:
        path("${meta.locustag}.overview.tsv.gz"),   emit: overview
        path("${meta.locustag}.cazymes.tsv.gz"),    emit: cazymes
        path("${meta.locustag}.substrates.tsv.gz"), emit: substrates

    // Databases (2026-12-19): dbcanlight reads its files only from
    // $HOME/.dbcanlight. When params.dbcan_cazy_src is set, the task makes a
    // private HOME in its work dir whose .dbcanlight links to that release:
    // dbCAN-HMMdb-V*.txt (cazyme), dbCAN-sub.hmm (sub) and
    // fam-substrate-mapping*.tsv. The user's ~/.dbcanlight is not used or
    // changed. With V15 (dbCAN HMM V15 + the 53,411-HMM dbCAN-sub set from the
    // run_dbcan 5.2.9 bundle), RUN_CAZY_CGC reuses these dbCAN-sub hits, so the
    // two processes must read the same release. Empty param = old behaviour
    // (the user's ~/.dbcanlight).
    script:
    def proteins_plain = plainName(proteins)
    """
    set -o pipefail
    ${gzInflate(proteins)}
    module load dbcanlight
    SRC="${params.dbcan_cazy_src ?: ''}"
    if [ -n "\$SRC" ]; then
        SRC=\$(readlink -f "\$SRC")
        mkdir -p dbhome/.dbcanlight
        ln -sf "\$(ls "\$SRC"/dbCAN-HMMdb-V*.txt | sort -V | tail -1)" dbhome/.dbcanlight/cazyme.hmm
        if [ -e "\$SRC/dbCAN-sub.hmm" ]; then SUB="\$SRC/dbCAN-sub.hmm"; else SUB="\$SRC/dbCAN_sub.hmm"; fi
        ln -sf "\$(readlink -f "\$SUB")" dbhome/.dbcanlight/substrate.hmm
        ln -sf "\$(readlink -f "\$(ls "\$SRC"/fam-substrate-mapping*.tsv | sort | tail -1)")" dbhome/.dbcanlight/substrate_mapping.tsv
        DBHOME=\$PWD/dbhome
    else
        DBHOME=\$HOME
    fi
    mkdir -p ${meta.locustag}
    HOME=\$DBHOME dbcanlight search -i ${proteins_plain} -m cazyme -o ${meta.locustag} -t ${task.cpus}
    HOME=\$DBHOME dbcanlight search -i ${proteins_plain} -m sub    -o ${meta.locustag} -t ${task.cpus}
    HOME=\$DBHOME dbcanlight conclude ${meta.locustag}
    pigz -f ${meta.locustag}/cazymes.tsv ${meta.locustag}/substrates.tsv ${meta.locustag}/overview.tsv
    mv ${meta.locustag}/overview.tsv.gz   ${meta.locustag}.overview.tsv.gz
    mv ${meta.locustag}/cazymes.tsv.gz    ${meta.locustag}.cazymes.tsv.gz
    mv ${meta.locustag}/substrates.tsv.gz ${meta.locustag}.substrates.tsv.gz
    """

    stub:
    """
    printf 'Gene_ID\\tEC\\tcazyme_fam\\tsub_fam\\tdiamond_fam\\tSubstrate\\t#ofTools\\n' | gzip > ${meta.locustag}.overview.tsv.gz
    printf 'HMM_Profile\\tProfile_Length\\tGene_ID\\tGene_Length\\tEvalue\\tProfile_Start\\tProfile_End\\tGene_Start\\tGene_End\\tCoverage\\n' | gzip > ${meta.locustag}.cazymes.tsv.gz
    printf 'Gene_ID\\tSubstrate\\n' | gzip > ${meta.locustag}.substrates.tsv.gz
    """
}
