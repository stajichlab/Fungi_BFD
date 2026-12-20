include { hashBucketForType } from '../../common/utils.nf'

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
// BATCHED (2026-12-19): one task handles params.cazy_batch_size genomes and
// runs params.cazy_batch_parallel of them at a time, each with
// task.cpus / cazy_batch_parallel CPUs. Before this, one task per genome made
// about 24,400 tasks for the full genome set, each about 10 min (V15, 16 CPUs).
// Sizes and measurements: conf/profile_BFD.config, label 'cazy'.
//
// PER-GENOME STORE, no storeDir (same pattern as RUN_ANTISMASH): each genome is
// checked, run and written to params.outdir/cazy/<bucket>/ by the task itself as
// soon as it finishes (function one() below). A failed or preempted batch keeps
// the genomes that finished, and a retried task skips them. Write order:
// cazymes, substrates, then overview. The overview table is the completion
// marker. Each file goes through a temp name and mv. The caller
// (BFD_FUNCTIONAL) drops genomes whose three tables exist before batching.
// Output `stored` lists the stored paths of every genome in the batch.
process RUN_CAZY {
    tag        "${metas instanceof List ? metas[0].locustag + '+' + (metas.size() - 1) : metas.locustag}"
    label      'cazy'
    // No storeDir: the script writes to the store itself (see above).

    input:
        tuple val(metas), path(proteins)

    output:
        path("stored.txt"), emit: stored   // absolute paths of the stored files, one per line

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
    def metaList = metas instanceof List ? metas : [metas]
    def protList = proteins instanceof List ? proteins : [proteins]
    def par  = Math.max(1, (params.cazy_batch_parallel ?: 4) as int)
    def cpus_each = Math.max(1, task.cpus.intdiv(par))
    def store = "${params.outdir}/cazy"
    // One line per genome: LOCUSTAG PROTEINS BUCKET (xargs -n 3).
    def rows = [metaList, protList].transpose().collect { m, p ->
        "${m.locustag} ${p.name} ${hashBucketForType('cazy', m.locustag as String)}"
    }.join('\n')
    def stored = metaList.collect { m ->
        def b = hashBucketForType('cazy', m.locustag as String)
        ['overview', 'cazymes', 'substrates'].collect { t -> "${store}/${b}/${m.locustag}.${t}.tsv.gz" }
    }.flatten().join('\n')
    """
    module load dbcanlight
    SRC="${params.dbcan_cazy_src ?: ''}"
    if [ -n "\$SRC" ]; then
        SRC=\$(readlink -f "\$SRC")
        mkdir -p dbhome/.dbcanlight
        ln -sf "\$(ls "\$SRC"/dbCAN-HMMdb-V*.txt | sort -V | tail -1)" dbhome/.dbcanlight/cazyme.hmm
        if [ -e "\$SRC/dbCAN-sub.hmm" ]; then SUB="\$SRC/dbCAN-sub.hmm"; else SUB="\$SRC/dbCAN_sub.hmm"; fi
        ln -sf "\$(readlink -f "\$SUB")" dbhome/.dbcanlight/substrate.hmm
        ln -sf "\$(readlink -f "\$(ls "\$SRC"/fam-substrate-mapping*.tsv | sort | tail -1)")" dbhome/.dbcanlight/substrate_mapping.tsv
        export CZ_HOME=\$PWD/dbhome
    else
        export CZ_HOME=\$HOME
    fi
    export CZ_STORE='${store}'
    export CZ_CPUS=${cpus_each}
    export CZ_ROOT=\$PWD

    # Process one genome: 1. skip if already stored, 2. run dbcanlight in the task
    # work dir, 3. write to the store (temp file + mv; overview table last).
    one() {
        set -euo pipefail
        local lt=\$1 prot=\$2 bucket=\$3
        local dest=\$CZ_STORE/\$bucket
        if [ -s "\$dest/\$lt.overview.tsv.gz" ] && [ -s "\$dest/\$lt.cazymes.tsv.gz" ] && [ -s "\$dest/\$lt.substrates.tsv.gz" ]; then
            echo "[skip] \$lt already stored"
            return 0
        fi
        local w=\$CZ_ROOT/g_\$lt
        rm -rf \$w; mkdir -p \$w/out
        if [[ \$prot == *.gz ]]; then pigz -dc "\$prot" > \$w/in.faa; else cp -L "\$prot" \$w/in.faa; fi
        HOME=\$CZ_HOME dbcanlight search -i \$w/in.faa -m cazyme -o \$w/out -t \$CZ_CPUS
        HOME=\$CZ_HOME dbcanlight search -i \$w/in.faa -m sub    -o \$w/out -t \$CZ_CPUS
        HOME=\$CZ_HOME dbcanlight conclude \$w/out
        for t in cazymes substrates overview; do test -f \$w/out/\$t.tsv; pigz -c \$w/out/\$t.tsv > \$w/\$t.tsv.gz; done
        mkdir -p "\$dest"
        put() { cp "\$1" "\$dest/.\$2.tmp.\$\$" && mv "\$dest/.\$2.tmp.\$\$" "\$dest/\$2"; }
        for t in cazymes substrates overview; do put \$w/\$t.tsv.gz \$lt.\$t.tsv.gz; done   # overview last: marks the genome complete
        rm -rf \$w
        echo "[done] \$lt"
    }
    export -f one

    cat > genomes.list <<'LIST_EOF'
${rows}
LIST_EOF

    # xargs keeps running the other genomes when one fails and exits 123 at the end.
    xargs -a genomes.list -P ${par} -n 3 bash -c 'one "\$@"' _

    # Every genome of the batch must now be in the store.
    cat > stored.txt <<'STORED_EOF'
${stored}
STORED_EOF
    while read -r f; do test -s "\$f" || { echo "[ERROR] missing \$f" >&2; exit 1; }; done < stored.txt
    """

    stub:
    // Stub writes under stub_store/ in the task dir, never into the real store.
    def metaList = metas instanceof List ? metas : [metas]
    def ovH  = 'Gene_ID\\tEC\\tcazyme_fam\\tsub_fam\\tdiamond_fam\\tSubstrate\\t#ofTools\\n'
    def czH  = 'HMM_Profile\\tProfile_Length\\tGene_ID\\tGene_Length\\tEvalue\\tProfile_Start\\tProfile_End\\tGene_Start\\tGene_End\\tCoverage\\n'
    def suH  = 'Gene_ID\\tSubstrate\\n'
    def cmds = metaList.collect { m ->
        def d = "stub_store/${hashBucketForType('cazy', m.locustag as String)}"
        [ "mkdir -p ${d}",
          "printf '${ovH}' | gzip > ${d}/${m.locustag}.overview.tsv.gz",
          "printf '${czH}' | gzip > ${d}/${m.locustag}.cazymes.tsv.gz",
          "printf '${suH}' | gzip > ${d}/${m.locustag}.substrates.tsv.gz",
          "for t in overview cazymes substrates; do echo \"\$PWD/${d}/${m.locustag}.\$t.tsv.gz\" >> stored.txt; done"
        ].join('\n')
    }.join('\n')
    """
    : > stored.txt
    ${cmds}
    """
}
