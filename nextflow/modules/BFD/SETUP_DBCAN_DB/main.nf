// Download the full run_dbcan reference DB set (CAZyDB, dbCAN-PUL, dbCAN_sub,
// tf-1/tf-2, stp, tcdb-fa, etc.) needed by CGC/PUL clustering -- distinct from
// (and larger than) the lightweight dbcanlight HMM set RUN_CAZY already uses,
// since dbcanlight has no `cgc` mode (confirmed via `dbcanlight search --help`
// 2026-08-20: only cazyme/sub/diamond). storeDir caches this at
// params.dbcan_dbdir so it downloads at most once.
//
// `run_dbcan database --db_dir . --aws_s3` verified against the real dbCAN
// 5.2.9 image (params.dbcan_cgc_sif) via `run_dbcan database --help`
// 2026-08-20, and matches nf-core/funcscan's RUNDBCAN_DATABASE module
// (same image version) exactly.
process SETUP_DBCAN_DB {
    label 'setup'

    storeDir { params.dbcan_dbdir }

    output:
        path("*"), emit: db

    script:
    """
    set -euo pipefail
    # Link the CAZy files from a local release (params.dbcan_cazy_src) under
    # the names run_dbcan expects, then download only what is still missing
    # (--no-overwrite). Link targets are absolute, so they survive the
    # storeDir move.
    # 2026-12-19: run_dbcan reads dbCAN-sub.hmm (hyphen), not dbCAN_sub.hmm,
    # and V15 names the map fam-substrate-mapping.tsv (no date). The release
    # dir is now bound into the container: before, the links were dangling
    # inside it, --no-overwrite saw no file, and run_dbcan downloaded its own
    # CAZy.dmnd/dbCAN.hmm/dbCAN-sub.hmm over them (lib/dbcan_db, 2026-11-27).
    SRC="${params.dbcan_cazy_src ?: ''}"
    SRC_BIND=""
    if [ -n "\$SRC" ]; then
        SRC=\$(readlink -f "\$SRC")
        CAZY_DMND=\$(ls "\$SRC"/CAZyDB.*.dmnd | sort | tail -1)
        HMM_TXT=\$(ls "\$SRC"/dbCAN-HMMdb-V*.txt | sort -V | tail -1)
        MAP_TSV=\$(ls "\$SRC"/fam-substrate-mapping*.tsv | sort | tail -1)
        if [ -e "\$SRC/dbCAN-sub.hmm" ]; then SUB_HMM="\$SRC/dbCAN-sub.hmm"; else SUB_HMM="\$SRC/dbCAN_sub.hmm"; fi
        ln -s "\$(readlink -f "\$CAZY_DMND")" CAZy.dmnd
        ln -s "\$(readlink -f "\$MAP_TSV")" fam-substrate-mapping.tsv
        for e in "" .h3f .h3i .h3m .h3p; do
            if [ -e "\$HMM_TXT\$e" ]; then ln -s "\$(readlink -f "\$HMM_TXT\$e")" "dbCAN.hmm\$e"; fi
            if [ -e "\$SUB_HMM\$e" ]; then ln -s "\$(readlink -f "\$SUB_HMM\$e")" "dbCAN-sub.hmm\$e"; fi
        done
        # bind every real dir the links point to
        for d in \$(for l in CAZy.dmnd fam-substrate-mapping.tsv dbCAN.hmm* dbCAN-sub.hmm*; do dirname "\$(readlink -f "\$l")"; done | sort -u); do
            SRC_BIND="\$SRC_BIND,\$d:\$d"
        done
    fi
    module load apptainer
    export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
    SING_BINDS="--bind \${PWD}:\${PWD},\$TMPDIR:\$TMPDIR\${SRC_BIND}"
    apptainer exec \${SING_BINDS} ${params.dbcan_cgc_sif} run_dbcan database --db_dir . --aws_s3 --no-overwrite
    # fail if run_dbcan replaced a link with a download
    if [ -n "\$SRC" ]; then
        for l in CAZy.dmnd dbCAN.hmm dbCAN-sub.hmm fam-substrate-mapping.tsv; do
            [ -L "\$l" ] || { echo "ERROR: \$l is not a link to \$SRC" >&2; exit 1; }
        done
    fi
    """

    stub:
    """
    touch CAZyDB.stub.fa
    """
}
