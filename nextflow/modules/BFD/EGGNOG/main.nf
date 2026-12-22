include { hashBucketForType; globAnyOf; codeMd5 } from '../../common/utils.nf'

// eggnog-mapper (diamond mode) against the EGGNOG_DATA_DIR eggnog.db +
// eggnog_proteins.dmnd already staged for funannotate's own emapper.py
// (params.eggnog_data_dir, see profile_funannotate.config) -- reused as-is so
// there is exactly one eggNOG copy on disk, not a second BFD-local one.
// Containerized (not `module load`) per the "less HPCC-dependent" direction:
// the biocontainers image needs only EGGNOG_DATA_DIR bind-mounted, no host
// module/license dependency, unlike phobius below.
//
// One task takes a batch of genomes (params.eggnog_batch_size, sorted by species so
// strains of one species sit together) and does three things the old one-genome task did not:
//
//   1. Species cache (bin/eggnog_cache.py). Strains of one species share most protein
//      sequences (88% of proteins repeated in a 60-genome A. fumigatus sample; 94.8% of
//      the proteins of 15 held-out genomes were found in a cache built from 60 others).
//      Each protein is keyed by the sha256 of its sequence. Only sequences that are not
//      in the species cache go to emapper, pooled over the whole batch and deduplicated.
//      The final per-genome file has the same format as plain emapper output. New rows,
//      "no hit" included, are written as one delta file per task under
//      <eggnog_cache_dir>/<species>/<tag>_<args hash>/deltas/. Tasks never write the
//      snapshot, so there is no locking on shared storage. Merge the deltas into the
//      snapshot with `eggnog_cache.py compact --cache-dir DIR --all` after the run.
//      The cache path holds params.eggnog_cache_version, the name of the resolved eggNOG DB
//      directory (LATEST -> 5.0.2 gives db-5.0.2), and a hash of the emapper arguments and
//      image: a new eggNOG DB or new arguments never reuse old rows. A cached row is not always what a fresh search gives: diamond can pick
//      a different seed for a marginal hit (3 of 140,383 cached rows differed in the
//      A. fumigatus test). params.eggnog_use_cache=false turns the cache off.
//
//   2. eggnog.db on node-local $SCRATCH (params.eggnog_scratch_db). The annotation phase
//      does random SQLite reads in a 39 GB file. With the file on $SCRATCH that phase took
//      24-33 s against 220-350 s on the shared copy (Fusarium redolens, 16,918 proteins,
//      2026-12-20), with identical output. The copy of eggnog.db and the diamond DB takes
//      70-87 s once per task, which is why tasks are batched. Only the read-only DB is
//      staged there; outputs stay in the task work dir. If $SCRATCH has too little free
//      space, the task logs a warning and uses the shared copy. The copy is skipped when
//      every sequence of the batch is already cached.
//
//   3. The output layout is unchanged:
//      <outdir>/eggnog/<bucket>/<locustag>.emapper.annotations.gz.
process RUN_EGGNOG {
    tag        "${metas.size()} genomes, first ${metas[0].locustag}"
    label      'eggnog'
    storeDir   "${params.outdir}/eggnog"

    input:
        tuple val(metas), path(proteins)

    output:
        // Name this batch's LOCUSTAGs in the pattern: storeDir treats a task as
        // done when its output pattern matches anything already in the store, so a
        // bare "*/*.emapper.annotations.gz" would skip every batch after the first.
        path "*/${globAnyOf(metas.collect { m -> m.locustag })}.emapper.annotations.gz", emit: annotations

    script:
    def protList  = proteins instanceof List ? proteins : [proteins]
    def manifest  = [metas, protList].transpose().collect { m, p ->
        "${m.locustag}\t${m.species ?: ''}\t${p.name}\t${hashBucketForType('eggnog', m.locustag)}/${m.locustag}.emapper.annotations.gz"
    }.join('\n')
    def emapperArgs = "--itype proteins -m diamond --no_file_comments ${params.eggnog_extra_args ?: ''}".trim()
    def hashText    = "${emapperArgs} sif=${params.eggnog_sif}"
    // --dmnd_algo is NOT part of hashText on purpose. Diamond 2.0.15 picks query-indexed search
    // for small pools and double-indexed search above about 33.5 M query letters, and the two can
    // return different hits. Forcing algorithm 1 gives the same rows as auto mode on small pools
    // (1,000 proteins: identical) and keeps large pools on the same algorithm (docs/EGGNOG_SPEEDUP.md).
    // Because small-pool rows are unchanged, caches seeded without this flag stay valid.
    def algoArg     = params.eggnog_dmnd_algo ? "--dmnd_algo ${params.eggnog_dmnd_algo}" : ""
    def useCache    = params.eggnog_use_cache.toString().toBoolean()
    def scratchDb   = params.eggnog_scratch_db.toString().toBoolean()
    def scratchMin  = (params.eggnog_scratch_min_seqs ?: 0) as int
    def cacheDir    = params.eggnog_cache_dir ? params.eggnog_cache_dir : "${params.outdir}/eggnog_cache"
    def dbDir       = params.eggnog_data_dir
    // The DB name is the last part of the resolved data dir (LATEST -> 5.0.2). If LATEST is
    // pointed at another DB, the cache path changes and the old rows are not used.
    def dbReal      = { try { file(dbDir).toRealPath().getFileName().toString() } catch (Exception e) { 'unknown-db' } }.call()
    def cacheTag    = "${params.eggnog_cache_version}_db-${dbReal}"
    def cacheArgs   = (useCache ? "--cache-dir '${cacheDir}' " : "") + "--tag '${cacheTag}' --args '${hashText}'"
    def dbFiles     = 'eggnog.db eggnog_proteins.dmnd eggnog.taxa.db eggnog.taxa.db.traverse.pkl'
    """
    # code md5 (task cache key): ${codeMd5(['bin/eggnog_cache.py'])}
    # The task shell is 'bash -l' without -e, so every step checks its own status.
    cat > genomes.tsv <<'EGGNOG_MANIFEST_EOF'
${manifest}
EGGNOG_MANIFEST_EOF

    # 1. Hash every protein and look it up in the species cache.
    mkdir -p plan
    python3 ${projectDir}/bin/eggnog_cache.py plan ${cacheArgs} \\
        --manifest genomes.tsv --out-dir plan \\
        || { echo "[ERROR] eggnog_cache plan failed" >&2; exit 1; }

    # 2. Search only the sequences that are not cached.
    EMAPPER_OUT=''
    if [ -s plan/misses.faa ]; then
        module load apptainer
        export TMPDIR=\${SCRATCH:?SCRATCH is not set (expected the SLURM job scratch dir)}
        DATA=${dbDir}
        N_MISS=\$(grep -c '^>' plan/misses.faa)
        if [ "${scratchDb}" = "true" ] && [ "\$N_MISS" -lt "${scratchMin}" ]; then
            echo "[eggnog] \$N_MISS sequences to search (< ${scratchMin}): using the shared eggNOG DB, no copy to scratch"
        elif [ "${scratchDb}" = "true" ]; then
            NEED_KB=5000000
            for f in ${dbFiles}; do
                NEED_KB=\$(( NEED_KB + \$(stat -L -c %s ${dbDir}/\$f) / 1024 ))
            done
            FREE_KB=\$(df -Pk "\$TMPDIR" | awk 'NR==2 {print \$4}')
            if [ "\$FREE_KB" -gt "\$NEED_KB" ]; then
                DATA=\$TMPDIR/eggnog_db
                mkdir -p \$DATA
                COPY_START=\$(date +%s)
                for f in ${dbFiles}; do
                    cp ${dbDir}/\$f \$DATA/\$f || { echo "[ERROR] cannot copy \$f to \$DATA" >&2; exit 1; }
                    [ "\$(stat -c %s \$DATA/\$f)" = "\$(stat -L -c %s ${dbDir}/\$f)" ] \\
                        || { echo "[ERROR] size mismatch after copying \$f" >&2; exit 1; }
                done
                echo "[eggnog] copied DB to \$DATA in \$(( \$(date +%s) - COPY_START )) s"
            else
                echo "[WARNING] \$TMPDIR has \$FREE_KB KB free, need \$NEED_KB KB: using the shared eggNOG DB" >&2
            fi
        fi
        apptainer exec --bind \${PWD}:\${PWD},\${DATA}:\${DATA},\${TMPDIR}:\${TMPDIR} ${params.eggnog_sif} \\
            emapper.py -i plan/misses.faa ${emapperArgs} ${algoArg} \\
            --data_dir \${DATA} \\
            --cpu ${task.cpus} \\
            --output pool \\
            --output_dir . \\
            --temp_dir \${TMPDIR} \\
            || { echo "[ERROR] emapper.py failed" >&2; exit 1; }
        [ -f pool.emapper.annotations ] || { echo "[ERROR] emapper wrote no pool.emapper.annotations" >&2; exit 1; }
        EMAPPER_OUT=pool.emapper.annotations
        [ "\$DATA" = "${dbDir}" ] || rm -rf "\$DATA"
    else
        echo "[eggnog] every sequence of this batch is cached: emapper and the DB copy are skipped"
    fi

    # 3. Merge cached and new rows into one file per genome; write the new cache rows.
    python3 ${projectDir}/bin/eggnog_cache.py assemble ${cacheArgs} \\
        --manifest genomes.tsv --plan-dir plan --emapper "\$EMAPPER_OUT" \\
        || { echo "[ERROR] eggnog_cache assemble failed" >&2; exit 1; }
    """

    stub:
    def hdr = '#query\\tseed_ortholog\\tevalue\\tscore\\teggNOG_OGs\\tmax_annot_lvl\\tCOG_category\\tDescription\\tPreferred_name\\tGOs\\tEC\\tKEGG_ko\\tKEGG_Pathway\\tKEGG_Module\\tKEGG_Reaction\\tKEGG_rclass\\tBRITE\\tKEGG_TC\\tCAZy\\tBiGG_Reaction\\tPFAMs'
    def cmds = metas.collect { m ->
        def bucket = hashBucketForType('eggnog', m.locustag)
        "mkdir -p ${bucket} && printf '${hdr}\\n' | gzip > ${bucket}/${m.locustag}.emapper.annotations.gz"
    }.join('\n')
    """
    ${cmds}
    """
}

// Merge the delta files that RUN_EGGNOG tasks wrote into the species snapshots, once all
// RUN_EGGNOG tasks of this run are done (the collected output list is the barrier). The next
// run then reads one snapshot per species and few delta files. A lock file in each species
// cache directory stops two compactions of it from running at once; compaction only merges the
// delta files present when it starts. params.eggnog_compact=false skips it; run
// `eggnog_cache.py compact --cache-dir DIR --all` by hand instead.
process COMPACT_EGGNOG {
    label 'eggnog_compact'

    input:
        val(done)

    output:
        path "compact.log", emit: log

    script:
    def cacheDir = params.eggnog_cache_dir ? params.eggnog_cache_dir : "${params.outdir}/eggnog_cache"
    """
    # code md5 (task cache key): ${codeMd5(['bin/eggnog_cache.py'])}
    python3 ${projectDir}/bin/eggnog_cache.py compact --cache-dir '${cacheDir}' --all > compact.log 2>&1 \
        || { cat compact.log >&2; echo "[ERROR] eggnog_cache compact failed" >&2; exit 1; }
    cat compact.log
    """

    stub:
    """
    touch compact.log
    """
}
