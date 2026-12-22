include { hashBucketForType; bucketedOutputs; codeMd5 } from '../../common/utils.nf'

/*
 * Shared steps of the sequence-keyed result stores (bin/seqstore.py, docs/SEQSTORE.md).
 * Each distinct protein sequence is searched once; per-genome files are written from the store.
 * A tool adds one search process, an adapter in bin/seqstore_tools/, and a small workflow
 * (see modules/BFD/CAZY_STORE/main.nf).
 */

process SEQSTORE_HASH {
    tag        "${tool} ${slice_id}"
    label      'seqstore_prep'

    input:
        tuple val(slice_id), val(locustags), path(proteins)
        val(tool)
        val(key_len)

    output:
        tuple val(slice_id), path("${slice_id}.map.tsv.gz"), path("${slice_id}.genomes.tsv"), emit: map
        path("${slice_id}.seq.tsv.gz"), emit: seqs

    script:
    def ps = proteins instanceof List ? proteins : [proteins]
    def lines = [locustags, ps].transpose().collect { lt, p -> "${lt}\t${p.name}" }.join('\n')
    """
    # code md5 (task cache key): ${codeMd5(['bin/seqstore.py'])}
    set -euo pipefail
    cat > genomes.in.tsv <<'EOF_GENOMES'
${lines}
EOF_GENOMES
    ${params.seqstore_python} ${projectDir}/bin/seqstore.py hash --genomes genomes.in.tsv \\
        --out-prefix ${slice_id} --key-len ${key_len}
    """

    stub:
    def rows = locustags.collect { lt -> "${lt}\\tok\\t1\\n" }.join('')
    """
    printf 'L\\t0\\tp\\tkey0\\n' | gzip > ${slice_id}.map.tsv.gz
    printf '${rows}' > ${slice_id}.genomes.tsv
    printf 'key0\\tMAAA\\n' | gzip > ${slice_id}.seq.tsv.gz
    """
}

process SEQSTORE_PLAN {
    tag        "${tool}"
    label      'seqstore_plan'

    input:
        path(seq_files)
        val(tool)
        val(store)
        val(store_state)     // md5 of parts.json: a changed store invalidates the cached plan
        val(chunk_size)

    output:
        path("chunk_*.fa"), optional: true, emit: chunks
        path("plan.json"),  emit: plan

    script:
    """
    # code md5 (task cache key): ${codeMd5(['bin/seqstore.py'])}   store state ${store_state}
    set -euo pipefail
    mkdir -p "${store}"
    ${params.seqstore_python} ${projectDir}/bin/seqstore.py plan --seq-files ${seq_files} --store "${store}" \\
        --chunk-size ${chunk_size} --out-dir . --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.7) as int}GB --temp-dir "\$PWD/duckdb_tmp"
    cat plan.json
    """

    stub:
    """
    printf '>key0\\nMAAA\\n' > chunk_00000.fa
    printf '{"chunks": 1}\\n' > plan.json
    """
}

process SEQSTORE_COMMIT {
    tag        "${tool}"
    label      'seqstore_commit'

    input:
        path(rows,   stageAs: 'in/rows/*')
        path(idents, stageAs: 'in/ident/*')
        val(tool)
        val(store)

    output:
        path("generation.txt"), emit: generation

    script:
    """
    set -euo pipefail
    ${params.seqstore_python} ${projectDir}/bin/seqstore.py commit --store "${store}" \\
        --rows in/rows/* --idents in/ident/* --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.7) as int}GB --temp-dir "\$PWD/duckdb_tmp"
    """

    stub:
    """
    echo stubgen > generation.txt
    """
}

/*
 * ch_todo: tuple(meta, proteins) of the genomes to write.
 * Emits the chunks to search and the slice maps that the expand step needs.
 */
workflow SEQSTORE_PLAN_CHUNKS {
    take:
    ch_todo
    tool
    store
    key_len
    slice_size
    chunk_size

    main:
    // The slice id is a hash of its members, so -resume finds the same slices.
    def slices = ch_todo
        .toSortedList { a, b -> a[0].locustag <=> b[0].locustag }
        .flatMap { list ->
            list.collate(slice_size as int).collect { grp ->
                def lts = grp.collect { it[0].locustag }
                tuple("${tool}_" + lts.join(',').md5().take(10), lts, grp.collect { it[1] })
            }
        }
    SEQSTORE_HASH(slices, tool, key_len)
    def pj = file("${store}/parts.json")
    SEQSTORE_PLAN(SEQSTORE_HASH.out.seqs.collect(), tool, store, pj.exists() ? pj.text.md5() : 'empty', chunk_size)

    emit:
    chunks = SEQSTORE_PLAN.out.chunks.flatten()
    maps   = SEQSTORE_HASH.out.map
    plan   = SEQSTORE_PLAN.out.plan
}
