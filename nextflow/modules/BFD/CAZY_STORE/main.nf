include { hashBucketForType; codeMd5 } from '../../common/utils.nf'
include { SEQSTORE_PLAN_CHUNKS; SEQSTORE_COMMIT } from '../SEQSTORE/main.nf'

/*
 * CAZY through the sequence store (params.cazy_mode = 'store'). Writes the same three files per
 * genome as RUN_CAZY. Each distinct protein is searched once against the pressed dbCAN HMMs, and
 * E-values are scaled to each genome's protein count. Why and measurements: docs/SEQSTORE.md.
 */

process RUN_CAZY_CHUNK {
    tag        "${chunk.baseName}"
    label      'cazy_chunk'

    input:
        path(chunk)

    output:
        tuple path("${chunk.baseName}.rows.parquet"), path("${chunk.baseName}.ident.json")

    script:
    """
    # code md5 (task cache key): ${codeMd5(['bin/seqstore.py', 'bin/seqstore_tools/cazy.py'])}
    set -euo pipefail
    module load dbcanlight
    DPY=\$(dirname "\$(readlink -f "\$(command -v dbcanlight)")")/python3.12
    \$DPY ${projectDir}/bin/seqstore_tools/cazy.py search --fasta ${chunk} --db "${params.dbcan_cazy_src}" \\
        --cpus ${task.cpus} --out ${chunk.baseName}
    ${params.seqstore_python} ${projectDir}/bin/seqstore.py pack --fasta ${chunk} \\
        --payload ${chunk.baseName}.payload.tsv --out ${chunk.baseName}
    rm -f ${chunk.baseName}.payload.tsv
    """

    stub:
    """
    touch ${chunk.baseName}.rows.parquet ${chunk.baseName}.ident.json
    """
}

process CAZY_EXPAND {
    tag        "${slice_id}"
    label      'seqstore_prep'
    // No storeDir: like RUN_CAZY, the script writes to the per-genome store itself, overview last,
    // because the overview table marks a finished genome.

    input:
        tuple val(slice_id), path(map), path(genomes), val(generation)
        val(store)

    output:
        path("stored.txt"),             emit: stored   // absolute paths of the stored files
        path("${slice_id}.expand.tsv"), emit: report

    script:
    """
    # code md5 (task cache key): ${codeMd5(['bin/seqstore.py', 'bin/seqstore_tools/cazy.py'])}   store ${generation}
    set -euo pipefail
    module load dbcanlight
    DPY=\$(dirname "\$(readlink -f "\$(command -v dbcanlight)")")/python3.12
    mkdir -p out
    \$DPY ${projectDir}/bin/seqstore.py expand --tool cazy --tool-args '{"db": "${params.dbcan_cazy_src}"}' \\
        --map ${map} --genomes ${genomes} --store "${store}" --out-dir out --report ${slice_id}.expand.tsv \\
        --threads ${task.cpus} --memory-limit ${(task.memory.toGiga() * 0.6) as int}GB --temp-dir "\$PWD/duckdb_tmp"
    : > stored.txt
    while IFS=\$'\\t' read -r lt status rest; do
        [ "\$status" = written ] || continue
        b=\$(printf '%s' "\$lt" | sha1sum | cut -c1-${hashBucketForType('cazy', 'x').size()})   # = hashBucketForType('cazy', lt)
        dest="${params.outdir}/cazy/\$b"
        mkdir -p "\$dest"
        for t in cazymes substrates overview; do
            cp "out/\$lt.\$t.tsv.gz" "\$dest/.\$lt.\$t.tmp.\$\$"
            mv "\$dest/.\$lt.\$t.tmp.\$\$" "\$dest/\$lt.\$t.tsv.gz"
            echo "\$dest/\$lt.\$t.tsv.gz" >> stored.txt
        done
    done < ${slice_id}.expand.tsv
    rm -rf out
    """

    stub:
    """
    mkdir -p stub_store
    : > stored.txt
    for t in overview cazymes substrates; do
        printf 'stub\\n' | gzip > stub_store/L.\$t.tsv.gz
        echo "\$PWD/stub_store/L.\$t.tsv.gz" >> stored.txt
    done
    printf 'locustag\\tstatus\\tproteins\\tmissing\\n' > ${slice_id}.expand.tsv
    """
}

// ch_todo: tuple(meta, proteins) of the genomes with no CAZY result yet.
workflow CAZY_STORE {
    take:
    ch_todo

    main:
    if (!params.dbcan_cazy_src)
        error "cazy_mode 'store' needs dbcan_cazy_src (a CAZyDB release directory with pressed HMMs)"
    def store = params.cazy_store_dir as String
    SEQSTORE_PLAN_CHUNKS(ch_todo, 'cazy', store, 0, params.seqstore_slice, params.cazy_chunk_size)
    RUN_CAZY_CHUNK(SEQSTORE_PLAN_CHUNKS.out.chunks)

    // Commit every N chunks, so finished searches are in the store even if the run stops.
    def groups = RUN_CAZY_CHUNK.out
        .buffer(size: params.seqstore_commit_chunks as int, remainder: true)
        .multiMap { l ->
            rows:   l.collect { it[0] }
            idents: l.collect { it[1] }
        }
    SEQSTORE_COMMIT(groups.rows, groups.idents, 'cazy', store)

    // Wait for the plan too: with every sequence already stored there is no chunk and no commit.
    def generation = SEQSTORE_COMMIT.out.generation.map { it.text.trim() }
        .mix(SEQSTORE_PLAN_CHUNKS.out.plan.map { 'planned' })
        .toSortedList().map { it.join(',').md5() }
    CAZY_EXPAND(SEQSTORE_PLAN_CHUNKS.out.maps.combine(generation), store)

    emit:
    stored = CAZY_EXPAND.out.stored
    report = CAZY_EXPAND.out.report
}
