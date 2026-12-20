include { hashBucketForType; bucketedOutputs; clearIfStale } from '../../common/utils.nf'

/*
 * TargetP with a persistent result store.  Same per-genome output as RUN_TARGETP.
 *
 * Why: TargetP 2.0 reads only the first 200 residues, and 61% of the 200-residue prefixes in
 * the BFD proteomes repeat. Each distinct prefix is run once, kept in a store, and copied to
 * every protein that has it. See docs/TARGETP_STORE_PIPELINE.md and docs/TARGETP_SPEEDUP.md.
 *
 *   TARGETP_HASH       slices of genomes -> key of each protein's prefix + unique prefixes
 *   TARGETP_PLAN       one task: unique prefixes minus the store -> balanced FASTA chunks
 *   RUN_TARGETP_CHUNK  TargetP on a chunk; validated in the task (rows, ids, hashes, canaries)
 *   TARGETP_COMMIT     one serial task: add the run's results to the store (immutable part)
 *   TARGETP_EXPAND     per slice: write <locustag>_summary.targetp2.gz from the store.
 *                      All-or-nothing per genome; a genome with a missing result is reported
 *                      'incomplete' and finished by the next run.
 *
 * TargetP is closed source. It runs against an official Google libtensorflow C library chosen
 * with LD_LIBRARY_PATH (params.targetp_tflib_dir); the installed package is not modified.
 */

// Shell lines for a TargetP task. Call after `module load targetp`. Sets TP_LIB to the
// libtensorflow.so that targetp will load, and fails if params.targetp_tflib_dir is set and a
// different library would be loaded. With targetp_tflib_dir empty the bundled TF 1.7 is used.
def tflibSetup() {
    def d = (params.targetp_tflib_dir ?: '').toString()
    def pin = d ? """
    TFLIB='${d}'
    if [ ! -r "\$TFLIB/libtensorflow.so" ]; then echo "[ERROR] targetp_tflib_dir is set but \$TFLIB/libtensorflow.so is not readable" >&2; exit 1; fi
    export LD_LIBRARY_PATH="\$TFLIB:\${LD_LIBRARY_PATH:-}"
    """ : ''
    def chk = d ? '''
    case "$TP_LIB" in "$TFLIB"/*) ;; *) echo "[ERROR] targetp resolved libtensorflow to $TP_LIB, not $TFLIB" >&2; exit 1;; esac
    ''' : ''
    return (pin + '''
    TP_LIB=$(ldd $(command -v targetp) | awk '/libtensorflow\\.so/ {print $3}')
    ''' + chk + '''
    TP_LIB=$(readlink -f "$TP_LIB")
    echo "[targetp] libtensorflow: $TP_LIB" >&2
    ''').toString().stripIndent()
}

process TARGETP_HASH {
    tag        "${slice_id}"
    label      'targetp_prep'

    input:
        tuple val(slice_id), val(locustags), path(proteins)

    output:
        tuple val(slice_id), path("${slice_id}.map.tsv.gz"), path("${slice_id}.genomes.tsv"),
              path("${slice_id}.prefix.tsv.gz"), path("${slice_id}.empty.tsv")

    script:
    def ps = proteins instanceof List ? proteins : [proteins]
    def lines = [locustags, ps].transpose().collect { lt, p -> "${lt}\t${p.name}" }.join('\n')
    """
    set -euo pipefail
    cat > genomes.in.tsv <<'EOF_GENOMES'
${lines}
EOF_GENOMES
    ${params.targetp_python} ${projectDir}/bin/targetp_hash.py --genomes genomes.in.tsv \\
        --out-prefix ${slice_id} --prefix-len ${params.targetp_prefix_len}
    """

    stub:
    """
    printf 'L\\t0\\tp\\tkey0\\n' | gzip > ${slice_id}.map.tsv.gz
    printf 'L\\tok\\t1\\t0\\n' > ${slice_id}.genomes.tsv
    printf 'key0\\tMAAA\\n' | gzip > ${slice_id}.prefix.tsv.gz
    : > ${slice_id}.empty.tsv
    """
}

process TARGETP_PLAN {
    label      'targetp_plan'

    input:
        path(prefix_files)
        val(store)
        val(store_state)     // md5 of parts.json: a changed store invalidates the cached plan

    output:
        path("chunk_*.fa"), optional: true, emit: chunks
        path("plan.json"),  emit: plan

    script:
    """
    set -euo pipefail
    mkdir -p "${store}"
    ${params.targetp_python} ${projectDir}/bin/targetp_plan.py --prefix-files ${prefix_files} --store "${store}" \\
        --chunk-size ${params.targetp_chunk_size} --out-dir . --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.7) as int}GB --temp-dir "\${TMPDIR:-\$PWD}"
    """

    stub:
    """
    printf '>0123456789abcdef0123456789abcdef\\nMAAA\\n' > chunk_00000.fa
    printf '{"chunks": 1}\\n' > plan.json
    """
}

process RUN_TARGETP_CHUNK {
    tag        "${chunk.baseName}"
    label      'targetp'

    input:
        path(chunk)

    output:
        tuple path("${chunk.baseName}.rows.parquet"), path("${chunk.baseName}.prefix.parquet"), path("${chunk.baseName}.lib.json")

    script:
    """
    set -euo pipefail
    module load targetp
    ${tflibSetup()}
    SC="\${SCRATCH:-}"; if [ -z "\$SC" ] || [ ! -d "\$SC" ]; then SC="\$PWD"; fi
    TMPD=\$(mktemp -d -p "\$SC")
    trap 'rm -rf "\$TMPD"' EXIT
    cat ${projectDir}/assets/targetp_canaries.fa ${chunk} > run.fa
    targetp -batch ${params.targetp_cli_batch} -tmp "\$TMPD" -format short -fasta run.fa -org non-pl \\
        -prefix ${chunk.baseName} -verbose=false
    ${params.targetp_python} ${projectDir}/bin/targetp_validate.py --fasta run.fa \\
        --summary ${chunk.baseName}_summary.targetp2 --canaries ${projectDir}/assets/targetp_canaries.tsv \\
        --lib "\$TP_LIB" --targetp-bin "\$(command -v targetp)" --out ${chunk.baseName}
    rm -f run.fa ${chunk.baseName}_summary.targetp2
    """

    stub:
    """
    ${params.targetp_python} -c "
import pyarrow as pa, pyarrow.parquet as pq
pq.write_table(pa.table({'key':['stub'],'call':['noTP'],'rest':['noTP\\t1.0\\t0.0\\t0.0\\t']}), '${chunk.baseName}.rows.parquet')
pq.write_table(pa.table({'key':['stub'],'prefix':['MAAA']}), '${chunk.baseName}.prefix.parquet')"
    printf '{"tf_version":"stub","libtensorflow_sha256":"stub","targetp_sha256":"stub"}\\n' > ${chunk.baseName}.lib.json
    """
}

process TARGETP_COMMIT {
    label      'targetp_commit'
    publishDir path: { "${params.outdir}/targetP_store_reports" }, mode: 'copy', pattern: 'commit.*.json'

    input:
        path(rows,     stageAs: 'in/rows/*')
        path(prefixes, stageAs: 'in/prefix/*')
        path(libs,     stageAs: 'in/lib/*')
        val(store)
        val(run_id)

    output:
        path("generation.txt"), emit: generation
        path("commit.${run_id}.json"), emit: report

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    ROWS=(in/rows/*); PFX=(in/prefix/*); LIBS=(in/lib/*)
    ${params.targetp_python} ${projectDir}/bin/targetp_commit.py --store "${store}" \\
        --rows "\${ROWS[@]}" --prefixes "\${PFX[@]}" --libs "\${LIBS[@]}" \\
        --prefix-len ${params.targetp_prefix_len} --run-id ${run_id} --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.7) as int}GB --temp-dir "\${TMPDIR:-\$PWD}" \\
        --out commit.${run_id}.json
    ${params.targetp_python} -c "import json;print(json.load(open('commit.${run_id}.json'))['generation'])" > generation.txt
    """

    stub:
    """
    echo stubgen > generation.txt
    printf '{"generation":"stubgen"}\\n' > commit.${run_id}.json
    """
}

process TARGETP_EXPAND {
    tag        "${slice_id}"
    label      'targetp_prep'
    // Same hash-bucketed layout as every per-genome tool: targetP/<bucket>/<locustag>_summary.targetp2.gz
    publishDir path: { "${params.outdir}/targetP" }, mode: 'copy',
               saveAs: { fn ->
                   fn.endsWith('_summary.targetp2.gz')
                       ? "${hashBucketForType('targetP', fn.replace('_summary.targetp2.gz', ''))}/${fn}"
                       : null
               }
    publishDir path: { "${params.outdir}/targetP_store_reports" }, mode: 'copy', pattern: '*.{expand,empty,genomes}.tsv'

    input:
        tuple val(slice_id), path(map), path(genomes), path(prefixes), path(empty), val(generation)
        val(store)

    output:
        path("*_summary.targetp2.gz"), optional: true, emit: summary
        path("${slice_id}.expand.tsv"), emit: report
        path("${slice_id}.empty.tsv"),  emit: empty_report
        path("${slice_id}.genomes.tsv"), emit: genomes_report

    script:
    """
    set -euo pipefail
    ${params.targetp_python} ${projectDir}/bin/targetp_expand.py --map ${map} --genomes ${genomes} \\
        --store "${store}" --out-dir . --report ${slice_id}.expand.tsv --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.7) as int}GB --temp-dir "\${TMPDIR:-\$PWD}"
    # generation ${generation}: ties this task's cache key to the store state it read
    """

    stub:
    """
    printf 'locustag\\tstatus\\trows\\tempty\\tmissing\\n' > ${slice_id}.expand.tsv
    """
}

/*
 * ch_in: tuple(meta, proteins). Genomes whose result already exists are skipped; a result
 * older than its protein file is deleted first (same rule as staleGuard). Emits one
 * summary file per genome written in this run.
 */
workflow TARGETP_STORE {
    take:
    ch_in

    main:
    def store = params.targetp_store_dir as String
    def outs = { m -> bucketedOutputs(params.outdir as String, 'targetP', m.locustag as String, ['_summary.targetp2.gz']) }
    def todo = ch_in
        .map { item ->
            clearIfStale(item[1], outs.call(item[0]))
            item
        }
        .filter { item -> !outs.call(item[0]).every { f -> f.exists() } }

    // Slices are cut from genomes sorted by meta.id. The slice id is a hash of its members,
    // so it stays the same on -resume as long as the members do.
    def slices = todo
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .flatMap { list ->
            list.collate(params.targetp_hash_slice as int).collect { grp ->
                def lts = grp.collect { it[0].locustag }
                tuple('tps_' + lts.join(',').md5().take(10), lts, grp.collect { it[1] })
            }
        }
    TARGETP_HASH(slices)

    def pj = file("${store}/parts.json")
    def store_state = pj.exists() ? pj.text.md5() : 'empty'
    TARGETP_PLAN(TARGETP_HASH.out.map { it[3] }.collect(), store, store_state)

    RUN_TARGETP_CHUNK(TARGETP_PLAN.out.chunks.flatten())

    def results = RUN_TARGETP_CHUNK.out.toList().map { l ->
        tuple(l.collect { it[0] }, l.collect { it[1] }, l.collect { it[2] })
    }
    TARGETP_COMMIT(results.map { it[0] }, results.map { it[1] }, results.map { it[2] },
                   store, workflow.sessionId.toString().take(8))

    TARGETP_EXPAND(TARGETP_HASH.out.combine(TARGETP_COMMIT.out.generation.map { it.text.trim() }), store)

    // Genomes finished in an earlier run are emitted too (as direct mode does through storeDir), so a
    // collect()-based merge sees every genome and not only those written in this run.
    def already = ch_in
        .filter { item -> outs.call(item[0]).every { f -> f.exists() } }
        .map { item -> outs.call(item[0])[0] }

    emit:
    summary = TARGETP_EXPAND.out.summary.flatten().mix(already)
    report  = TARGETP_EXPAND.out.report
}
