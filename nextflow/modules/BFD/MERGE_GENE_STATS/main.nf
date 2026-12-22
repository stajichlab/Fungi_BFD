include { tablesDir; codeMd5 } from '../../common/utils.nf'

// One task per gene-stats table (2026-12-03). The former single task ran the
// seven DuckDB passes in sequence: 3h 30m on 1 task at about 0.8 CPU average
// (trace, run 32634176). Each table reads only its own per-genome suffix
// (.<type>.csv.gz), so the total read volume is unchanged; the tasks just run
// together. The concurrency cap (maxForks, profile_BFD.config) limits how many
// tables read /bigdata at once.
//
// Input: `manifest_table` = [manifest, table], where table is one of TABLES
// below. Output: <table>.parquet, plus <table>.timing.tsv (wall time per table,
// published to logs/merge_timing so later runs can be compared).
process MERGE_GENE_STATS {
    tag        "${table}"
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy', pattern: '*.parquet'
    publishDir path: "${workflow.launchDir}/logs/merge_timing", mode: 'copy', pattern: '*.timing.tsv'

    input:
    tuple path(manifest), val(table)

    output:
    path "${table}.parquet",      emit: parquet
    path "${table}.timing.tsv",   emit: timing

    script:
    // Per-table settings. Only introns need upper-casing (soft-masked genomes
    // give lower-case splice pairs); gene_transcripts and gene_proteins drop the
    // sequence text, which lives in the bgzip + faidx copies (seqdb/).
    def excl = [gene_transcripts: 'CDS_sequence', gene_proteins: 'peptide', gene_introns: 'seq'].get(table, '')
    def upper = table == 'gene_introns' ? 'splice_5,splice_3' : ''
    """
    # code md5 (task cache key): ${codeMd5(['bin/manifest_to_parquet.py', 'bin/merge_manifest.py'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    start=\$(date +%s)
    python3 ${projectDir}/bin/manifest_to_parquet.py --manifest ${manifest} \\
        --exclude "${excl}" --upper "${upper}" \\
        --suffix .${table}.csv.gz \\
        --out ${table}.parquet --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.75) as int}GB --temp-dir \${SCRATCH:-\$PWD} \\
        | tee ${table}.build.log
    end=\$(date +%s)
    printf 'table\\tseconds\\tcpus\\tmemory_gb\\tbuild_log\\n' > ${table}.timing.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\n' ${table} \$((end - start)) ${task.cpus} ${task.memory.toGiga()} "\$(tail -1 ${table}.build.log)" >> ${table}.timing.tsv
    """

    stub:
    """
    printf 'id\\n' > ${table}.csv
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('${table}.csv', sample_size=-1)) TO '${table}.parquet' (FORMAT PARQUET);"
    rm -f ${table}.csv
    printf 'table\\tseconds\\tcpus\\tmemory_gb\\tbuild_log\\n' > ${table}.timing.tsv
    printf '%s\\t0\\t%s\\t%s\\tstub\\n' ${table} ${task.cpus} ${task.memory.toGiga()} >> ${table}.timing.tsv
    """
}
