include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

// One row per protein and KO above the ko_list threshold (bin/kofam_batch.py output).
// DuckDB parses the per-genome files directly (bin/duckdb_merge.py + sql/merge/kofam.sql).
process MERGE_KOFAM {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path(results)

    output:
        path("kofam.parquet"), emit: parquet

    script:
    def dm = "python3 ${projectDir}/bin/duckdb_merge.py --threads ${task.cpus} " +
             "--memory-limit ${(task.memory.toGiga() * 0.75) as int}GB"
    """
    # code md5 (task cache key): ${codeMd5(['bin/duckdb_merge.py', 'sql/merge/kofam.sql'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    printf '%s\\n' ${results} | LC_ALL=C sort > kofam.files
    ${dm} --sql ${projectDir}/sql/merge/kofam.sql --files kofam.files --out kofam.parquet --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('kofam.parquet')}
    """

    stub:
    """
    module load duckdb 2>/dev/null || true
    printf 'id_protein\\tid_ko\\tthreshold\\tscore\\tevalue\\tscore_type\\tdefinition\\tenzyme_commission\\n' | gzip > STUB.kofam.tsv.gz
    echo STUB.kofam.tsv.gz > kofam.files
    python3 ${projectDir}/bin/duckdb_merge.py --sql ${projectDir}/sql/merge/kofam.sql --files kofam.files --out kofam.parquet
    """
}
