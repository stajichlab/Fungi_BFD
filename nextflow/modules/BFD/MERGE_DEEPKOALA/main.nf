include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

// One row per protein with a DeepKOALA KO at or above the KO's threshold.
// DuckDB parses the per-genome files directly (bin/duckdb_merge.py + sql/merge/deepkoala.sql).
// The input is a manifest (toManifest() in utils.nf), not one staged file per genome.
process MERGE_DEEPKOALA {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path(manifest)

    output:
        path("deepkoala.parquet"), emit: parquet

    script:
    def dm = "python3 ${projectDir}/bin/duckdb_merge.py --threads ${task.cpus} " +
             "--memory-limit ${(task.memory.toGiga() * 0.75) as int}GB"
    """
    # code md5 (task cache key): ${codeMd5(['bin/duckdb_merge.py', 'sql/merge/deepkoala.sql'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    ${dm} --sql ${projectDir}/sql/merge/deepkoala.sql --files ${manifest} --out deepkoala.parquet \\
        --param RELEASE=${params.deepkoala_release} --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('deepkoala.parquet')}
    """

    stub:
    """
    module load duckdb 2>/dev/null || true
    printf 'id_protein\\tid_ko\\tprobability\\tthreshold\\tabove_threshold\\tdefinition\\tenzyme_commission\\n' | gzip > STUB.deepkoala.tsv.gz
    echo STUB.deepkoala.tsv.gz > deepkoala.files
    python3 ${projectDir}/bin/duckdb_merge.py --sql ${projectDir}/sql/merge/deepkoala.sql --files deepkoala.files \\
        --param RELEASE=${params.deepkoala_release} --out deepkoala.parquet
    """
}
