// Copy to nextflow/modules/BFD/MERGE_MYTOOL/main.nf and replace MYTOOL / mytool.
include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_MYTOOL {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        // ONE file that lists the per-genome files. Never path(files): see
        // docs/ADDING_A_BFD_TOOL.md, "Why a manifest".
        path manifest

    output:
        path("mytool.parquet"), emit: parquet

    script:
    """
    # code md5 (task cache key): ${codeMd5(['bin/duckdb_merge.py', 'bin/merge_manifest.py', 'sql/merge/mytool.sql'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    python3 ${projectDir}/bin/duckdb_merge.py --sql ${projectDir}/sql/merge/mytool.sql \\
        --files ${manifest} --out mytool.parquet --threads ${task.cpus} \\
        --memory-limit ${(task.memory.toGiga() * 0.75) as int}GB --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('mytool.parquet')}
    """

    stub:
    """
    module load duckdb 2>/dev/null || true
    printf 'protein_id\\thit\\tscore\\n' | gzip > STUB.mytool.tsv.gz
    echo STUB.mytool.tsv.gz > stub.files
    python3 ${projectDir}/bin/duckdb_merge.py --sql ${projectDir}/sql/merge/mytool.sql --files stub.files --out mytool.parquet
    """
}
