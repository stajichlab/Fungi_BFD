include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_TCDB {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path(blasttabs)

    output:
        path("tcdb.parquet"), emit: parquet

    script:
    // DuckDB parses the per-genome files directly (bin/duckdb_merge.py +
    // sql/merge/tcdb.sql); same rows and columns as bin/merge_tcdb.py, which stays
    // in the repo as the reference. File lists use the printf builtin (no ARG_MAX
    // limit) and are sorted like the Python script sorted its inputs.
    def dm = "python3 ${projectDir}/bin/duckdb_merge.py --threads ${task.cpus} " +
             "--memory-limit ${(task.memory.toGiga() * 0.75) as int}GB"
    """
    # code md5 (task cache key): ${codeMd5(['bin/duckdb_merge.py', 'sql/merge'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    printf '%s\\n' ${blasttabs} | LC_ALL=C sort > tcdb.files
    ${dm} --sql ${projectDir}/sql/merge/tcdb.sql --files tcdb.files --out tcdb.parquet --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('tcdb.parquet')}
    """

    stub:
    """
    printf 'species_prefix,protein_id,tc_number,percent_identity,aln_length,mismatches,gap_openings,q_start,q_end,s_start,s_end,evalue,bitscore\\n' > tcdb.csv
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('tcdb.csv', sample_size=-1)) TO 'tcdb.parquet' (FORMAT PARQUET);"
    rm -f tcdb.csv
    """
}
