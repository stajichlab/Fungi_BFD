include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_TRNASCAN {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path manifest

    output:
        path("trnascan.parquet"), emit: parquet

    script:
    """
    # code md5 (task cache key): ${codeMd5(['bin/merge_trnascan.py', 'bin/merge_manifest.py'])}
    set -euo pipefail
    python3 ${projectDir}/bin/merge_trnascan.py -o trnascan.csv --manifest ${manifest}
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('trnascan.csv', sample_size=-1)) TO 'trnascan.parquet' (FORMAT PARQUET);"
    ${coverageCheck('trnascan.parquet')}
    rm -f trnascan.csv
    """

    stub:
    """
    printf 'species_prefix,contig,start,end,strand,product,note\\n' > trnascan.csv
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('trnascan.csv', sample_size=-1)) TO 'trnascan.parquet' (FORMAT PARQUET);"
    rm -f trnascan.csv
    """
}
