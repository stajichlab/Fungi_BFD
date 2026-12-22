include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_DEEPTMHMM {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path manifest

    output:
        path("deeptmhmm.parquet"), emit: parquet

    script:
    """
    # code md5 (task cache key): ${codeMd5(['bin/merge_deeptmhmm.py', 'bin/merge_manifest.py'])}
    set -euo pipefail
    python3 ${projectDir}/bin/merge_deeptmhmm.py -o deeptmhmm.csv --manifest ${manifest}
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('deeptmhmm.csv', sample_size=-1)) TO 'deeptmhmm.parquet' (FORMAT PARQUET);"
    ${coverageCheck('deeptmhmm.parquet')}
    rm -f deeptmhmm.csv
    """

    stub:
    """
    printf 'species_prefix,protein_id,feature,start,end\\n' > deeptmhmm.csv
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('deeptmhmm.csv', sample_size=-1)) TO 'deeptmhmm.parquet' (FORMAT PARQUET);"
    rm -f deeptmhmm.csv
    """
}
