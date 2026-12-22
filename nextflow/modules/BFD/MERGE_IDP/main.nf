include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_IDP {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path idp_manifest
        path sum_manifest

    output:
        path("idp.parquet"),         emit: idp
        path("idp_summary.parquet"), emit: summary

    script:
    // DuckDB reads the staged .csv.gz files directly (bin/manifest_to_parquet.py);
    // the inputs arrive as two manifest files (one path per line), not as staged
    // files. Staging 24,353 genomes x 2 files made Nextflow write a ~49,000-line
    // nxf_stage function into .command.run; bash dumped core (exit 139) on it
    // (job 33426509, 2026-12-21). Same pattern as MERGE_AA_FREQ. On 1,018
    // genomes the DuckDB reader took 98 s -> 8.6 s, identical output (2026-11-06).
    def m2p = "python3 ${projectDir}/bin/manifest_to_parquet.py --threads ${task.cpus} " +
              "--memory-limit ${(task.memory.toGiga() * 0.75) as int}GB"
    """
    # code md5 (task cache key): ${codeMd5(['bin/manifest_to_parquet.py', 'bin/merge_manifest.py'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    ${m2p} --manifest ${idp_manifest} --out idp.parquet         --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('idp.parquet')}
    ${m2p} --manifest ${sum_manifest} --out idp_summary.parquet --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('idp_summary.parquet')}
    """

    stub:
    """
    printf 'species_prefix,protein_id,IDP_start,IDP_end,IDP_length,mean_score\\n' | gzip > idp.csv.gz
    printf 'species_prefix,protein_id,IDP_residues,IDP_fraction,length\\n'        | gzip > idp_summary.csv.gz
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('idp.csv.gz', sample_size=-1)) TO 'idp.parquet' (FORMAT PARQUET);"
    duckdb -c "COPY (SELECT * FROM read_csv_auto('idp_summary.csv.gz', sample_size=-1)) TO 'idp_summary.parquet' (FORMAT PARQUET);"
    rm -f idp.csv.gz idp_summary.csv.gz
    """
}
