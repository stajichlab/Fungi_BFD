include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_EGGNOG {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path manifest

    output:
        path("eggnog.parquet"), emit: parquet

    script:
    // DuckDB parses the per-genome files directly (bin/duckdb_merge.py +
    // sql/merge/eggnog.sql); same rows and columns as bin/merge_eggnog.py, which stays
    // in the repo as the reference. Input: a manifest of the per-genome files, not
    // the files (docs/ADDING_A_BFD_TOOL.md).
    def dm = "python3 ${projectDir}/bin/duckdb_merge.py --threads ${task.cpus} " +
             "--memory-limit ${(task.memory.toGiga() * 0.75) as int}GB"
    """
    # code md5 (task cache key): ${codeMd5(['bin/duckdb_merge.py', 'bin/merge_manifest.py', 'sql/merge'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    ${dm} --sql ${projectDir}/sql/merge/eggnog.sql --files ${manifest} --out eggnog.parquet --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('eggnog.parquet')}
    """

    stub:
    """
    printf 'species_prefix,protein_id,seed_ortholog,evalue,score,eggnog_ogs,cog_category,description,preferred_name,go_terms,ec,kegg_ko,kegg_pathway,cazy,pfams\\n' > eggnog.csv
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('eggnog.csv', sample_size=-1)) TO 'eggnog.parquet' (FORMAT PARQUET);"
    rm -f eggnog.csv
    """
}
