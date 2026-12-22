include { tablesDir; coverageCheck; codeMd5 } from '../../common/utils.nf'

process MERGE_INFERNAL {
    label      'merge'
    publishDir path: { tablesDir() }, mode: 'copy'

    input:
        path manifest
        path samples

    output:
        path("infernal_rfam.parquet"), emit: parquet

    script:
    // DuckDB parses the per-genome files directly (bin/duckdb_merge.py +
    // sql/merge/infernal.sql); same rows, columns and types as the former Python
    // merge, checked on real BFD files (sql/merge/README_agent*.md, 2026-11-06).
    // Input: a manifest of the per-genome files, not the files (docs/ADDING_A_BFD_TOOL.md).
    //
    // Infernal names its output after meta.id (the `<out>` tag), not LOCUSTAG, so
    // the merge also takes samples.csv and builds an `<out>` -> LOCUSTAG map with
    // bin/sample_tag.py. sql/merge/infernal.sql joins it to write species_prefix,
    // the genome key the rest of BFD joins on. Do not rebuild that tag anywhere
    // else: sample_tag.py is the port of makeSampleTag() and is tested against the
    // names the pipeline has actually written (tests/test_sample_tag.py).
    def dm = "python3 ${projectDir}/bin/duckdb_merge.py --threads ${task.cpus} " +
             "--memory-limit ${(task.memory.toGiga() * 0.75) as int}GB"
    """
    # code md5 (task cache key): ${codeMd5(['bin/duckdb_merge.py', 'bin/merge_manifest.py', 'bin/sample_tag.py', 'sql/merge'])}
    set -euo pipefail
    module load duckdb 2>/dev/null || true
    python3 ${projectDir}/bin/sample_tag.py --samples ${samples} -o out_locustag.tsv
    ${dm} --sql ${projectDir}/sql/merge/infernal.sql --files ${manifest} --out infernal_rfam.parquet \\
        --param map="'out_locustag.tsv'" --temp-dir \${SCRATCH:-\$PWD}
    ${coverageCheck('infernal_rfam.parquet')}
    """

    // The stub schema must match the real merge's: a stub run is what the
    // -profile BFD,test checks read. Before 2026-12-22 it named columns the SQL
    // has not produced since the --fmt 2 fix (query_name, and a species_prefix
    // that did not yet exist), so those checks tested a table that never shipped.
    stub:
    """
    printf 'species_prefix,genome_out,target_name,target_acc,contig,clan,mdl_from,mdl_to,seq_from,seq_to,strand,trunc,gc,bias,score,evalue,inc,olp,mdl_len,seq_len,description\\n' > infernal_rfam.csv
    module load duckdb 2>/dev/null || true
    duckdb -c "COPY (SELECT * FROM read_csv_auto('infernal_rfam.csv', sample_size=-1)) TO 'infernal_rfam.parquet' (FORMAT PARQUET);"
    rm -f infernal_rfam.csv
    """
}
