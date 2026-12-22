-- Copy to nextflow/sql/merge/mytool.sql.
-- MERGE_MYTOOL: per-genome <LOCUSTAG>.mytool.tsv.gz -> mytool.parquet
-- duckdb_merge.py fills {files} (the manifest's paths, in file-name order) and {out}.
-- Give every column an explicit type: auto-detection can differ between genomes.
-- To take a genome name from the file, use parse_filename(filename), not the full
-- path: the files are read from results/function/<tool>/<bucket>/.
COPY (
  SELECT split_part(protein_id, '_', 1) AS species_prefix, protein_id, hit, score
  FROM read_csv({files}, delim = chr(9), header = true, auto_detect = false,
                columns = {'protein_id': 'VARCHAR', 'hit': 'VARCHAR', 'score': 'DOUBLE'})
) TO {out} (FORMAT PARQUET, COMPRESSION ZSTD);
