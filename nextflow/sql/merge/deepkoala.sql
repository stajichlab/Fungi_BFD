-- MERGE_DEEPKOALA: per-genome <LOCUSTAG>.deepkoala_<release>.tsv.gz (bin/deepkoala_batch.py) -> deepkoala.parquet
-- Input columns (header line, TAB): id_protein id_ko probability threshold above_threshold
-- definition enzyme_commission. One row per protein; only rows with above_threshold = 1 are KO
-- assignments and only those are kept (the rest stay in the per-genome files).
-- species_prefix = protein_id up to the first '_' (as in the other merges).
-- A line with another number of fields, or another flag, stops the merge. The header test is in the
-- same CASE because DuckDB may run separate filters in any order.
COPY (
  WITH l AS (
    SELECT string_split(line, chr(9)) AS f
    FROM read_csv({files}, columns = {'line': 'VARCHAR'}, header = false, delim = chr(1),
                  quote = '', escape = '', auto_detect = false)
    WHERE len(line) > 0
  )
  SELECT split_part(f[1], '_', 1) AS species_prefix, f[1] AS protein_id,
         f[2] AS ko, f[3]::FLOAT AS probability, f[4]::FLOAT AS threshold,
         f[6] AS definition, NULLIF(f[7], '') AS ec, '{RELEASE}' AS model_release
  FROM l
  WHERE CASE WHEN f[1] = 'id_protein' THEN false
             WHEN len(f) <> 7 OR f[5] NOT IN ('0', '1')
             THEN error('bad deepkoala line: ' || array_to_string(f, ' | ')) ELSE f[5] = '1' END
) TO {out} (FORMAT PARQUET, COMPRESSION ZSTD);
