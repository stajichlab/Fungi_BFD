-- MERGE_KOFAM: per-genome <LOCUSTAG>.kofam.tsv.gz (bin/kofam_batch.py) -> kofam.parquet
-- Input columns (header line, TAB): id_protein id_ko threshold score evalue score_type
-- definition enzyme_commission. One row per protein and KO at or above the KO's ko_list
-- threshold. species_prefix = protein_id up to the first '_' (as in the other merges).
-- The header line is dropped by matching its first field.
COPY (
  WITH l AS (
    SELECT string_split(line, chr(9)) AS f
    FROM read_csv({files}, columns = {'line': 'VARCHAR'}, header = false, delim = chr(1),
                  quote = '', escape = '', auto_detect = false)
    WHERE len(line) > 0 AND NOT starts_with(line, 'id_protein' || chr(9))
  )
  SELECT split_part(f[1], '_', 1) AS species_prefix, f[1] AS protein_id,
         f[2] AS ko, f[3]::DOUBLE AS threshold, f[4]::DOUBLE AS score,
         f[5]::DOUBLE AS evalue, f[6] AS score_type, f[7] AS definition,
         NULLIF(f[8], '') AS ec
  FROM l
  WHERE len(f) = 8
) TO {out} (FORMAT PARQUET, COMPRESSION ZSTD);
