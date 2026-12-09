-- MERGE_TCDB: per-genome TCDB blastp -outfmt 6 tables (*.blasttab.gz) -> tcdb.parquet
-- Same rows and columns as bin/merge_tcdb.py: every non-empty line is one row;
-- species_prefix = protein_id up to the first '_'; tc_number = last '|'-delimited
-- field of the subject id (gnl|TC-DB|Q9X2H0|2.A.1.2.28 -> 2.A.1.2.28).
-- Each line is read whole (delim chr(1) never occurs) and split on TAB, so blank
-- lines and empty files are safe.
COPY (
  WITH l AS (
    SELECT string_split(line, chr(9)) AS f
    FROM read_csv({files}, columns = {'line': 'VARCHAR'}, header = false, delim = chr(1),
                  quote = '', escape = '', auto_detect = false)
    WHERE len(line) > 0
  )
  SELECT split_part(f[1], '_', 1) AS species_prefix, f[1] AS protein_id,
         string_split(f[2], '|')[-1] AS tc_number,
         f[3]::DOUBLE AS percent_identity, f[4]::BIGINT AS aln_length,
         f[5]::BIGINT AS mismatches, f[6]::BIGINT AS gap_openings,
         f[7]::BIGINT AS q_start, f[8]::BIGINT AS q_end,
         f[9]::BIGINT AS s_start, f[10]::BIGINT AS s_end,
         f[11]::DOUBLE AS evalue, f[12]::DOUBLE AS bitscore
  FROM l
) TO {out} (FORMAT PARQUET, COMPRESSION ZSTD);
