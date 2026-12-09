-- MERGE_EGGNOG: per-genome eggnog-mapper *.emapper.annotations.gz -> eggnog.parquet
-- Same rows and columns as bin/merge_eggnog.py: lines starting with '#' and blank
-- lines are skipped, as are lines with fewer than 21 TAB fields. species_prefix =
-- protein_id up to the first '_'. Kept columns (1-based field): 1 query, 2 seed_ortholog,
-- 3 evalue, 4 score, 7 COG_category, 8 Description, 9 Preferred_name, 10 GOs, 11 EC,
-- 12 KEGG_ko, 13 KEGG_Pathway, 19 CAZy, 21 PFAMs. Not kept (as in the Python script):
-- 5 eggNOG_OGs, 6 max_annot_lvl, 14-18 KEGG module/reaction/rclass/BRITE/TC, 20 BiGG.
COPY (
  WITH l AS (
    SELECT string_split(line, chr(9)) AS f
    FROM read_csv({files}, columns = {'line': 'VARCHAR'}, header = false, delim = chr(1),
                  quote = '', escape = '', auto_detect = false)
    WHERE len(line) > 0 AND line NOT LIKE '#%' AND regexp_matches(line, '\S')
  )
  SELECT split_part(f[1], '_', 1) AS species_prefix, f[1] AS protein_id,
         f[2] AS seed_ortholog, f[3]::DOUBLE AS evalue, f[4]::DOUBLE AS score,
         f[7] AS cog_category, f[8] AS description, f[9] AS preferred_name,
         f[10] AS go_terms, f[11] AS ec, f[12] AS kegg_ko, f[13] AS kegg_pathway,
         f[19] AS cazy, f[21] AS pfams
  FROM l
  WHERE len(f) >= 21
) TO {out} (FORMAT PARQUET, COMPRESSION ZSTD);
