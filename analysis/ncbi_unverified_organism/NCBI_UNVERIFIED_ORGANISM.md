# NCBI "unverified source organism" warning vs BFD taxonomy

Date: 2026-12-14.

## Question
NCBI marks some assemblies as atypical with the warning `unverified source organism`. Which BFD genomes carry it, and does NCBI's current organism name differ from the BFD name?

## Method
- Source: `datasets summary genome taxon fungi` run 2026-12-14. Stored as `1KFG/2026/NCBI_fungi/lib/ncbi_accessions_20261214.json.gz` (27,997 reports).
- Field read: `assembly_info.atypical` (`is_atypical`, `warnings`). The same fields come from `dataformat tsv genome --fields accession,assminfo-atypicalis-atypical,assminfo-atypicalwarnings`.
- Joined to `samples.csv` on the accession (first two `_` fields of ASMID).
- Output: `data/curation/unverified_source_organism.tsv`.

## Results
- 24,601 of 24,608 BFD accessions are in the snapshot. 7 are not.
- 198 BFD genomes have the warning. The 2026-10-23 snapshot gave the same 198.
- 184 have the same organism name at NCBI and in BFD. 14 differ.
- 11 of the 14 differ only in formatting (`[Candida] sp.`, `sp. 05/00`, `(nom. inval.)`).
- 2 differ in the species: `GCA_026225675.1_ASM2622567v1` and `GCA_051107375.1_ASM5110737v1`. BFD says *Nakaseomyces glabratus* (taxid 5478). NCBI now says *Saccharomyces cerevisiae* (taxid 4932).
- `GCA_062012681.1_Pb339_ONT` is not flagged by NCBI.

## GmG check of the 2 genomes
`run.sh`, GmG v0.3.2, index `bfd-2026.10.5-s10000.gmgi`, thresholds `known`. The genomes are in the index, so `--exclude-ids` hid their own entries.
- Both genomes are called *Nakaseomyces glabratus* at species level (taxid 5478).
- All 10 top hits of each genome are *N. glabratus* (shared hashes 1,076-1,174).
- No *S. cerevisiae* hit is in the top 10. This does not rule out that NCBI has a reason for the change. It shows the sequence matches *N. glabratus* in the index.
- Output: `gmg_run/results.tsv`, `gmg_run/hits.tsv`.

## Decision
No suppression and no override change was made. The two genomes keep the `overrides.csv` taxonomy (*N. glabratus*). They are also in `suppress.txt` for low quality (2026-10-05), unchanged.
