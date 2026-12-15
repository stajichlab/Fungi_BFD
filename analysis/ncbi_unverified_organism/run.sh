#!/usr/bin/env bash
#SBATCH -J gmg_nakas -p short -c 8 --mem 16G -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/analysis/ncbi_unverified_organism/gmg.%j.log
# GmG check of the 2 genomes that NCBI now lists as Saccharomyces cerevisiae but BFD labels Nakaseomyces glabratus.
# The genomes are in the GmG index, so --exclude-ids hides their own entries.
set -euo pipefail
A=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/analysis/ncbi_unverified_organism
GR=/bigdata/stajichlab/shared/projects/GmG_runs
ASM=/bigdata/stajichlab/shared/projects/1KFG/2026/NCBI_fungi/source/NCBI_ASM
IDS="GCA_026225675.1_ASM2622567v1 GCA_051107375.1_ASM5110737v1"
rm -rf "$A/gmg_run"; : > "$A/exclude_ids.txt"; : > "$A/inputs.list"
for i in $IDS; do echo "$i" >> "$A/exclude_ids.txt"; ls "$ASM/$i/${i}_genomic.fna.gz" >> "$A/inputs.list"; done
"$GR/bin/gmg" run --list "$A/inputs.list" --index "$GR/index/bfd-2026.10.5-s10000.gmgi" \
  --exclude-ids "$A/exclude_ids.txt" --kind assembly --top 10 --threads 8 --no-report -o "$A/gmg_run"
