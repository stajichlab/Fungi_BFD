# Telomere de novo fixes and gate: checks (2026-11-28)

Evidence for the `CHANGES.md` section "telomere de novo fixes and polarity test for units of every length".
Data: BFD_function run, 23,578 genomes with a telomere summary row, production `telomeres_v2` files.

## Scripts

The scripts were run from `/bigdata/stajichlab/jstajich/projects/AAFTF/docs/telomere_step_a/unit_fix_check/`
(results folder `results/`; here `outputs/`). Paths inside the scripts are absolute and point there and to the
BFD worktree `Fungi_BFD_wt_telomere_canonical`. Change them before a new run. Python: `/usr/bin/python3.12`.

| Script | What it does |
|---|---|
| `verify.py`, `run_verify.sh` | Picks every genome with a strand-balanced unit or a k-mer fallback end (9,706; 9,671 with a FASTA), reruns the fixed finder, and counts the forward and reverse cover of each fallback end. SLURM job 32559538, 8 CPUs, 1 h 41 min, 0 errors. |
| `analyze.py` | Calls for old/fixed finder x old gate/4-5 bp gate (`outputs/analysis.txt`, `call_states.tsv.gz`). |
| `analyze_rule3.py` | Calls with the polarity test for every unit length, and the recall check on `motif_found` genomes (`outputs/analysis_rule3.txt`, `call_rule3.tsv.gz`). |
| `check_bfd_code.py` | Runs `summarize_telomeres.py` (`load_denovo`, `telomere_call`) on all genomes and compares with `analyze_rule3.py`: 23,578 of 23,578 equal (`outputs/check_bfd_code.txt`). |
| `cross_check_aaftf.py` | Fixed finder + gate here against AAFTF `aaftf/telomere.py` (commit `0359b91`) on 160 genomes: same de novo call, unit, end count and polarity in 160 of 160 (`outputs/cross_check_aaftf.tsv`). |
| `detector_diff_aaftf.py` | `detect()` here against AAFTF `detect_tandem()` on 6,000 random cases: 0 differences. |

## Not stored here (size)

`new_denovo_summary.tsv.gz` (2.3 MB), `new_denovo_ends.tsv.gz` (8.3 MB) and `selected.tsv`: the fixed finder output
for the 9,671 genomes. They are in the AAFTF path above and can be made again with `verify.py`.

## Limits

- 35 selected genomes had no FASTA in `input/dna`; their old finder result was used.
- The recall check uses the motif tract as reference. It is not a curated truth set.
- The motif search was not changed and not rerun.

## After the pipeline rerun

`compare_after_rerun.py` compares the merged `telomere_summary` with the predicted call for each genome
(`outputs/call_rule3.tsv.gz`). Expected differences are listed in the script.

Rerun steps (see `TIDK_COMPARISON.md` for the earlier rerun of the same kind):

1. Wait until no Nextflow run with `run_telomeres: true` is live on `Fungi_BFD_runs/results`.
2. Move the store aside: `mv results/genome_stats/telomeres_v2 results/genome_stats/telomeres_v2.pre_unit_fix_<date>`.
   `BATCH_TELOMERES` uses `storeDir`, so a genome with files in the store is not run again.
3. Test: `N_TEST=20 FORCE=1 sbatch --time 04:00:00 rebuild_telomeres.sh run` with `WORKTREE` set to a checkout
   that has this change. Then all genomes: `FORCE=1 sbatch rebuild_telomeres.sh run`.
4. Merge: `FORCE=1 sbatch --time 1-00:00:00 rebuild_telomeres.sh merge`, then the dashboard database build.
5. Run `compare_after_rerun.py`.
