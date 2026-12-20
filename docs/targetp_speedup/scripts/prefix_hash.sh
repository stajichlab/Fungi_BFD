#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 1 --mem 4gb --time 02:00:00 -p short
#SBATCH --array=0-11,15-17,19,20,23
#SBATCH --job-name=tp_prefix_hash
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/prefix_hash.%A_%a.log
B=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench
/usr/bin/python3.12 $B/prefix_hash.py /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/input/pep $B/hashes $SLURM_ARRAY_TASK_ID 24
