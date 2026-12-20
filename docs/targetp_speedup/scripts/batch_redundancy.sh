#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 1 --mem 32gb --time 01:00:00 -p short
#SBATCH --job-name=tp_batch_red
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/batch_redundancy.%j.log
/usr/bin/python3.12 /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/batch_redundancy.py /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/hashes
