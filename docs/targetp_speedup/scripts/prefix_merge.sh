#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 1 --mem 24gb --time 01:00:00 -p short
#SBATCH --job-name=tp_prefix_merge
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/prefix_merge.%j.log
module load miniconda3 2>/dev/null
/usr/bin/python3.12 -c "import numpy" 2>/dev/null || { echo "no numpy in /usr/bin/python3.12"; exit 1; }
/usr/bin/python3.12 /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/prefix_merge.py /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/hashes
