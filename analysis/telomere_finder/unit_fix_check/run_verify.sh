#!/bin/bash
#SBATCH -p epyc
#SBATCH -J telo_unitfix
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o /bigdata/stajichlab/jstajich/projects/AAFTF/docs/telomere_step_a/unit_fix_check/logs/verify.%j.out
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
D=/bigdata/stajichlab/jstajich/projects/AAFTF/docs/telomere_step_a/unit_fix_check
/usr/bin/python3.12 $D/verify.py $D/results 8
