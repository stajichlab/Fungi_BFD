#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:30:00 -p short
#SBATCH --job-name=tp_fullswap
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/full_swap.%j.log
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full
B=$R/targetp_bench; OUT=$B/full_swap; mkdir -p $OUT
SRC=$R/input/pep/Aaosphaeria_arxii_CBS_175.79.proteins.fa.gz
BASE=$R/results/function/targetP/8b/FF5840CF_summary.targetp2.gz   # made by the pipeline with the bundled lib
source /etc/profile.d/modules.sh; module load targetp; TP=$(command -v targetp)
echo "host=$(hostname -s) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
W=${SCRATCH:?}/tpfull_$SLURM_JOB_ID; mkdir -p $W; cd $W
zcat $SRC > prot.fa; echo "proteins: $(grep -c '>' prot.fa)"
for v in tf2.18:$B/tf_libs/tf_2.18.0/lib tf1.15:$B/tf_libs/tf_1.15.0/lib; do
  n=${v%%:*}; ld=${v#*:}; mkdir -p $n; t=$(mktemp -d -p $W); s=$(date +%s.%N)
  ( cd $n && LD_LIBRARY_PATH=$ld:${LD_LIBRARY_PATH:-} $TP -batch 50 -tmp $t -format short -fasta ../prot.fa -org non-pl -prefix FF5840CF >$n.out 2>$n.err ); rc=$?
  e=$(date +%s.%N); printf "RESULT %s full proteome rc=%s wall_s=%.1f\n" $n $rc $(echo "$e - $s" | bc)
  cp $n/FF5840CF_summary.targetp2 $OUT/FF5840CF_summary.$n.targetp2; rm -rf $t
  /usr/bin/python3.12 $B/cmp_targetp.py $BASE $OUT/FF5840CF_summary.$n.targetp2 "$n vs pipeline(bundled)"
done
