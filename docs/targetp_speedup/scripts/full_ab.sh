#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 02:00:00 -p short
#SBATCH --job-name=tp_fullab
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/full_ab.%j.log
# Same node, back to back: full proteome with bundled lib, then with libtensorflow 2.18.0.
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full
B=$R/targetp_bench; OUT=$B/full_ab; mkdir -p $OUT
SRC=$R/input/pep/Aaosphaeria_arxii_CBS_175.79.proteins.fa.gz
source /etc/profile.d/modules.sh; module load targetp; TP=$(command -v targetp)
echo "host=$(hostname -s) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2) load_start=$(cut -d' ' -f1-3 /proc/loadavg)"
W=${SCRATCH:?}/tpab_$SLURM_JOB_ID; mkdir -p $W; cd $W; zcat $SRC > prot.fa
for v in bundled: tf2.18:$B/tf_libs/tf_2.18.0/lib; do
  n=${v%%:*}; ld=${v#*:}; LDP=""; [ -n "$ld" ] && LDP="LD_LIBRARY_PATH=$ld:${LD_LIBRARY_PATH:-}"
  mkdir -p $n; t=$(mktemp -d -p $W); s=$(date +%s.%N)
  ( cd $n && env $LDP $TP -batch 50 -tmp $t -format short -fasta ../prot.fa -org non-pl -prefix FF5840CF >/dev/null 2>&1 ); rc=$?
  e=$(date +%s.%N); printf "RESULT %s full proteome (12794) rc=%s wall_s=%.1f load_end=%s\n" $n $rc $(echo "$e - $s" | bc) "$(cut -d' ' -f1-3 /proc/loadavg)"
  cp $n/FF5840CF_summary.targetp2 $OUT/FF5840CF_summary.$n.targetp2; rm -rf $t
done
/usr/bin/python3.12 $B/cmp_targetp.py $OUT/FF5840CF_summary.bundled.targetp2 $OUT/FF5840CF_summary.tf2.18.targetp2 "tf2.18 vs bundled (same node)"
