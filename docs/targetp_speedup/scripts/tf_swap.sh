#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:30:00 -p short
#SBATCH --job-name=tp_tfswap
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/tf_swap.%j.log
# Does TargetP 2.0 run against an official newer libtensorflow? Installed package is not modified:
# the swap uses LD_LIBRARY_PATH (the binary has RUNPATH $ORIGIN/../lib, which LD_LIBRARY_PATH overrides).
B=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench
SRC=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/input/pep/Aaosphaeria_arxii_CBS_175.79.proteins.fa.gz
source /etc/profile.d/modules.sh; module load targetp
TP=$(command -v targetp)
W=${SCRATCH:?}/tpswap_$SLURM_JOB_ID; mkdir -p $W; cd $W
echo "host=$(hostname -s) model=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
zcat $SRC | awk '/^>/{c++} c<=600' > sub600.fa; zcat $SRC | awk '/^>/{c++} c<=20' > sub20.fa
trial(){ # name libdir fasta
  local nm=$1 ld=$2 fa=$3; mkdir -p $nm; local t=$(mktemp -d -p $W)
  local env_ld=""; [ -n "$ld" ] && env_ld="LD_LIBRARY_PATH=$ld:${LD_LIBRARY_PATH:-}"
  echo "== $nm: libtensorflow resolved to: $(env $env_ld ldd $TP | grep 'libtensorflow.so' | awk '{print $3}')"
  local s=$(date +%s.%N)
  ( cd $nm && env $env_ld $TP -batch 100 -tmp $t -format short -fasta ../$fa -org non-pl -prefix $nm >$nm.out 2>$nm.err ); local rc=$?
  local e=$(date +%s.%N)
  printf "RESULT %s\trc=%s\twall_s=%.1f\n" $nm $rc $(echo "$e - $s" | bc)
  echo "-- stderr (first 8 lines) of $nm:"; head -8 $nm/$nm.err; rm -rf $t
}
# smoke test on 20 proteins first
for v in bundled:"" tf1.15:$B/tf_libs/tf_1.15.0/lib tf2.18:$B/tf_libs/tf_2.18.0/lib; do trial smoke_${v%%:*} "${v#*:}" sub20.fa; done
# timing on 600 proteins (same node, same job)
for v in bundled:"" tf1.15:$B/tf_libs/tf_1.15.0/lib tf2.18:$B/tf_libs/tf_2.18.0/lib bundled:""; do n=${v%%:*}; [ -d run_$n ] && n=${n}_2; trial run_$n "${v#*:}" sub600.fa; done
echo "== output comparison vs bundled (Prediction column, CS position, max |dprob| over noTP/SP/mTP)"
for n in tf1.15 tf2.18 bundled_2; do
  f=run_$n/run_${n}_summary.targetp2; [ -s $f ] || { echo "$n: no output"; continue; }
  paste <(grep -v '^#' run_bundled/run_bundled_summary.targetp2 | sort) <(grep -v '^#' $f | sort) | awk -F'\t' -v n=$n '{if($2!=$8)d++; if($6!=$12)c++; for(i=3;i<=5;i++){x=$i-$(i+6); if(x<0)x=-x; if(x>m)m=x}} END{print n": rows="NR" pred_diff="d+0" cs_diff="c+0" max_dprob="m+0}'
done
cp -r run_*/run_*_summary.targetp2 $B/ 2>/dev/null
