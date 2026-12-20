#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:30:00 -p short
#SBATCH --job-name=targetp_bench
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/bench.%j.log
set -uo pipefail
B=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench
SRC=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/input/pep/Aaosphaeria_arxii_CBS_175.79.proteins.fa.gz
source /etc/profile.d/modules.sh
module load targetp
W=${SCRATCH:?}/tpbench; mkdir -p $W; cd $W
zcat $SRC | awk '/^>/{n++} n<=3000' > sub3000.fa
zcat $SRC | awk '/^>/{n++} n<=20' > sub20.fa
# N-terminal 200 aa only
awk '/^>/{if(s)print substr(s,1,200);print;s="";next}{s=s $0}END{print substr(s,1,200)}' sub3000.fa > sub3000.n200.fa
grep -c '>' sub3000.fa sub3000.n200.fa
run(){ # name fasta batch
  local n=$1 f=$2 b=$3; mkdir -p $n; local t=$(mktemp -d -p $W)
  local s=$(date +%s.%N)
  ( cd $n && targetp -batch $b -tmp $t -format short -fasta ../$f -org non-pl -prefix $n -verbose=false >/dev/null 2>$n.err )
  local e=$(date +%s.%N)
  printf "%s\tbatch=%s\t%s\twall_s=%.1f\n" $n $b $f $(echo "$e - $s" | bc)
  rm -rf $t
}
run startup20  sub20.fa 50
run b50        sub3000.fa 50
run b200       sub3000.fa 200
run b1000      sub3000.fa 1000
run n200_b200  sub3000.n200.fa 200
# correctness: compare calls and probabilities with baseline
for n in b200 b1000 n200_b200; do
  echo "== $n vs b50: rows differing in Prediction column / max |dprob|"
  paste <(grep -v '^#' b50/b50_summary.targetp2 | sort) <(grep -v '^#' $n/${n}_summary.targetp2 | sort) | awk -F'\t' '{if($2!=$8)d++; for(i=3;i<=5;i++){x=$i-$(i+6); if(x<0)x=-x; if(x>m)m=x}; if($6!=$12)c++} END{print NR" rows; pred_diff="d+0"; cs_diff="c+0"; max_dprob="m+0}'
done
cp */*_summary.targetp2 $B/ 2>/dev/null
