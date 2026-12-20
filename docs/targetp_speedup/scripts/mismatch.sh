#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:30:00 -p short
#SBATCH --job-name=tp_mismatch
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/mismatch.%j.log
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full
B=$R/targetp_bench; OUT=$B/mismatch; mkdir -p $OUT
SRC=$R/input/pep/Aaosphaeria_arxii_CBS_175.79.proteins.fa.gz
source /etc/profile.d/modules.sh; module load targetp; TP=$(command -v targetp)
echo "host=$(hostname -s) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
W=${SCRATCH:?}/tpmm_$SLURM_JOB_ID; mkdir -p $W; cd $W
zcat $SRC | awk '/^>/{c++} c<=600' > sub.fa
CL=$(taskset -pc $$ | sed 's/.*: //')
expand(){ local out=""; IFS=',' read -ra P <<< "$1"; for r in "${P[@]}"; do if [[ $r == *-* ]]; then out+=" $(seq ${r%-*} ${r#*-})"; else out+=" $r"; fi; done; echo $out; }
ALLOWED=($(expand "$CL"))
awk '/^>/{c++} {print > ("slice_" (c%8) ".fa")}' sub.fa
for v in bundled: tf2.18:$B/tf_libs/tf_2.18.0/lib; do
  lib=${v%%:*}; ld=${v#*:}; LDP=""; [ -n "$ld" ] && LDP="LD_LIBRARY_PATH=$ld:${LD_LIBRARY_PATH:-}"
  echo "##### $lib"
  for cfg in t8 t1; do
    nc=${cfg#t}; cl=$(IFS=,; echo "${ALLOWED[*]:0:$nc}"); d=${lib}_$cfg; mkdir -p $d; t=$(mktemp -d -p $W)
    ( cd $d && env $LDP taskset -c $cl $TP -batch 100 -tmp $t -format short -fasta ../sub.fa -org non-pl -prefix x >/dev/null 2>&1 ); rm -rf $t
    cp $d/x_summary.targetp2 $OUT/${lib}_$cfg.targetp2
  done
  pids=(); for i in 0 1 2 3 4 5 6 7; do d=${lib}_p$i; mkdir -p $d; t=$(mktemp -d -p $W)
    ( cd $d && env $LDP taskset -c ${ALLOWED[$i]} $TP -batch 100 -tmp $t -format short -fasta ../slice_$i.fa -org non-pl -prefix x >/dev/null 2>&1 ) & pids+=($!); done; wait "${pids[@]}"
  { head -1 ${lib}_p0/x_summary.targetp2; cat ${lib}_p*/x_summary.targetp2 | grep -v '^#'; } > $OUT/${lib}_packed.targetp2
  for c in t1 packed; do /usr/bin/python3.12 $B/cmp_targetp.py $OUT/${lib}_t8.targetp2 $OUT/${lib}_$c.targetp2 "$lib $c vs t8"; done
done
echo "##### cross-library at t8"; /usr/bin/python3.12 $B/cmp_targetp.py $OUT/bundled_t8.targetp2 $OUT/tf2.18_t8.targetp2 "tf2.18 t8 vs bundled t8"
