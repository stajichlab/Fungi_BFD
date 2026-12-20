#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:00:00 -p short
#SBATCH --job-name=tp_cpu
# Same as cpu_bench.sh but with libtensorflow 2.18.0 (LD_LIBRARY_PATH) and 1200 proteins.
OUT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/targetp_bench/cpu_compare_tf218
SRC=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/input/pep/Aaosphaeria_arxii_CBS_175.79.proteins.fa.gz
NPROT=1200
mkdir -p $OUT
source /etc/profile.d/modules.sh; module load targetp
export LD_LIBRARY_PATH=/bigdata/stajichlab/shared/lib/libtensorflow/2.18.0/lib:${LD_LIBRARY_PATH:-}
W=${SCRATCH:?}/tp_cpu_$SLURM_JOB_ID; mkdir -p $W; cd $W
HOST=$(hostname -s)
FEAT=$(scontrol show node $HOST | grep -o 'AvailableFeatures=[^ ]*' | cut -d= -f2)
MODEL=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //')
FLAGS=$(grep -m1 '^flags' /proc/cpuinfo | tr ' ' '\n' | grep -E '^(avx|avx2|avx512f|fma|bmi2|sse4_2)$' | sort | tr '\n' ',')
RES=$OUT/${HOST}_${SLURM_JOB_ID}.tsv
{ echo "# host=$HOST features=$FEAT"; echo "# model=$MODEL"; echo "# flags=$FLAGS"; echo "# load_at_start=$(cut -d' ' -f1-3 /proc/loadavg)"; echo "# proteins=$NPROT"; } > $RES
# CPUs this job may use (cgroup cpuset), expanded to a list
CL=$(taskset -pc $$ | sed 's/.*: //')
expand(){ local out=""; IFS=',' read -ra P <<< "$1"; for r in "${P[@]}"; do if [[ $r == *-* ]]; then out+=" $(seq ${r%-*} ${r#*-})"; else out+=" $r"; fi; done; echo $out; }
ALLOWED=($(expand "$CL")); echo "# allowed_cpus=${ALLOWED[*]}" >> $RES
join_cpus(){ local n=$1 l=""; for ((i=0;i<n;i++)); do l+="${ALLOWED[$i]},"; done; echo ${l%,}; }
zcat $SRC | awk -v n=$NPROT '/^>/{c++} c<=n' > sub.fa
run1(){ # name ncpu [env assignments...]
  local nm=$1 nc=$2; shift 2; mkdir -p $nm; local t=$(mktemp -d -p $W); local cl=$(join_cpus $nc)
  local s=$(date +%s.%N)
  ( cd $nm && env "$@" taskset -c $cl targetp -batch 100 -tmp $t -format short -fasta ../sub.fa -org non-pl -prefix $nm -verbose=false >/dev/null 2>$nm.err ); local rc=$?
  local e=$(date +%s.%N); local w=$(echo "$e - $s" | bc)
  printf "%s\tcpus=%s\twall_s=%.1f\tprot_per_s=%.2f\tprot_per_core_s=%.3f\trc=%s\n" $nm $nc $w $(echo "$NPROT / $w" | bc -l) $(echo "$NPROT / $w / $nc" | bc -l) $rc >> $RES; rm -rf $t
}
run1 t8      8 X=1
run1 t4      4 X=1
run1 t2      2 X=1
run1 t1      1 X=1
run1 t8_passive 8 OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=0
# eight 1-core processes, each with 1/8 of the proteins
awk '/^>/{c++} {print > ("slice_" (c%8) ".fa")}' sub.fa
s=$(date +%s.%N); pids=()
for i in 0 1 2 3 4 5 6 7; do
  mkdir -p p$i; t=$(mktemp -d -p $W)
  ( cd p$i && taskset -c ${ALLOWED[$i]} targetp -batch 100 -tmp $t -format short -fasta ../slice_$i.fa -org non-pl -prefix p$i -verbose=false >/dev/null 2>p$i.err ) &
  pids+=($!)
done; wait "${pids[@]}"; e=$(date +%s.%N); w=$(echo "$e - $s" | bc)
printf "packed_8x1\tcpus=8\twall_s=%.1f\tprot_per_s=%.2f\tprot_per_core_s=%.3f\trc=0\n" $w $(echo "$NPROT / $w" | bc -l) $(echo "$NPROT / $w / 8" | bc -l) >> $RES
run1 t8_repeat 8 X=1
# correctness: every config must match t8
ok=1
for n in t4 t2 t1 t8_passive t8_repeat; do cmp -s <(grep -v '^#' t8/t8_summary.targetp2 | sort) <(grep -v '^#' $n/${n}_summary.targetp2 | sort) || { echo "# MISMATCH $n" >> $RES; ok=0; }; done
cat p*/p*_summary.targetp2 | grep -v '^#' | sort > packed.sorted; cmp -s <(grep -v '^#' t8/t8_summary.targetp2 | sort) packed.sorted || { echo "# MISMATCH packed" >> $RES; ok=0; }
echo "# outputs_identical_to_t8=$ok" >> $RES
echo "# load_at_end=$(cut -d' ' -f1-3 /proc/loadavg)" >> $RES
