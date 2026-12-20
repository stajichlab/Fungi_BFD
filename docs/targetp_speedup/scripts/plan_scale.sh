#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 24gb --time 01:30:00 -p short --job-name=tp_plan_scale
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/scale/plan_scale.%j.log
# 1/10-scale test of targetp_plan.py: 10M distinct prefixes (200 chars) in 20 slice files, 5% repeated across slices,
# memory limit 7 GB (= 70 GB at full scale of ~98M prefixes). Reports wall time and peak RSS.
WT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_targetp/nextflow
W=${SCRATCH:?}/planscale; mkdir -p $W/in $W/out $W/store $W/tmp
/usr/bin/python3.12 - <<PY
import duckdb
con = duckdb.connect(); con.execute("SET threads=4")
N, S = 10_000_000, 20
for s in range(S):
    lo = s * N // S; hi = (s + 1) * N // S
    # slice s: its own ids, plus 5% extra ids taken from the previous slice (cross-slice duplicates)
    con.execute(f"""COPY (
      SELECT md5(i::VARCHAR) AS key,
             substr(md5((i*7)::VARCHAR)||md5((i*7+1)::VARCHAR)||md5((i*7+2)::VARCHAR)||md5((i*7+3)::VARCHAR)||md5((i*7+4)::VARCHAR)||md5((i*7+5)::VARCHAR)||md5((i*7+6)::VARCHAR),1,200) AS prefix
      FROM (SELECT range AS i FROM range({lo},{hi}) UNION ALL SELECT range FROM range({max(lo - (hi-lo)//20, 0)},{lo})) )
      TO '$W/in/slice_{s:02d}.prefix.tsv.gz' (FORMAT csv, DELIMITER '\t', HEADER false, QUOTE '', ESCAPE '', COMPRESSION gzip)""")
PY
du -sh $W/in
cd $W/out
/usr/bin/time -v /usr/bin/python3.12 $WT/bin/targetp_plan.py --prefix-files $W/in/*.gz --store $W/store --chunk-size 30000 \
    --out-dir . --threads 4 --memory-limit 7GB --temp-dir $W/tmp 2>&1 | egrep "unique_prefixes|Maximum resident|Elapsed|Exit status|Error|error" 
ls | head -2; ls | wc -l; cat plan.json | tr -d '\n '; echo
