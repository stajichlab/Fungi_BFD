#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 24gb --time 01:30:00 -p short --job-name=tp_ce_scale
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/scale/commit_expand_scale.%j.log
# 1/10-scale test of targetp_commit.py and targetp_expand.py (code from origin/main, extracted to ./code).
# Store A = one commit of 2.5 M rows; store B = one commit of 10 M rows (memory limit 3 GB = about 30 GB at full scale).
# EXPAND: one slice of 5.2 M proteins (500 genomes x 10.4 k) against A and against B, memory limit 8 GB (the real label's 70% of 12 GB).
S=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/scale; C=$S/code/nextflow/bin
W=$S/ce_$SLURM_JOB_ID; mkdir -p $W/in $W/storeA $W/storeB $W/outA $W/outB $W/tmp; TMP=${SCRATCH:?}/ce_tmp; mkdir -p $TMP
/usr/bin/python3.12 - <<PY
import duckdb, json
W = "$W"
con = duckdb.connect(); con.execute("SET threads=4")
def chunks(n_total, tag, n_chunks):
    per = n_total // n_chunks
    for c in range(n_chunks):
        lo, hi = c * per, (c + 1) * per
        con.execute(f"""COPY (SELECT md5(i::VARCHAR) AS key,
              CASE i % 3 WHEN 0 THEN 'noTP' WHEN 1 THEN 'SP' ELSE 'mTP' END AS call,
              (CASE i % 3 WHEN 0 THEN 'noTP' WHEN 1 THEN 'SP' ELSE 'mTP' END)||chr(9)||'0.100000'||chr(9)||'0.800000'||chr(9)||'0.100000'||chr(9)||'CS pos: 19-20. AAA-BB. Pr: 0.5000' AS rest
              FROM range({lo},{hi}) t(i)) TO '{W}/in/{tag}_{c:03d}.rows.parquet' (FORMAT parquet, COMPRESSION zstd)""")
        con.execute(f"""COPY (SELECT md5(i::VARCHAR) AS key,
              substr(md5((i*7)::VARCHAR)||md5((i*7+1)::VARCHAR)||md5((i*7+2)::VARCHAR)||md5((i*7+3)::VARCHAR)||md5((i*7+4)::VARCHAR)||md5((i*7+5)::VARCHAR)||md5((i*7+6)::VARCHAR),1,200) AS prefix
              FROM range({lo},{hi}) t(i)) TO '{W}/in/{tag}_{c:03d}.prefix.parquet' (FORMAT parquet, COMPRESSION zstd)""")
        json.dump({"tf_version":"synthetic","libtensorflow_sha256":"0"*64,"libtensorflow_framework_sha256":"1"*64,"targetp_sha256":"2"*64}, open(f"{W}/in/{tag}_{c:03d}.lib.json","w"))
chunks(2_500_000, "A", 5)      # 5 chunks of 500 k
chunks(10_000_000, "B", 20)    # 20 chunks of 500 k
# one slice: 500 genomes x ~10.4 k proteins; keys drawn from store B, 40% repeated inside the slice
con.execute(f"""COPY (SELECT 'L'||lpad(((r % 500))::VARCHAR,3,'0') AS lt, r AS ord, 'p'||r::VARCHAR AS pid,
      md5((hash(r) % 6000000)::VARCHAR) AS key FROM range(0,5200000) t(r) ORDER BY lt, ord)
      TO '{W}/slice.map.tsv' (FORMAT csv, DELIMITER chr(9), HEADER false, QUOTE '', ESCAPE '')""")
open(f"{W}/slice.genomes.tsv","w").write("".join(f"L{g:03d}\tok\t10400\t0\n" for g in range(500)))
PY
gzip -f $W/slice.map.tsv; du -sh $W/in
for s in A B; do
  n=$([ $s = A ] && echo 5 || echo 20)
  ROWS=$(ls $W/in/${s}_*.rows.parquet); PFX=$(ls $W/in/${s}_*.prefix.parquet); LIBS=$(ls $W/in/${s}_*.lib.json)
  echo "== COMMIT store $s ($n chunks)"
  /usr/bin/time -v /usr/bin/python3.12 $C/targetp_commit.py --store $W/store$s --rows $ROWS --prefixes $PFX --libs $LIBS \
     --run-id scale --threads 4 --memory-limit 3GB --temp-dir $TMP --out $W/commit$s.json 2>&1 | egrep "new_rows|Maximum resident|Elapsed|Exit status|rror"
  du -sh $W/store$s
done
for s in A B; do
  echo "== EXPAND against store $s"
  /usr/bin/time -v /usr/bin/python3.12 $C/targetp_expand.py --map $W/slice.map.tsv.gz --genomes $W/slice.genomes.tsv --store $W/store$s \
     --out-dir $W/out$s --report $W/out$s/report.tsv --threads 2 --memory-limit 8GB --temp-dir $TMP 2>&1 | egrep "genomes=|Maximum resident|Elapsed|Exit status|rror|WARN"
  echo "genome files: $(ls $W/out$s/*_summary.targetp2.gz 2>/dev/null | wc -l); status: $(cut -f2 $W/out$s/report.tsv | sort | uniq -c | tr '\n' ' ')"
done
