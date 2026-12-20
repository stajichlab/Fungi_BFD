#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 --mem 1gb --time 00:10:00 -p short
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/locktest/job.%j.log
# Cross-node flock test on /bigdata (GPFS): hold an exclusive lock 45 s, log start/end with ns timestamps.
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/locktest
/usr/bin/python3.12 - <<PY
import fcntl, time, socket, os
# wait until the shared start time so both jobs contend for the lock together
t0 = float(open("$D/start_at").read())
while time.time() < t0: time.sleep(0.2)
f = open("$D/.lock", "w")
fcntl.flock(f, fcntl.LOCK_EX)
s = time.time(); time.sleep(45); e = time.time()
open("$D/intervals.tsv", "a").write(f"{socket.gethostname()}\t{s:.3f}\t{e:.3f}\n")
fcntl.flock(f, fcntl.LOCK_UN)
PY
