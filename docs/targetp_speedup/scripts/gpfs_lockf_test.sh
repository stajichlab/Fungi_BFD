#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 --mem 1gb --time 00:15:00 -p short
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/locktest/job2.%j.log
# Cross-node lock test on /bigdata (GPFS): POSIX fcntl lock, then exclusive-create lock file. 45 s hold each.
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/locktest
/usr/bin/python3.12 - <<PY
import fcntl, time, socket, os
D = "$D"; host = socket.gethostname()
def wait(path):
    t0 = float(open(path).read())
    while time.time() < t0: time.sleep(0.2)
def log(mode, s, e): open(f"{D}/intervals_{mode}.tsv", "a").write(f"{host}\t{s:.3f}\t{e:.3f}\n")
# 1. POSIX byte-range lock (lockf)
wait(D + "/start_lockf")
f = open(D + "/.lock_lockf", "w")
fcntl.lockf(f, fcntl.LOCK_EX)
s = time.time(); time.sleep(45); e = time.time(); log("lockf", s, e)
fcntl.lockf(f, fcntl.LOCK_UN)
# 2. exclusive create of a lock file
wait(D + "/start_excl")
path = D + "/.lock_excl"
while True:
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY); break
    except FileExistsError:
        time.sleep(0.5)
s = time.time(); time.sleep(45); e = time.time(); log("excl", s, e)
os.close(fd); os.unlink(path)
PY
