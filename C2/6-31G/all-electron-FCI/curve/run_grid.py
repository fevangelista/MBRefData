"""Process this host's assigned FCI blocks, one at a time."""
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from grid import cfg, point_name, root
from summarize import point_result


def capacity():
    active = 0
    for proc in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            args = proc.read_bytes().split(b"\x00")
        except OSError:
            continue
        if any(a.endswith(b"/threshold.py") or a==b"threshold.py" for a in args):
            active += 1
    available = next(line for line in Path("/proc/meminfo").read_text().splitlines() if line.startswith("MemAvailable:"))
    return active, int(available.split()[1]) / 1024**2


def run(worker):
    os.environ.update(OMP_NUM_THREADS="4",OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
                      MKL_NUM_THREADS="1",OMP_MAX_ACTIVE_LEVELS="1",PYTHONUNBUFFERED="1")
    pending = [(r,s) for r in cfg["workers"][worker] for s in cfg["roots"]]
    print(time.ctime(),worker,len(pending),"assigned blocks",flush=True)
    def block(r,sector,n=None):
        point = root/point_name(r)
        name = f"{sector}-n{n}" if n else sector
        extra = [str(n)] if n else []
        if (point/(name+".json")).exists(): return 0
        for attempt in range(2):
            if worker!="workstation":
                waiting = False
                while True:
                    active, gb = capacity()
                    if active <= 1 and gb >= 48: break
                    if not waiting:
                        print(time.ctime(),"Waiting for N2 capacity",active,"workers,",round(gb,1),"GiB free",flush=True)
                    waiting = True
                    time.sleep(60)
            print(time.ctime(),"Starting",r,sector,flush=True)
            with (point/(name+".out")).open("a") as log:
                rc = subprocess.call([sys.executable,"-u",str(root/"solve.py"),str(r),sector,*extra],
                                     cwd=root,stdout=log,stderr=subprocess.STDOUT)
            print(time.ctime(),"Exit",r,sector,rc,flush=True)
            if rc != -9: return rc
            time.sleep(120)
        return rc

    for r in cfg["workers"][worker]:
        for sector in cfg["roots"]:
            block(r,sector)
        data = point_result(r)
        for extra_roots in (2,4):
            for sector in data["review_or_expand"]:
                block(r,sector,cfg["roots"][sector][1]+extra_roots)
            data = point_result(r)
        if data["unresolved_terms"]:
            print(time.ctime(),"Review required",r,data["unresolved_terms"],flush=True)
    failed = [f"{r} {s}" for r,s in pending if not (root/point_name(r)/(s+".json")).exists()]
    if failed: raise SystemExit(f"Incomplete blocks: {failed}")


if __name__=="__main__":
    with (root/".queue.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(sys.argv[1])
