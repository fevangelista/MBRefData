"""Run missing single-root FCI blocks sequentially, giving priority to the pilot geometry."""
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import time

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
pilot=cfg["pilot_distance_angstrom"]
def run():
    order=list(dict.fromkeys([pilot,1.50,4.50,*cfg["distances_angstrom"]]))
    for r in order:
        p=root/f"R-{r:.2f}"
        for m in sorted({term[0] for term in cfg["terms"]}):
            for irrep in ("A1","B1","B2"):
                stem=p/f"{m}-{irrep}"
                result=p/(stem.name+".json")
                if result.exists(): continue
                with (p/(stem.name+".out")).open("a") as out:
                    print(time.ctime(),r,m,irrep,flush=True)
                    subprocess.run([sys.executable,"-u",str(root/"solve.py"),str(r),str(m),irrep],
                                   stdout=out,stderr=subprocess.STDOUT,check=True)
        subprocess.run([sys.executable,str(root/"summarize.py")],check=True)
if __name__=="__main__":
    with (root/".grid.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run()
