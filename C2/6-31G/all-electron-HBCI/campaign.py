"""Workstation coordinator for C2 HBCI calibration, independent checks, and the grid."""
import concurrent.futures
import fcntl
import json
from pathlib import Path
import shlex
import subprocess
import time

from protocol import reference_energies, cfg, evaluate, fci, name, revision, root

hosts=("spark-66ea","spark-6ad0")
remote="MBRefData-runs/C2/6-31G/all-electron-HBCI"
repo=root.parents[2]
ssh=["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15","-o","ServerAliveInterval=15","-o","ServerAliveCountMax=3"]
lockdir=repo/".git"
pilot_hosts={0.0000625:hosts[0],0.00003125:hosts[1],0.000015625:hosts[0],0.0000078125:hosts[1]}

def write(path,data):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    tmp.replace(path)

def call(cmd):
    return subprocess.run(cmd,check=True,capture_output=True,text=True).stdout

def transfer(cmd):
    for attempt in range(6):
        try:
            return call(cmd)
        except subprocess.CalledProcessError:
            if attempt==5: raise
            time.sleep(15)

def observe(host,r,eps):
    point=name(r)
    folder=root/point
    folder.mkdir(exist_ok=True)
    label=f"epsilon-{eps:.12g}"
    file=folder/(label+".json")
    if file.exists(): return
    loc=f"{remote}/{point}"
    dest=f"{point}/{label}"
    cmd=(f"mkdir -p {point}; flock -n {dest}.lock sh -c "+shlex.quote(
         f"test -s {dest}.json || OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 "
         f"~/miniconda3/envs/forte2/bin/python -u pilot.py {r} {eps:.12g} > {dest}.out 2>&1"))
    while True:
        # Adopt a running post-build pilot or resume a threshold after a disconnect.
        probe=f"cd ~/{remote} && if test -s {dest}.json; then echo done; elif pgrep -af '^/.*python -u pilot[.]py ' | awk -v r={r} -v e={eps:.12g} '$5+0==r && $6+0==e {{found=1}} END {{exit !found}}'; then echo active; else echo idle; fi"
        state=transfer([*ssh,host,probe]).strip()
        if state=="done": break
        if state=="idle":
            # Shell stays under flock for the full calculation. A real solver failure
            # is surfaced with the raw log; network failures can be reattached.
            try:
                call([*ssh,host,f"cd ~/{remote} && {cmd}"])
            except subprocess.CalledProcessError as exc:
                if exc.returncode !=255:
                    transfer(["rsync","-a",f"{host}:{loc}/{label}.out",str(folder)+"/"])
                    raise RuntimeError(f"{host} {r} {eps}: see {folder}/{label}.out") from exc
        else:
            time.sleep(45)
    for ext in ("out","json"):
        transfer(["rsync","-a",f"{host}:{loc}/{label}.{ext}",str(folder)+"/"])
    row=json.loads(file.read_text())
    assert row["forte2_revision"]==revision and abs(row["epsilon"]/eps-1)<1e-10
    print(host,r,eps,"measurement verified",flush=True)

def publish():
    with (lockdir/"c2-hbci-publish.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        points=[]
        for r in cfg["distances_angstrom"]:
            file=root/name(r)/"results.json"
            if file.exists():
                d=json.loads(file.read_text())
                points.append(dict(distance_angstrom=r,**reference_energies(r),qualified=d.get("qualified",False),file=f"{name(r)}/results.json"))
        write(root/"results.json",dict(method="HBCI + deterministic EN-PT2, zero-PT2 extrapolation",
              qualified_reference_energies=4*sum(p["qualified"] for p in points),requested_energies=172,points=points))
        # Stage only completed files, including the matching raw logs.
        files=[root/"results.json"]
        for file in root.glob("R-*/*.json"):
            files.append(file)
            if file.with_suffix(".out").exists(): files.append(file.with_suffix(".out"))
            readme=file.parent/"README.md"
            if readme.exists(): files.append(readme)
        def git(*args): return call(["git","-C",str(repo),*args])
        git("add","--",*[str(p) for p in set(files)])
        if git("diff","--cached","--name-only","--",str(root)).strip():
            git("commit","--only","-m","Archive verified C2 HBCI measurements and reference status",
                "--",*[str(p) for p in set(files)])
        transfer(["git","-C",str(repo),"pull","--rebase","origin","main"])
        transfer(["git","-C",str(repo),"push","origin","main"])

def refine(host,r,start,floor):
    eps=start
    folder=root/name(r)
    folder.mkdir(exist_ok=True)
    (folder/"README.md").write_text(f"# C₂ HBCI at {r:g} Å\n\n[Term energies and qualification](results.json) · [Hamiltonian and coordinates](../../all-electron-FCI/curve/{name(r)}/) · [Method](../README.md)\n")
    while True:
        observe(host,r,eps)
        result=evaluate(r,floor)
        if result:
            write(folder/"results.json",result)
        elif not (folder/"results.json").exists():
            write(folder/"results.json",dict(distance_angstrom=r,**reference_energies(r),qualified=False,status="refining"))
        publish()
        if result and result["qualified"]:
            return result["epsilon"]
        eps/=2

def run():
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        tasks=[pool.submit(observe,h,1.25,e) for e,h in pilot_hosts.items()]
        for task in concurrent.futures.as_completed(tasks): task.result()
        floor=refine(hosts[0],1.25,min(pilot_hosts)/2,1.0)
        print("Calibration passed",floor,flush=True)
        # Each host runs one geometry at a time once calibration is complete.
        def queue(host,distances):
            return [refine(host,r,16*floor,floor) for r in distances]
        checks=[pool.submit(queue,hosts[0],[1.20,1.40]),pool.submit(queue,hosts[1],[1.30])]
        limits=[eps for task in checks for eps in task.result()]
        print("All four FCI geometries passed",limits,flush=True)
        pending=[r for r in cfg["distances_angstrom"] if r not in (1.2,1.25,1.3,1.4)]
        production=[pool.submit(queue,h,pending[i::2]) for i,h in enumerate(hosts)]
        for task in production: task.result()

if __name__=="__main__":
    with (lockdir/"c2-hbci-campaign.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run()
