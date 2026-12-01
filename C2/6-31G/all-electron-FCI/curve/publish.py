"""Collect finished blocks and raw output into a dedicated MBRefData main checkout."""
import argparse
import fcntl
from pathlib import Path
import shutil
import subprocess
import time

from grid import cfg, root, point_name
from summarize import summarize

repo = root.parents[3]
rel = root.relative_to(repo)
ssh = ["ssh","-o","BatchMode=yes","-o","ConnectTimeout=10","-o","ServerAliveInterval=10","-o","ServerAliveCountMax=2"]


def git(*args):
    return subprocess.run(["git","-C",str(repo),*args],text=True,capture_output=True,check=True,timeout=180).stdout.strip()


def collect(host, local):
    remote = f"MBRefData-runs/{rel}"
    if host=="workstation":
        names = [str(p.relative_to(local)) for p in local.glob("R-*/*.json")]
    else:
        names = subprocess.check_output([*ssh,host,f"cd {remote} && ls R-*/*.json"],text=True,timeout=60).splitlines()
    assigned={point_name(r) for r in cfg["workers"][host]}
    paths=[]
    for name in names:
        p=Path(name)
        label=p.stem.split("-")[0]
        if len(p.parts)!=2 or p.parts[0] not in assigned or label not in cfg["roots"]: continue
        if not (root/p).exists() or not (root/p.with_suffix(".out")).exists():
            paths.extend([name,str(p.with_suffix(".out"))])
    if not paths: return
    if host=="workstation":
        for name in paths: shutil.copy2(local/name,root/name)
    else:
        subprocess.run(["rsync","-a","--files-from=-","-e"," ".join(ssh),f"{host}:{remote}/",str(root)+"/"],
                       input="\n".join(paths)+"\n",text=True,check=True,timeout=240)


def cycle(local):
    # Commit any verified files left by an interrupted previous collection.
    for worker in cfg["workers"]:
        try: collect(worker,local)
        except (OSError,subprocess.SubprocessError) as error: print(time.ctime(),worker,error,flush=True)
    count=summarize()
    git("add","--",str(rel),str(rel.parent/"results.json"))
    if git("diff","--cached","--name-only"):
        git("commit","-m",f"Archive C2 FCI blocks ({count}/{len(cfg['targets'])*len(cfg['distances_angstrom'])} assigned energies)")
    git("pull","--rebase","origin","main")
    if git("rev-list","--count","origin/main..HEAD")!="0": git("push","origin","HEAD:main")
    print(time.ctime(),count,"assigned energies published",flush=True)
    return count==4*len(cfg["distances_angstrom"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local",type=Path)
    parser.add_argument("--once",action="store_true")
    args=parser.parse_args()
    with (repo/".git/c2-publication.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        while True:
            try:
                if cycle(args.local.resolve()) or args.once: break
            except (OSError,ValueError,subprocess.SubprocessError) as error:
                print(time.ctime(),repr(error),getattr(error,"stderr",""),flush=True)
                if args.once: raise
            time.sleep(300)
