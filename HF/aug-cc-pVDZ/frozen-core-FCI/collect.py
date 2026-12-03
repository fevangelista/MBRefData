"""Collect completed Spark FCI block records and their logs into a dedicated checkout."""
import json
from pathlib import Path
import subprocess
import time

root=Path(__file__).resolve().parent
repo=root.parents[2]
remote="spark-6ad0:MBRefData-runs/HF/aug-cc-pVDZ/frozen-core-FCI/"
def cycle():
    files=subprocess.check_output(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=12","spark-6ad0",
        "cd "+remote.split(":",1)[1]+" && find R-* -type f -name '[13]-*.json'"],text=True).splitlines()
    paths=[]
    for f in files:
        p=Path(f)
        if len(p.parts)!=2 or not p.parts[0].startswith("R-") or p.name not in {
                f"{m}-{s}.json" for m in (1,3) for s in ("A1","B1","B2")}:
            raise ValueError(f)
        if not (root/p).exists() or not (root/p.with_suffix(".out")).exists():
            paths.extend([str(p.with_suffix(".out")),f])
    if paths:
        subprocess.run(["rsync","-a","--files-from=-",remote,str(root)+"/"],
                       input="\n".join(paths)+"\n",text=True,check=True)
    subprocess.run(["python3",str(root/"summarize.py")],check=True)
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True)
    git("add","--",str(root))
    if git("diff","--cached","--name-only").strip():
        git("commit","-m","Archive converged HF aug-cc-pVDZ FCI blocks")
    git("pull","--rebase","origin","main")
    if git("rev-list","--count","origin/main..HEAD").strip()!="0": git("push","origin","main")
    data=json.loads((root/"results.json").read_text())
    return data["completed_terms"]==data["requested_terms"]
if __name__=="__main__":
    while True:
        try:
            if cycle(): break
        except (OSError,subprocess.SubprocessError) as err:
            print(time.ctime(),err,flush=True)
        time.sleep(300)
