"""Run missing points, add 0.05 Å samples bracketing coarse minima, and index results."""
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
os.chdir(root)
def read(p):
    return json.loads(Path(p).read_text())
def save(p,d):
    tmp=p.with_suffix(".tmp")
    tmp.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    tmp.replace(p)
def run(r):
    p=Path(f"R-{r:.2f}")
    p.mkdir(exist_ok=True)
    if not (p/"results.json").exists() or "forte2_library_sha256" not in read(p/"results.json"):
        with (p/"run.out").open("w") as out:
            subprocess.run([sys.executable,"-u","run.py",str(r)],stdout=out,stderr=subprocess.STDOUT,check=True)
    d=read(p/"results.json")
    assert d["distance_angstrom"]==r and len(d["terms"])==4
    assert hashlib.sha256((p/"hamiltonian.npz").read_bytes()).hexdigest()==d["hamiltonian_sha256"]
    return dict(file=str(p/"results.json"),**{k:d[k] for k in ("distance_angstrom","casscf_total_energy_Eh","nuclear_repulsion_Eh","rhf_total_energy_Eh","terms")})
cfg=read("input.json")
grid=cfg["coarse_distances_angstrom"]
with concurrent.futures.ThreadPoolExecutor(max_workers=int(os.environ.get("BE2_WORKERS","1"))) as pool:
    coarse=list(pool.map(run,grid))
    refine=set()
    for i in range(4):
        e=[d["terms"][i]["total_energy_Eh"] for d in coarse]
        for j in range(1,len(grid)-1):
            if e[j]<min(e[j-1],e[j+1]):
                refine.update(n/100 for n in range(round(100*grid[j-1]),round(100*grid[j+1])+1,5))
        # Increase resolution at a scan boundary if it is a one-sided minimum.
        for j,k in ((0,1),(-1,-2)):
            if e[j]<e[k]:
                left,right=sorted((grid[j],grid[k]))
                refine.update(n/100 for n in range(round(100*left),round(100*right)+1,5))
    cfg["refined_distances_angstrom"]=sorted(refine-set(grid))
    save(Path("input.json"),cfg)
    points=sorted(coarse+list(pool.map(run,cfg["refined_distances_angstrom"])),key=lambda d:d["distance_angstrom"])
minima=[]
for i,(mult,term,_) in enumerate(cfg["terms"]):
    energies=[p["terms"][i]["total_energy_Eh"] for p in points]
    for j in range(1,len(points)-1):
        if energies[j]<min(energies[j-1],energies[j+1]):
            minima.append(dict(multiplicity=mult,term=term,distance_angstrom=points[j]["distance_angstrom"],
                               total_energy_Eh=energies[j],lowest_sampled=energies[j]==min(energies)))
save(Path("results.json"),dict(method="frozen-core FCI",sampled_minima=minima,points=points))
