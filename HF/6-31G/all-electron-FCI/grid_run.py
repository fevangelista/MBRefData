"""Run missing geometries and rebuild the index after verifying all points."""
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
os.chdir(root)
cfg = json.loads(Path("input.json").read_text())
def run(r):
    p=Path(f"R-{r:.3f}".rstrip("0").rstrip("."))
    p.mkdir(exist_ok=True)
    if not (p/"results.json").exists():
        with (p/"run.out").open("w") as out:
            subprocess.run([sys.executable,"-u","run.py",str(r)],stdout=out,stderr=subprocess.STDOUT,check=True)
    data=json.loads((p/"results.json").read_text())
    assert data["distance_angstrom"]==r and len(data["terms"])==4
    assert hashlib.sha256((p/"hamiltonian.npz").read_bytes()).hexdigest()==data["hamiltonian_sha256"]
    return dict(distance_angstrom=r,nuclear_repulsion_Eh=data["nuclear_repulsion_Eh"],
                rhf_total_energy_Eh=data["rhf_total_energy_Eh"],terms=data["terms"],file=str(p/"results.json"))
with concurrent.futures.ThreadPoolExecutor(max_workers=int(os.environ.get("HF_WORKERS","1"))) as pool:
    points=list(pool.map(run,cfg["distances_angstrom"]))
Path("results.json").write_text(json.dumps(dict(method="spin-adapted FCI",points=points),indent=2)+"\n")
