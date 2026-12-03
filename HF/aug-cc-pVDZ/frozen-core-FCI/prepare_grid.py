"""Prepare missing reference Hamiltonians, retaining per-point solver logs."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
def run(r):
    p=root/f"R-{r:.2f}"
    p.mkdir(exist_ok=True)
    if not (p/"hamiltonian.json").exists():
        with (p/"prepare.out").open("w") as out:
            subprocess.run([sys.executable,"-u",str(root/"prepare.py"),str(r)],stdout=out,stderr=subprocess.STDOUT,check=True)
if __name__=="__main__":
    cfg=json.loads((root/"input.json").read_text())
    with ThreadPoolExecutor(max_workers=int(os.environ.get("HF_WORKERS","1"))) as pool:
        list(pool.map(run,[cfg["pilot_distance_angstrom"]]+[r for r in cfg["distances_angstrom"] if r!=cfg["pilot_distance_angstrom"]]))
