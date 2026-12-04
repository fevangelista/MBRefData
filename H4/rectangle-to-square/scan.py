"""Run each geometry in its own process and retain its complete solver output."""
import json
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
basis = sys.argv[1]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
for length in json.loads((root/"input.json").read_text())["long_side_angstrom"]:
    dest = root/basis/f"L-{length:.3f}"
    dest.mkdir(exist_ok=True)
    if (dest/"results.json").exists():
        continue
    with (dest/"run.out").open("w") as out:
        print(basis, length, flush=True)
        subprocess.run([sys.executable,"-u",str(root/"run.py"),basis,str(length)],
                       env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
