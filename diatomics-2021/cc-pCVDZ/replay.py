"""Repeat exactly the archived coordinate/threshold requests on native Forte2 inputs."""
import json
from pathlib import Path
import sys
from campaign import point,root

manifest=Path(sys.argv[1])
rank,workers=map(int,sys.argv[2:4])
tasks=sorted({line.strip().removeprefix("./") for line in manifest.read_text().splitlines() if line.strip()})
for name in tasks[rank::workers]:
    p=Path(name)
    if p.parts[0]=="atoms":
        species=p.parts[1]
        r=0
    else:
        species=p.parts[0]
        r=float(p.parts[1][2:])
    eps=float(p.stem.split("-",1)[1])
    saved=root/p
    if saved.exists():
        assert json.loads(saved.read_text())["orbital_engine"]=="Forte2"
        continue
    point(species,r,eps)
    print(species,r,eps,flush=True)
