import json
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(next(p/"tools" for p in root.parents if (p/"tools/forte2_check.py").exists())))
from forte2_check import check
basis=sys.argv[1]
folder=root/basis
points=[]
for r in json.loads((root/"input.json").read_text())["long_side_angstrom"]:
    dest=folder/f"L-{r:.3f}"
    row=json.loads((dest/"results.json").read_text())
    checks=check(dest,"D2H",4,row["states"],occupations={"ag":2,"b2u":2})
    err=max(abs(s["energy_difference_Eh"]) for s in checks)
    print(basis,r,err,flush=True)
    points.append(dict(file=f"{dest.name}/results.json",**{k:row[k] for k in ("long_side_angstrom","short_side_angstrom","nuclear_repulsion_Eh","rhf_total_energy_Eh","states")},max_forte2_difference_Eh=err))
(folder/"results.json").write_text(json.dumps(dict(basis=basis,verification="Forte2 spin-adapted FCI",points=points),indent=2)+"\n")
