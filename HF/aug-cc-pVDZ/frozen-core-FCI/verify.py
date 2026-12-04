import json
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(next(p/"tools" for p in root.parents if (p/"tools/forte2_check.py").exists())))
from forte2_check import check
for r in json.loads((root/"input.json").read_text()).get("distances_angstrom",[] ) or sorted(float(p.name[2:]) for p in root.glob("R-*")):
    folder=root/f"R-{r:.2f}"
    row=json.loads((folder/"results.json").read_text())
    state=dict(multiplicity=1,irrep="a1",total_energy_Eh=row["casscf_total_energy_Eh"])
    print(folder.name,check(folder,"C2V",8,[state],cas=True),flush=True)
