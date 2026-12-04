import json
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(next(p/"tools" for p in root.parents if (p/"tools/forte2_check.py").exists())))
from forte2_check import check
for r in (.95,3.25,4.):
    folder=root/f"R-{r:g}"
    row=json.loads((folder/"results.json").read_text())
    print(r,check(folder,"C2V",10,row["terms"],occupations={"a1":6,"b1":2,"b2":2}),flush=True)
