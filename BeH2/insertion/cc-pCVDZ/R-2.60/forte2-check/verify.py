import json
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(next(p/"tools" for p in root.parents if (p/"tools/forte2_check.py").exists())))
from forte2_check import check
rows=check(root.parent,"C2V",6,json.loads((root.parent/"results.json").read_text())["states"])
(root/"results.json").write_text(json.dumps(dict(R_bohr=2.6,verification="Forte2 spin-adapted FCI",states=rows),indent=2)+"\n")
print(rows)
