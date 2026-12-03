"""Compare zero-PT2 extrapolations to the completed C2 FCI calibration point."""
import json
from pathlib import Path
import numpy as np

from protocol import reference_energies

root=Path(__file__).resolve().parent
if any("qualified" in json.loads(p.read_text()) for p in root.glob("R-*/results.json")):
    raise SystemExit("The full campaign index is maintained by campaign.py.")
points=[]
for folder in sorted(root.glob("R-*")):
    records=sorted((json.loads(p.read_text()) for p in folder.glob("epsilon-*.json")),
                   key=lambda v:-v["epsilon"])
    if not records:
        continue
    states={}
    for term,ref in records[-1]["rank_comparisons"].items():
        rank=ref["FCI_rank"]-1
        recent=records[-5:]
        blocks=[rec["blocks"][ref["irrep"]] for rec in recent]
        energies=np.array([b["variational_Eh"][rank] for b in blocks])
        pt2=np.array([b["pt2_history"][-1]["correction_Eh"][rank] for b in blocks])
        state=dict(last_corrected_minus_FCI_Eh=ref["candidate_minus_FCI_Eh"])
        if len(recent)==5:
            def intercept(sl):
                return float(np.polynomial.polynomial.polyfit(pt2[sl],energies[sl],1)[0])
            estimate=intercept(slice(-4,None))
            spread=max(abs(estimate-intercept(sl)) for sl in [slice(-3,None),slice(None,-1)])
            screening=max(abs(b["pt2_history"][-1]["correction_Eh"][rank]-b["pt2_history"][-2]["correction_Eh"][rank])
                          if b["pt2_history"][-1]["threshold"] else 0. for b in blocks)
            state.update(extrapolated_Eh=estimate,extrapolated_minus_FCI_Eh=estimate-ref["FCI_Eh"],
                         estimated_uncertainty_Eh=4*(spread+screening))
        states[term]=state
    point=dict(distance_angstrom=records[0]["distance_angstrom"],status="calibration",
               selection_thresholds=[r["epsilon"] for r in records],rank_comparisons=states)
    point.update(reference_energies(point["distance_angstrom"]))
    (folder/"results.json").write_text(json.dumps(point,indent=2)+"\n")
    points.append(point)
(root/"results.json").write_text(json.dumps(dict(method="HBCI calibration",qualified_reference_energies=0,points=points),indent=2)+"\n")
