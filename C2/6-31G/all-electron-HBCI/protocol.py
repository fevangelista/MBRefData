"""Compute term-resolved zero-PT2 estimates and apply the calibrated stopping rule."""
import json
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
fci = root.parent / "all-electron-FCI/curve"
cfg = json.loads((fci/"input.json").read_text())
terms = dict(zip(("X","Pi","Delta","Bprime"),cfg["targets"]))
revision = "69ed51cef0ec4a3c4dac3bc70500d681bb25beb3"
target = 1e-6

def name(r):
    return "R-" + (f"{r:.2f}" if round(r,2)==r else f"{r:.3f}")

def evaluate(r, floor):
    folder = root/name(r)
    ref = json.loads((fci/name(r)/"results.json").read_text())["states"]
    sha = json.loads((fci/name(r)/"hamiltonian.json").read_text())["sha256"]
    rows = sorted((json.loads(p.read_text()) for p in folder.glob("epsilon-*.json")),
                  key=lambda x:-x["epsilon"])
    for row in rows:
        assert row["distance_angstrom"]==r and row["hamiltonian_sha256"]==sha
    rows=rows[-5:]
    if len(rows)<5 or "assigned" not in rows[-1]:
        return None
    if any(row["forte2_revision"]!=revision for row in rows):
        return None
    for row in rows:
        if "assigned" in row:
            continue
        if r != 1.25:
            return None
        # The first two rebuilt pilot measurements predate the angular diagnostic.
        # They can be used only on the calibration geometry with its exact ranks.
        row["assigned"]={}
        for t,label in terms.items():
            exact=ref[label]
            row["assigned"][t]=dict(irrep=exact["irrep"],index=exact["rank"]-1)
            if "partner" in exact:
                partner=exact["partner"]
                row["assigned"][t+"_partner"]=dict(irrep=partner["irrep"],index=partner["rank"]-1)
    if any(abs(a["epsilon"]/b["epsilon"]-2)>1e-8 for a,b in zip(rows,rows[1:])):
        return None
    states={}
    for term in (*terms,"Pi_partner","Delta_partner"):
        if any(term not in row["assigned"] for row in rows):
            return None
        e,p,screen=[],[],[]
        for row in rows:
            location=row["assigned"][term]
            i=location["index"]
            block=row["blocks"][location["irrep"]]
            hist=block["pt2_history"]
            e.append(block["variational_Eh"][i])
            p.append(hist[-1]["correction_Eh"][i])
            screen.append(abs(p[-1]-hist[-2]["correction_Eh"][i]) if hist[-1]["threshold"] else 0.)
        def intercept(sl):
            if np.ptp(p[sl])<1e-14:
                return e[sl][-1]+p[sl][-1]
            return float(np.polynomial.polynomial.polyfit(p[sl],e[sl],1)[0])
        fit=intercept(slice(-4,None))
        spread=max(abs(fit-intercept(sl)) for sl in (slice(-3,None),slice(None,-1)))
        states[term]=dict(total_energy_Eh=fit,estimated_uncertainty_Eh=4*(spread+max(screen)),
                          corrected_Eh=e[-1]+p[-1],irrep=location["irrep"],rank=i+1)
    for term in ("Pi","Delta"):
        partner=states.pop(term+"_partner")
        states[term]["partner_splitting_Eh"]=abs(partner["total_energy_Eh"]-states[term]["total_energy_Eh"])
    intrinsic=rows[-1]["epsilon"]<=floor and all(s["estimated_uncertainty_Eh"]<target and
              s.get("partner_splitting_Eh",0)<target for s in states.values())
    for term,s in states.items():
        if terms[term] in ref:
            s["minus_FCI_Eh"]=s["total_energy_Eh"]-ref[terms[term]]["total_energy_Eh"]
            s["corrected_minus_FCI_Eh"]=s["corrected_Eh"]-ref[terms[term]]["total_energy_Eh"]
    passed=intrinsic and all(max(abs(s.get("minus_FCI_Eh",0)),abs(s.get("corrected_minus_FCI_Eh",0)))<target for s in states.values())
    return dict(distance_angstrom=r,qualified=passed,eligible_before_FCI_check=intrinsic,
                epsilon=rows[-1]["epsilon"],thresholds=[row["epsilon"] for row in rows],
                states={terms[t]:s for t,s in states.items()})
