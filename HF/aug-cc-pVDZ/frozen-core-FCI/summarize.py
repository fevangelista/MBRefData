"""Rebuild reference indexes from archived Hamiltonians and converged FCI blocks."""
import hashlib
import json
from pathlib import Path

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
def save(p,obj):
    tmp=p.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    tmp.replace(p)
points=[]
for r in cfg["distances_angstrom"]:
    p=root/f"R-{r:.2f}"
    meta=json.loads((p/"hamiltonian.json").read_text())
    digest=hashlib.sha256((p/"hamiltonian.npz").read_bytes()).hexdigest()
    assert digest==meta["hamiltonian_sha256"]
    def block(mult,irrep):
        f=p/f"{mult}-{irrep}.json"
        if not f.exists(): return None
        row=json.loads(f.read_text())
        assert row["distance_angstrom"]==r and row["hamiltonian_sha256"]==digest
        assert (row["multiplicity"],row["irrep"])==(mult,irrep) and row["residual_norm_Eh"]<1e-8
        return row
    states=[]
    for mult,term,irrep in cfg["terms"]:
        state=block(mult,irrep)
        if not state: continue
        if term=="Pi":
            other=block(mult,"B2")
            if not other or abs(other["total_energy_Eh"]-state["total_energy_Eh"])>=1e-8: continue
            state["partner"]=other
        states.append(dict(term=term,**state))
    row=dict(distance_angstrom=r,nuclear_repulsion_Eh=meta["nuclear_repulsion_Eh"],
             rhf_total_energy_Eh=meta["rhf_total_energy_Eh"],casscf_total_energy_Eh=meta["casscf_total_energy_Eh"],
             frozen_core_scalar_Eh=meta["frozen_core_scalar_Eh"],terms=states)
    save(p/"results.json",row)
    (p/"README.md").write_text(f"# HF at {r:.2f} Å\n\n[Results](results.json) · [Orbital reference and provenance](hamiltonian.json) · [Preparation output](prepare.out) · [Protocol](../README.md)\n")
    points.append(dict(file=f"{p.name}/results.json",**row))
save(root/"results.json",dict(method="frozen-core FCI",requested_terms=len(cfg["terms"])*len(points),
     completed_terms=sum(len(p["terms"]) for p in points),points=points))
