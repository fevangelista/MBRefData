"""Validate each light-species HBCI curve and its atomic limit with Forte2 FCI."""
import json
from pathlib import Path
import sys
import forte2
import numpy as np
from forte2.base_classes import CIParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.symmetry.sym_utils import COTTON_LABELS
from types import SimpleNamespace
from fit import fit

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
def exact(folder,ref):
    n=ref["spatial_orbitals"]
    if ref["electrons"]<=1:
        import os
        from scipy.linalg import eigh
        os.chdir(root)
        sys1=forte2.System(xyz=ref["geometry_angstrom"][0][0]+" 0 0 0",unit="angstrom",basis_set="basis.json")
        return float(ref["electrons"]*eigh(sys1.ints_hcore(),sys1.ints_overlap(),eigvals_only=True)[0])
    with np.load(folder/"hamiltonian.npz") as a:
        orb=a["orb"].tolist()
        ints=SimpleNamespace(E=ref["nuclear_repulsion_Eh"],H=a["h"],V=np.ascontiguousarray(a["V"]),system=SimpleNamespace(point_group="D2H"))
    m=ref["multiplicity"];sym=ref["irrep"]
    ci=_CISingleStateSolver(mo_space=forte2.MOSpace(nmo=n,active_orbitals=list(range(n))),
        state=forte2.State(nel=ref["electrons"],multiplicity=m,ms=(m-1)/2,symmetry=COTTON_LABELS["D2H"][sym.lower()],symmetry_label=sym),
        ints=ints,nroot=1,active_orbsym=[orb],ci_params=CIParams(ci_algorithm="exact"),die_if_not_converged=True)
    ci.run()
    return float(ci.evals[0])
for name in sys.argv[1:] or ("H2","He2+"):
    spec=cfg["molecules"][name]
    row=json.loads((root/name/"results.json").read_text());values=[];errors=[]
    for r in row["grid_angstrom"]:
        folder=root/name/f"R-{r:.3f}"
        ref=json.loads((folder/"results.json").read_text())
        e=exact(folder,ref);values.append(dict(r_angstrom=r,total_energy_Eh=e))
        errors.append(abs(e-ref["total_energy_Eh"]))
    atoms=[]
    for a in spec["fragments"]:
        folder=root/"atoms"/a
        atoms.append(exact(folder,json.loads((folder/"results.json").read_text())))
    fitted=fit(values,sum(atoms),[cfg["isotope_mass_u"][a] for a in spec["atoms"]])
    delta={k:v-row["properties"][k] for k,v in fitted.items()}
    assert max(errors)<1e-9 and abs(delta["omega_exe_cm1"])<0.001
    (root/name/"fci-check.json").write_text(json.dumps(dict(engine="Forte2",method="FCI",species=name,
        max_abs_molecular_energy_difference_Eh=max(errors),FCI_minus_HBCI=delta),indent=2)+"\n")
