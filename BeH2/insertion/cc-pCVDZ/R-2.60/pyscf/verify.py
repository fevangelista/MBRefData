import json
import sys
from pathlib import Path
import numpy as np
from pyscf import fci,lib

folder=Path(sys.argv[1])
row=json.loads((folder/"results.json").read_text())
with np.load(folder/"hamiltonian.npz") as a:
    h=a["h"]
    eri=np.ascontiguousarray(a["V"].transpose(0,2,1,3))
    irreps=a["orbital_irreps"]
    scalar=float(a["scalar_Eh"])
for m, electrons in [(1,(3,3)),(3,(4,2))]:
    solver=fci.direct_spin0_symm.FCISolver() if m==1 else fci.direct_spin1_symm.FCISolver()
    solver.orbsym=irreps
    solver.wfnsym=0
    solver.nroots=4
    solver.max_cycle=200
    solver.conv_tol=5e-12
    solver.max_memory=3000
    if m==3: solver=fci.addons.fix_spin_(solver,shift=0.5,ss=2)
    e,vs=solver.kernel(h,eri,len(h),electrons,ecore=scalar)
    assert np.all(solver.converged)
    for i,v in enumerate(vs):
        state=[s for s in row["states"] if s["multiplicity"]==m][i]
        occ=np.linalg.eigvalsh(solver.make_rdm1(v,len(h),electrons))[::-1]
        print(m,i+1,float(e[i]-state["total_energy_Eh"]),float(np.max(abs(occ-state["natural_occupations"]))),flush=True)
