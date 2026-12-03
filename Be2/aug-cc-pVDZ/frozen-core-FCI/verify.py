"""Reconstruct the archived integrals and check the CAS(4,8) energies with PySCF."""
import json
from pathlib import Path

import numpy as np
from pyscf import fci

root=Path(__file__).resolve().parent
for file in sorted(root.glob("R-*/results.json")):
    data=json.loads(file.read_text())
    with np.load(file.with_name("hamiltonian.npz")) as archive:
        ids=archive["correlated_indices"].tolist()
        act=[ids.index(i) for i in archive["cas_indices"]]
        i,j=np.tril_indices(len(ids))
        p,q=np.tril_indices(len(i))
        sym=archive["orbital_irreps"]
        pair_sym=sym[i]^sym[j]
        keep=pair_sym[p]==pair_sym[q]
        p,q=p[keep],q[keep]
        pairs=np.zeros((len(i),len(i)))
        pairs[p,q]=pairs[q,p]=archive["eri_pair_values"]
        index=np.empty((len(ids),len(ids)),int)
        index[i,j]=index[j,i]=np.arange(len(i))
        cas_pairs=index[np.ix_(act,act)]
        eri=pairs[cas_pairs[:,:,None,None],cas_pairs[None,None,:,:]]
        energy,_=fci.direct_spin0.kernel(archive["h"][np.ix_(act,act)],eri,8,(2,2),
                                         ecore=float(archive["scalar_Eh"]),tol=1e-13)
        error=energy-data["casscf_total_energy_Eh"]
        print(file.parent.name,f"{error:.3e}",flush=True)
        assert abs(error)<1e-8
        if data["distance_angstrom"] == 2.60:
            for term in data["terms"]:
                singlet=term["multiplicity"]==1
                solver=(fci.direct_spin0_symm if singlet else fci.direct_spin1_symm).FCI()
                solver.orbsym=sym
                solver.wfnsym=("Ag","B1g","B2g","B3g","Au","B1u","B2u","B3u").index(term["irrep"])
                nelec=(2,2) if singlet else (3,1)
                energy,vec=solver.kernel(archive["h"],pairs,len(ids),nelec,
                                         ecore=float(archive["scalar_Eh"]),tol=1e-13,max_cycle=200)
                spin=solver.spin_square(vec,len(ids),nelec)[0]
                error=energy-term["total_energy_Eh"]
                print(file.parent.name,term["multiplicity"],term["term"],f"FCI {error:.3e} Eh, S² {spin:.8f}",flush=True)
                assert solver.converged and abs(error)<1e-8 and abs(spin-(0 if singlet else 2))<1e-7
