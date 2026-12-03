"""Independently rediagonalize the CAS(8,5) block of each archived Hamiltonian."""
import json
from pathlib import Path
import numpy as np
from pyscf import fci

root=Path(__file__).resolve().parent
for r in json.loads((root/"input.json").read_text())["distances_angstrom"]:
    p=root/f"R-{r:.2f}"
    meta=json.loads((p/"hamiltonian.json").read_text())
    with np.load(p/"hamiltonian.npz") as a:
        orb=a["orbital_irreps"]
        act=[a["correlated_indices"].tolist().index(k) for k in a["cas_indices"]]
        i,j=np.tril_indices(len(orb))
        x,y=np.tril_indices(len(i))
        sym=orb[i]^orb[j]
        keep=sym[x]==sym[y]
        x,y=x[keep],y[keep]
        pair=np.zeros((len(i),len(i)))
        pair[x,y]=pair[y,x]=a["eri_pair_values"]
        idx=np.zeros((len(orb),len(orb)),int)
        idx[i,j]=idx[j,i]=np.arange(len(i))
        ids=idx[np.ix_(act,act)]
        e,_=fci.direct_spin0.kernel(a["h"][np.ix_(act,act)],pair[ids[:,:,None,None],ids[None,None,:,:]],5,(4,4),ecore=float(a["scalar_Eh"]),tol=1e-13)
    err=e-meta["casscf_total_energy_Eh"]
    print(f"{r:.2f} {err:.4e}",flush=True)
    assert abs(err)<1e-8
