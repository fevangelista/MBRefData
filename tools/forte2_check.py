"""Rediagonalize archived Forte2 integrals with spin-adapted full configuration interaction."""
from collections import defaultdict
import json
from pathlib import Path
from types import SimpleNamespace

import forte2
import numpy as np
from forte2.base_classes import CIParams, DavidsonLiuParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.symmetry.sym_utils import COTTON_LABELS

def integrals(folder):
    with np.load(folder/"hamiltonian.npz") as a:
        orb=a["orbital_irreps"]
        if "V" in a:
            return a["h"],a["V"],float(a["scalar_Eh"]),orb,None
        i,j=np.tril_indices(len(orb))
        x,y=np.tril_indices(len(i))
        sym=orb[i]^orb[j]
        keep=sym[x]==sym[y]
        pair=np.zeros((len(i),len(i)))
        pair[x[keep],y[keep]]=pair[y[keep],x[keep]]=a["eri_pair_values"]
        index=np.empty((len(orb),len(orb)),int)
        index[i,j]=index[j,i]=np.arange(len(i))
        v=pair[index[:,:,None,None],index[None,None,:,:]].transpose(0,2,1,3)
        active=[a["correlated_indices"].tolist().index(k) for k in a["cas_indices"]]
        return a["h"],v,float(a["scalar_Eh"]),orb,active

def check(folder,group,nel,states,cas=False):
    h,v,scalar,orb,active=integrals(folder)
    if cas:
        h=h[np.ix_(active,active)]
        v=v[np.ix_(active,active,active,active)]
        orb=orb[active]
    n=len(orb)
    ints=SimpleNamespace(E=scalar,H=np.ascontiguousarray(h),V=np.ascontiguousarray(v),system=SimpleNamespace(point_group=group))
    blocks=defaultdict(list)
    for state in states:
        blocks[state["multiplicity"],state["irrep"].lower()].append(state)
    checks=[]
    for (m,label),rows in blocks.items():
        def rank(row): return row.get("root",row.get("irrep_root",1))
        algorithm="exact" if cas or n<=8 else "hz"
        solver=_CISingleStateSolver(mo_space=forte2.MOSpace(nmo=n,active_orbitals=list(range(n))),
            state=forte2.State(nel=nel,multiplicity=m,ms=(m-1)/2,symmetry=COTTON_LABELS[group][label],symmetry_label=label),
            ints=ints,nroot=max(map(rank,rows)),active_orbsym=[orb.tolist()],ci_params=CIParams(ci_algorithm=algorithm),
            davidson_liu_params=DavidsonLiuParams(e_tol=1e-11,r_tol=3e-9,maxiter=300,basis_per_root=16,collapse_per_root=4),
            die_if_not_converged=True)
        solver.run()
        assert algorithm=="exact" or solver.eigensolver.converged
        for state in rows:
            i=rank(state)-1
            err=float(solver.evals[i]-state["total_energy_Eh"])
            row=dict(multiplicity=m,irrep=label,root=i+1,energy_difference_Eh=err)
            assert abs(err)<1e-8,(folder,row)
            if "natural_occupations" in state:
                occ=np.linalg.eigvalsh(solver.make_rdm(i,order=1,spin_type="sf"))[::-1]
                row["max_occupation_difference"]=float(max(abs(occ-state["natural_occupations"])))
                assert row["max_occupation_difference"]<1e-5
            checks.append(row)
    return checks
