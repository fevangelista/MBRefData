"""Diagonalize one full spin-adapted C2v block of the archived HF Hamiltonian."""
from itertools import combinations
import hashlib
import json
from pathlib import Path
import socket
import subprocess
import sys
import time
from types import SimpleNamespace

import forte2
import numpy as np
from forte2.base_classes import CIParams, DavidsonLiuParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.helpers import logger

root=Path(__file__).resolve().parent
r,mult,label=float(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
assert mult in (1,3) and label in ("A1","B1","B2")
p=root/f"R-{r:.2f}"
digest=hashlib.sha256((p/"hamiltonian.npz").read_bytes()).hexdigest()
assert json.loads((p/"hamiltonian.json").read_text())["hamiltonian_sha256"]==digest
with np.load(p/"hamiltonian.npz") as a:
    orb=a["orbital_irreps"]
    active=[a["correlated_indices"].tolist().index(i) for i in a["cas_indices"]]
    i,j=np.tril_indices(len(orb))
    x,y=np.tril_indices(len(i))
    sym=orb[i]^orb[j]
    keep=sym[x]==sym[y]
    x,y=x[keep],y[keep]
    pair=np.zeros((len(i),len(i)))
    pair[x,y]=pair[y,x]=a["eri_pair_values"]
    idx=np.empty((len(orb),len(orb)),int)
    idx[i,j]=idx[j,i]=np.arange(len(i))
    V=np.ascontiguousarray(pair[idx[:,:,None,None],idx[None,None,:,:]].transpose(0,2,1,3))
    ints=SimpleNamespace(E=float(a["scalar_Eh"]),H=a["h"],V=V,system=SimpleNamespace(point_group="C2V"))
solver=_CISingleStateSolver(mo_space=forte2.MOSpace(nmo=len(orb),active_orbitals=list(range(len(orb)))),
    state=forte2.State(nel=8,multiplicity=mult,ms=(mult-1)//2,symmetry=("A1","A2","B1","B2").index(label),symmetry_label=label),
    ints=ints,nroot=1,active_orbsym=[orb.tolist()],ci_params=CIParams(ci_algorithm="hz",ci_builder_memory=1024),
    davidson_liu_params=DavidsonLiuParams(e_tol=1e-10,r_tol=3e-9,maxiter=250,basis_per_root=6,collapse_per_root=2),
    die_if_not_converged=True,log_level=logger.VERBOSITY_INFO1)
start=time.monotonic()
solver.run()
vec=np.ascontiguousarray(solver.evecs[:,:1])
sigma=np.empty_like(vec)
solver._make_sigma_builder()(vec,sigma)
e=float(solver.evals[0])
res=float(np.linalg.norm(sigma-e*vec))
assert solver.eigensolver.converged and res<1e-8
# CAS determinant classes with a complete transverse pi shell (or just one
# open pi spin shell) provide a symmetry witness in each requested block.
pi={i for i in active if orb[i] in (2,3)}
assert len(pi)==2
weight=0.
for aa in combinations(active,4+(mult-1)//2):
    for bb in combinations(active,4-(mult-1)//2):
        counts=[len(pi.intersection(occ)) for occ in (aa,bb)]
        single=sum(k==1 for k in counts)
        if single!=(0 if label=="A1" else 1): continue
        sym=0
        for i in aa+bb: sym^=int(orb[i])
        if sym!=solver.state.symmetry: continue
        det=forte2.lib.det.Determinant.zero()
        for i in aa: det.set_na(i,True)
        for i in bb: det.set_nb(i,True)
        weight+=float(solver.b_det[solver.ci_strings.determinant_index(det)]**2)
assert weight>1e-8,(r,mult,label,weight)
data=dict(cas_symmetry_witness_weight=weight,distance_angstrom=r,multiplicity=mult,irrep=label,total_energy_Eh=e,residual_norm_Eh=res,
          elapsed_seconds=time.monotonic()-start,hamiltonian_sha256=digest,host=socket.gethostname(),
          forte2_revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip())
(p/f"{mult}-{label}.json").write_text(json.dumps(data,indent=2)+"\n")
