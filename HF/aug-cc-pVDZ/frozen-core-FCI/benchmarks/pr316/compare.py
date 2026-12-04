"""Diagonalize one full spin-adapted C2v block of the archived HF Hamiltonian."""
import hashlib
import os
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

root=Path(os.environ.get("HF_DATASET", Path(__file__).resolve().parents[2]))
r,mult,label=0.95,1,"A1"
n=int(sys.argv[1])
mode=sys.argv[2]
tag=sys.argv[3]
assert mult in (1,3) and label in ("A1","B1","B2")
p=root/f"R-{r:.2f}"
digest=hashlib.sha256((p/"hamiltonian.npz").read_bytes()).hexdigest()
assert json.loads((p/"hamiltonian.json").read_text())["hamiltonian_sha256"]==digest
with np.load(p/"hamiltonian.npz") as a:
    orb=a["orbital_irreps"]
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
orb=orb[:n]
ints.H=np.ascontiguousarray(ints.H[:n,:n])
ints.V=np.ascontiguousarray(ints.V[:n,:n,:n,:n])
solver=_CISingleStateSolver(mo_space=forte2.MOSpace(nmo=len(orb),active_orbitals=list(range(len(orb)))),
    state=forte2.State(nel=8,multiplicity=mult,ms=(mult-1)//2,symmetry=("A1","A2","B1","B2").index(label),symmetry_label=label),
    ints=ints,nroot=1,active_orbsym=[orb.tolist()],ci_params=CIParams(ci_algorithm="hz",ci_builder_memory=1024),
    davidson_liu_params=DavidsonLiuParams(e_tol=1e-10,r_tol=3e-9,maxiter=250,basis_per_root=6,collapse_per_root=2),
    die_if_not_converged=True,log_level=logger.VERBOSITY_INFO1)

rev=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip()
assert rev.startswith({"base":"69ed51ce","pr":"a654c171"}[tag]),rev
out=Path.cwd()
report=dict(revision=rev,orbitals=n,mode=mode,host=socket.gethostname(),hamiltonian_sha256=digest)
if mode=="energy":
    start=time.monotonic()
    solver.run()
    vec=np.ascontiguousarray(solver.evecs[:,:1])
    sigma=np.empty_like(vec)
    solver._make_sigma_builder()(vec,sigma)
    energy=float(solver.evals[0])
    residual=float(np.linalg.norm(sigma-energy*vec))
    assert solver.eigensolver.converged and residual<1e-8
    report.update(seconds=time.monotonic()-start,energy=energy,residual=residual,determinants=solver.ndet)
else:
    solver.ci_strings=solver._make_ci_strings()
    builder=solver._make_sigma_builder_obj()
    builder.set_memory(1024)
    size=solver.ci_strings.ndet
    v=np.random.default_rng(316).standard_normal(size)
    v/=np.linalg.norm(v)
    sigma=np.empty_like(v)
    start=time.monotonic()
    builder.Hamiltonian(v,sigma)
    report.update(seconds=time.monotonic()-start,determinants=size,norm=float(np.linalg.norm(sigma)))
    path=out/f"sigma-{n}.npy"
    if tag=="base":
        np.save(path,sigma)
    else:
        expected=np.load(path,mmap_mode="r")
        diff=0.
        for k in range(0,size,1000000):
            diff+=np.linalg.norm(sigma[k:k+1000000]-expected[k:k+1000000])**2
        report["difference_norm"]=float(np.sqrt(diff))
        assert report["difference_norm"]<1e-10
print(report,flush=True)
(out/f"{mode}-{n}-{tag}.json").write_text(json.dumps(report,indent=2)+"\n")
