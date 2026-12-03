"""Compute four spin-free HF terms and independently verify their eigenpairs."""
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys

import forte2
import numpy as np
from forte2.base_classes import CIParams, DavidsonLiuParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.helpers import logger
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals
from forte2.system.basis_utils import BasisInfo

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parents[2]/"C2/6-31G/all-electron-FCI/curve"))
from angular import angular_weights

os.chdir(root)
cfg = json.loads(Path("input.json").read_text())
r = float(sys.argv[1])
assert r in cfg["distances_angstrom"]
p = Path(f"R-{r:.3f}".rstrip("0").rstrip("."))
p.mkdir(exist_ok=True)
xyz = f"H 0 0 0\nF 0 0 {r:.8f}"
(p/"geometry.xyz").write_text(f"2\nHF at {r} angstrom\n{xyz}\n")
system = forte2.System(xyz=xyz, unit="angstrom", basis_set="basis.json", symmetry=True,
                       cholesky_tei=True, cholesky_tol=cfg["cholesky_tol"])
hf = forte2.RHF(charge=0,e_tol=1e-12,d_tol=1e-9,maxiter=250,
                irrep_occupations={"a1":6,"b1":2,"b2":2})(system)
hf.run()
assert hf.converged and system.point_group.upper()=="C2V" and system.nbf==11 and hf.nel==10
C = hf.mos.C[0]
orb = list(map(int,hf.mos.irrep_indices[0]))
labels = dict(zip((str(s).upper() for s in hf.mos.irrep_labels[0]),orb))
ints = RestrictedMOIntegrals(system,C,range(11))
v=ints.V[:5,:5,:5,:5]
assert abs(ints.E+2*np.trace(ints.H[:5,:5])+2*np.einsum("ijij",v)-np.einsum("ijji",v)-hf.E)<1e-9
ao=BasisInfo(system,system.basis).basis_labels
idx={(a.iatom,a.label()):a.abs_idx for a in ao}
rot=np.eye(11)
for a in ao:
    name=a.label()
    if name.endswith(("px","py")):
        rot[a.abs_idx,a.abs_idx]=0
        rot[idx[a.iatom,name[:-1]+("y" if name.endswith("x") else "x")],a.abs_idx]=1 if name.endswith("x") else -1
rot=np.linalg.solve(C,rot@C)
perm=abs(rot).argmax(axis=0).tolist()
phase=np.sign(rot[perm,np.arange(11)])
np.testing.assert_allclose(rot,np.eye(11)[:,perm]*phase,atol=1e-7)
archive=p/"hamiltonian.npz"
np.savez_compressed(archive,C=C,h=ints.H,V=ints.V,scalar_Eh=ints.E,orbital_irreps=orb,rotation_perm=perm,rotation_phase=phase)
revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip()
rows=[]
terms=[]
for mult in cfg["multiplicities"]:
    by_label={}
    for label in cfg["irreps"]:
        state=forte2.State(nel=10,multiplicity=mult,ms=(mult-1)//2,symmetry=labels[label],symmetry_label=label)
        solver=_CISingleStateSolver(mo_space=forte2.MOSpace(nmo=11,active_orbitals=list(range(11))),state=state,
              ints=ints,nroot=1,active_orbsym=[orb],ci_params=CIParams(ci_algorithm="hz"),
              davidson_liu_params=DavidsonLiuParams(maxiter=250,e_tol=cfg["energy_tol_Eh"],r_tol=cfg["residual_tol_Eh"]/3),
              log_level=logger.VERBOSITY_INFO1,die_if_not_converged=True)
        solver.run()
        E=float(solver.evals[0])
        vec=np.ascontiguousarray(solver.evecs[:,:1])
        sigma=np.empty_like(vec)
        solver._make_sigma_builder()(vec,sigma)
        resid=float(np.linalg.norm(sigma-E*vec))
        weight=angular_weights(solver,solver.b_det,perm,phase,orb)
        assert solver.eigensolver.converged and resid<=cfg["residual_tol_Eh"] and weight.get("0" if label=="A1" else "1",0)>.90,(r,mult,label,weight)
        by_label[label]=E
        rows.append(dict(multiplicity=mult,irrep=label,rank=1,total_energy_Eh=E,residual_Eh=resid,angular_weight_lower_bounds=weight))
    assert abs(by_label["B1"]-by_label["B2"])<1e-8
    for label,term in [("A1","Sigma+"),("B1","Pi")]:
        terms.append(dict(multiplicity=mult,term=term,irrep=label,total_energy_Eh=by_label[label]))
data=dict(distance_angstrom=r,nuclear_repulsion_Eh=float(ints.E),rhf_total_energy_Eh=float(hf.E),terms=terms,components=rows,RHF_Eh=float(hf.E),forte2_revision=revision,numpy=np.__version__,host=socket.gethostname(),hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
(p/"results.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
(p/"README.md").write_text(f"# HF at {r} Å\n\n[Term energies and verification](results.json) · [Solver log](run.out) · [Protocol](../README.md)\n")
