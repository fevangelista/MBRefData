"""Generate one state-specific CAS reference and four frozen-core FCI terms."""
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
from forte2.system.basis_utils import BasisInfo
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals

root=Path(__file__).resolve().parent
os.chdir(root)
cfg=json.loads(Path("input.json").read_text())
revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip()
lib_hash=hashlib.sha256(Path(forte2.lib.__file__).read_bytes()).hexdigest()
r=float(sys.argv[1])
assert r in cfg["coarse_distances_angstrom"]+cfg["refined_distances_angstrom"]
point=Path(f"R-{r:.2f}")
point.mkdir(exist_ok=True)
xyz=f"Be 0 0 {-r/2:.8f}\nBe 0 0 {r/2:.8f}"
(point/"geometry.xyz").write_text(f"2\nBe2 at {r} angstrom\n{xyz}\n")
system=forte2.System(xyz=xyz,unit="angstrom",symmetry=True,basis_set="be-basis.json",
                     cholesky_tei=True,cholesky_tol=cfg["cholesky_tol"])
hf=forte2.RHF(charge=0,irrep_occupations={"ag":4,"b1u":4},e_tol=1e-12,d_tol=1e-9,maxiter=250)(system)
hf.run()
labels=[str(v).upper() for v in hf.mos.irrep_labels[0]]
core=[labels.index(label) for label in ("AG","B1U")]
active=[]
for label,count in {"AG":2,"B1U":2,"B2U":1,"B3U":1,"B2G":1,"B3G":1}.items():
    active.extend([i for i,v in enumerate(labels) if v==label and i not in core][:count])
assert hf.converged and system.nbf==46 and len(active)==8
cas=forte2.CISolver(forte2.State(nel=8,multiplicity=1,ms=0,symmetry=0,symmetry_label="Ag"),
                    core_orbitals=sorted(core),active_orbitals=sorted(active))
mc=forte2.MCOptimizer(cas,final_orbitals="semicanonical",e_tol=1e-10,g_tol=1e-7,maxiter=200)(hf)
mc.run()
assert mc.converged
corr=[i for i in range(system.nbf) if i not in core]
C=mc.mos.C[0]
orb=np.asarray(mc.mos.irrep_indices[0])[corr].tolist()
ints=RestrictedMOIntegrals(system,C,corr,core_orbitals=core)
archive=point/"hamiltonian.npz"
# Store one member of each eightfold ERI orbit, in chemists' pair order.
i,j=np.tril_indices(len(orb))
a,b=np.tril_indices(len(i))
pair_sym=np.asarray(orb)[i]^np.asarray(orb)[j]
allowed=pair_sym[a]==pair_sym[b]
a,b=a[allowed],b[allowed]
eri=ints.V[i[a],i[b],j[a],j[b]]
pair_matrix=np.zeros((len(i),len(i)))
pair_matrix[a,b]=pair_matrix[b,a]=eri
pair_id=np.empty((len(orb),len(orb)),int)
pair_id[i,j]=pair_id[j,i]=np.arange(len(i))
reconstructed=np.ascontiguousarray(pair_matrix[pair_id[:,:,None,None],pair_id[None,None,:,:]].transpose(0,2,1,3))
# Symmetry-forbidden entries cannot connect determinants in the same irrep.
max_projection=float(np.max(abs(reconstructed-ints.V)))
assert max_projection<1e-6, max_projection
ints.V=reconstructed
np.savez_compressed(archive,C=C,h=ints.H,eri_pair_values=eri,scalar_Eh=ints.E,orbital_irreps=orb,
                    core_indices=core,cas_indices=sorted(active),correlated_indices=corr)
# A determinant containing only axial sigma orbitals has Sigma+ symmetry.
# One pure pi orbital with otherwise sigma occupancy has |Lambda|=1.
ao=BasisInfo(system,system.basis).basis_labels
magnetic=np.array([0 if a.label().endswith(("s","pz","dz2")) else
                   2 if a.label().endswith(("dxy","dx2-y2")) else 1 for a in ao])
classes=[]
for column in C[:,corr].T:
    norms=[np.linalg.norm(column[magnetic==m]) for m in (0,1,2)]
    m=int(np.argmax(norms))
    classes.append(m if sum(norms)-norms[m]<1e-5*norms[m] else -1)
def solve(mult,label):
    irrep=("Ag","B1g","B2g","B3g","Au","B1u","B2u","B3u").index(label)
    state=forte2.State(nel=4,multiplicity=mult,ms=(mult-1)//2,symmetry=irrep,symmetry_label=label)
    solver=_CISingleStateSolver(mo_space=forte2.MOSpace(nmo=len(orb),active_orbitals=list(range(len(orb)))),
          state=state,ints=ints,nroot=1,active_orbsym=[orb],ci_params=CIParams(ci_algorithm="hz"),
          davidson_liu_params=DavidsonLiuParams(maxiter=200,e_tol=1e-11,r_tol=3e-9,basis_per_root=20,collapse_per_root=4),
          log_level=logger.VERBOSITY_INFO1,die_if_not_converged=True)
    solver.run()
    E=float(solver.evals[0])
    vec=np.ascontiguousarray(solver.evecs[:,:1])
    sigma=np.empty_like(vec)
    solver._make_sigma_builder()(vec,sigma)
    residual=float(np.linalg.norm(sigma-E*vec))
    assert solver.eigensolver.converged and residual<1e-8
    weight=0.
    for k in np.argsort(-abs(solver.b_det))[:300]:
        d=solver.dets[int(k)]
        occ=[classes[i] for i in range(len(orb)) for test in (d.na,d.nb) if test(i)]
        if sorted(occ)==([0,0,0,1] if label in ("B2g","B3g") else [0,0,0,0]):
            weight+=float(solver.b_det[k]**2)
    assert weight>0.01,(r,mult,label,weight)
    return dict(axial_witness_weight=weight,irrep=label,total_energy_Eh=E,residual_norm_Eh=residual)
terms=[]
for mult,term,label in cfg["terms"]:
    state=solve(mult,label)
    if term=="Pi_g":
        partner=solve(mult,"B3g")
        assert abs(partner["total_energy_Eh"]-state["total_energy_Eh"])<1e-8
        state["partner"]=partner
    terms.append(dict(term=term,multiplicity=mult,**state))
record=dict(distance_angstrom=r,nuclear_repulsion_Eh=float(system.nuclear_repulsion),rhf_total_energy_Eh=float(hf.E),
            casscf_total_energy_Eh=float(mc.E),frozen_core_scalar_Eh=float(ints.E),
            max_integral_symmetry_projection_Eh=max_projection,terms=terms,forte2_revision=revision,forte2_library_sha256=lib_hash,host=socket.gethostname(),hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
(point/"results.json").write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
(point/"README.md").write_text(f"# Be₂ at {r:.2f} Å\n\n[Results](results.json) · [Solver output](run.out) · [Protocol](../README.md)\n")
