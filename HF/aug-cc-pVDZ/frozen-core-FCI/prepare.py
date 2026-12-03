"""Build the ground-state CAS(8,5) frozen-core Hamiltonian at one HF distance."""
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys

import forte2
import numpy as np
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals

root=Path(__file__).resolve().parent
os.chdir(root)
cfg=json.loads(Path("input.json").read_text())
r=float(sys.argv[1])
assert r in cfg["distances_angstrom"]
p=Path(f"R-{r:.2f}")
p.mkdir(exist_ok=True)
xyz=f"H 0 0 0\nF 0 0 {r:.8f}"
(p/"geometry.xyz").write_text(f"2\nHF at {r} angstrom\n{xyz}\n")
system=forte2.System(xyz=xyz,unit="angstrom",symmetry=True,basis_set="basis.json",
                     cholesky_tei=True,cholesky_tol=cfg["cholesky_tol"])
hf=forte2.RHF(charge=0,irrep_occupations={"a1":6,"b1":2,"b2":2},e_tol=1e-12,d_tol=1e-9,maxiter=250)(system)
hf.run()
assert hf.converged and system.nbf==32 and system.point_group.upper()=="C2V"
avas=forte2.AVAS(subspace=["H(1s)","F(2s)","F(2p)"],cas=(8,5))(hf)
cas=forte2.CISolver(forte2.State(nel=10,multiplicity=1,ms=0,symmetry=0,symmetry_label="A1"))
mc=forte2.MCOptimizer(cas,final_orbitals="semicanonical",e_tol=1e-10,g_tol=1e-7,maxiter=1500)(avas)
mc.run()
assert mc.converged
core=list(mc.mo_space.core_indices)
active=list(mc.mo_space.active_indices)
assert len(core)==1 and len(active)==5
C=mc.mos.C[0]
corr=[i for i in range(system.nbf) if i not in core]
labels=mc.mos.irrep_labels[0]
assert sorted(str(labels[i]).upper() for i in active)==["A1","A1","A1","B1","B2"]
orb=np.asarray(mc.mos.irrep_indices[0])[corr]
ints=RestrictedMOIntegrals(system,C,corr,core_orbitals=core)
i,j=np.tril_indices(len(corr))
a,b=np.tril_indices(len(i))
pair_sym=orb[i]^orb[j]
keep=pair_sym[a]==pair_sym[b]
a,b=a[keep],b[keep]
eri=ints.V[i[a],i[b],j[a],j[b]]
archive=p/"hamiltonian.npz"
np.savez_compressed(archive,C=C,h=ints.H,eri_pair_values=eri,scalar_Eh=ints.E,orbital_irreps=orb,
                    core_indices=core,cas_indices=active,correlated_indices=corr)
meta=dict(distance_angstrom=r,nuclear_repulsion_Eh=float(system.nuclear_repulsion),casscf_total_energy_Eh=float(mc.E),
          rhf_total_energy_Eh=float(hf.E),frozen_core_scalar_Eh=float(ints.E),hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
          forte2_revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip(),
          forte2_library_sha256=hashlib.sha256(Path(forte2.lib.__file__).read_bytes()).hexdigest(),host=socket.gethostname())
(p/"hamiltonian.json").write_text(json.dumps(meta,indent=2)+"\n")
