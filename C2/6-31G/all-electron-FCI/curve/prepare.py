"""Prepare the all-electron RHF Hamiltonian and axial rotation at one well geometry."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from grid import point_name

import forte2
import numpy as np
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals
from forte2.system.basis_utils import BasisInfo

root = Path(__file__).resolve().parent
cfg = json.loads((root/"input.json").read_text())
r = float(sys.argv[1])
assert r in cfg["distances_angstrom"]
point = root/point_name(r)
os.chdir(root.parent)
archive = point/"hamiltonian.npz"
if archive.exists():
    raise SystemExit("Hamiltonian already present")
xyz = "\n".join((point/"geometry.xyz").read_text().splitlines()[2:])
system = forte2.System(xyz=xyz,unit="angstrom",basis_set="carbon-6-31g.json",symmetry=True,
                       cholesky_tei=True,cholesky_tol=cfg["cholesky_tol"])
hf = forte2.RHF(charge=0,e_tol=1e-12,d_tol=1e-9,maxiter=200,
                irrep_occupations={"ag":4,"b1u":4,"b2u":2,"b3u":2})(system)
hf.run()
assert hf.converged and system.point_group.upper()=="D2H" and hf.nel==12 and system.nbf==18
C = hf.mos.C[0]
orb = np.array(hf.mos.irrep_indices[0])
ints = RestrictedMOIntegrals(system,C,range(18))
v = ints.V[:6,:6,:6,:6]
eref = ints.E+2*np.trace(ints.H[:6,:6])+2*np.einsum("ijij",v)-np.einsum("ijji",v)
assert abs(eref-hf.E)<1e-9
labels = BasisInfo(system,system.basis).basis_labels
index = {(a.iatom,a.label()):a.abs_idx for a in labels}
rotation = np.eye(18)
for a in labels:
    name = a.label()
    if name.endswith(("px","py")):
        other = name[:-1]+("y" if name.endswith("x") else "x")
        rotation[a.abs_idx,a.abs_idx] = 0
        rotation[index[a.iatom,other],a.abs_idx] = 1 if name.endswith("x") else -1
mo = np.linalg.solve(C,rotation@C)
perm = abs(mo).argmax(axis=0)
phase = np.sign(mo[perm,np.arange(18)])
assert sorted(perm)==list(range(18))
np.testing.assert_allclose(mo,np.eye(18)[:,perm]*phase,rtol=0,atol=1e-7)
np.savez_compressed(point/"hamiltonian.tmp.npz",scalar_Eh=ints.E,h=ints.H,V=ints.V,C=C,
                    orbital_irreps=orb,rotation_perm=perm,rotation_phase=phase)
(point/"hamiltonian.tmp.npz").replace(archive)
meta=dict(distance_angstrom=r,nuclear_repulsion_Eh=float(ints.E),RHF_Eh=float(hf.E),reconstruction_error_Eh=float(eref-hf.E),
          sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),numpy=np.__version__,
          forte2_revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip())
(point/"hamiltonian.json").write_text(json.dumps(meta,indent=2)+"\n")
print("Verified Hamiltonian",meta,flush=True)
