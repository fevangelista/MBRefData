"""Compute one BeH2 insertion geometry in a fixed C2v frame."""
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
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals
from forte2.symmetry.sym_utils import get_symmetry_ops

root = Path(__file__).resolve().parent
os.chdir(root)
cfg = json.loads(Path("input.json").read_text())
r = float(sys.argv[1])
assert 0 <= r <= 4
dest = root/f"R-{r:.2f}"
dest.mkdir(exist_ok=True)
y = 2.54 - 0.46*r
xyz = f"Be 0 0 0\nH 0 {y:.10f} {r:.10f}\nH 0 {-y:.10f} {r:.10f}"
(dest/"geometry.xyz").write_text(f"3\nCoordinates in angstrom; insertion R={r:.2f} bohr\nBe 0 0 0\nH 0 {y*.529177210903:.12f} {r*.529177210903:.12f}\nH 0 {-y*.529177210903:.12f} {r*.529177210903:.12f}\n")
system = forte2.System(xyz=xyz,unit="bohr",basis_set="basis.json",symmetry=False,
                       cholesky_tei=True,cholesky_tol=cfg["cholesky_tol"])
system.symmetry = True
system.point_group = "C2V"
pos = system.atomic_positions
for op, mat in get_symmetry_ops("C2V").items():
    matches = np.linalg.norm((pos @ mat.T)[:,None,:] - pos[None,:,:],axis=2)<1e-8
    assert np.all(matches.sum(axis=0)==1) and np.all(matches.sum(axis=1)==1)
    system.atom_map[op] = matches.argmax(axis=1)
# A fixed occupation branch provides a reproducible orbital reference through the crossing.
hf = forte2.RHF(charge=0,irrep_occupations={"a1":4,"b2":2},maxiter=400,e_tol=1e-11,d_tol=1e-8)(system)
hf.run()
assert hf.converged and hf.nel==6
C = hf.mos.C[0]
orb = list(map(int,hf.mos.irrep_indices[0]))
ints = RestrictedMOIntegrals(system,C,range(len(orb)))
v = ints.V[:3,:3,:3,:3]
np.testing.assert_allclose(ints.E+2*np.trace(ints.H[:3,:3])+2*np.einsum("ijij",v)-np.einsum("ijji",v),hf.E,atol=1e-8,rtol=0)
archive = dest/"hamiltonian.npz"
np.savez_compressed(archive,C=C,h=ints.H,V=ints.V,scalar_Eh=ints.E,orbital_irreps=orb)
rev = subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip()
metadata = dict(R_bohr=r,hydrogen_y_abs_bohr=y,nuclear_repulsion_Eh=float(ints.E),
                rhf_total_energy_Eh=float(hf.E),spatial_orbitals=len(orb),electrons=6,
                forte2_revision=rev,host=socket.gethostname(),
                hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
states = []
for mult in cfg["multiplicities"]:
    solver = _CISingleStateSolver(mo_space=forte2.MOSpace(nmo=len(orb),active_orbitals=list(range(len(orb)))),
        state=forte2.State(nel=6,multiplicity=mult,ms=(mult-1)//2,symmetry=0,symmetry_label="A1"),
        ints=ints,nroot=cfg["roots_per_spin"],active_orbsym=[orb],ci_params=CIParams(ci_algorithm="hz"),
        davidson_liu_params=DavidsonLiuParams(maxiter=300,e_tol=1e-11,r_tol=3e-9,basis_per_root=9,collapse_per_root=3),
        die_if_not_converged=True)
    solver.run()
    assert solver.eigensolver.converged and np.all(np.diff(solver.evals)>=-1e-10)
    occupations = solver.compute_natural_occupation_numbers()
    assert occupations.shape==(len(orb),4)
    assert occupations.min()>-1e-8 and occupations.max()<2+1e-8
    np.testing.assert_allclose(occupations.sum(axis=0),6,atol=1e-8,rtol=0)
    apply = solver._make_sigma_builder()
    for idx,e in enumerate(solver.evals):
        vec = np.ascontiguousarray(solver.evecs[:,idx:idx+1])
        sigma = np.empty_like(vec)
        apply(vec,sigma)
        residual = float(np.linalg.norm(sigma-e*vec))
        assert residual<1e-8
        states.append(dict(multiplicity=mult,irrep="A1",root=idx+1,total_energy_Eh=float(e),
                           residual_Eh=residual,natural_occupations=occupations[:,idx].tolist()))
    (dest/f"spin-{mult}.json").write_text(json.dumps(dict(**metadata,states=states[-4:]),indent=2)+"\n")
    del solver, apply, vec, sigma
(dest/"results.json").write_text(json.dumps(dict(**metadata,states=states),indent=2,allow_nan=False)+"\n")
(dest/"README.md").write_text(f"# BeH₂ at R = {r:.2f} bohr\n\n[Results and occupations](results.json) · [FCI output](run.out) · [Geometry](geometry.xyz) · [Basis, orbitals and protocol](../README.md)\n")
