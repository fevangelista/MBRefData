"""Run a spin- and symmetry-resolved Forte2 FCI scan in a fixed rectangular frame."""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

import forte2
import numpy as np
from forte2.base_classes import CIParams, DavidsonLiuParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals
from forte2.symmetry.sym_utils import COTTON_LABELS, get_symmetry_ops

root = Path(__file__).resolve().parent
cfg = json.loads((root / "input.json").read_text())
basis, length = sys.argv[1], float(sys.argv[2])
assert length in cfg["long_side_angstrom"]
dest = root / basis / f"L-{length:.3f}"
dest.mkdir(exist_ok=True)
width = cfg["short_side_angstrom"]
xyz = "\n".join(f"H {sx*width/2:.8f} {sy*length/2:.8f} 0" for sx, sy in
                [(-1,-1), (1,-1), (-1,1), (1,1)])
(dest / "geometry.xyz").write_text(f"4\nH4 rectangle, sides in angstrom\n{xyz}\n")
# Retain the same x,y axes even at the symmetric-top endpoint.
os.chdir(root / basis)
system = forte2.System(xyz=xyz, unit="angstrom", basis_set="basis.json",
                       symmetry=False, cholesky_tei=True, cholesky_tol=cfg["cholesky_tol"])
system.point_group = "D2H"
system.symmetry = True
positions = system.atomic_positions
for op, matrix in get_symmetry_ops("D2H").items():
    images = positions @ matrix.T
    matches = np.linalg.norm(images[:,None,:] - positions[None,:,:], axis=2) < 1e-8
    assert np.all(matches.sum(axis=0)==1) and np.all(matches.sum(axis=1)==1)
    system.atom_map[op] = matches.argmax(axis=1)
hf = forte2.RHF(charge=0, irrep_occupations={"ag":2, "b2u":2}, maxiter=250,
                e_tol=1e-12, d_tol=1e-9)(system)
hf.run()
assert hf.converged and hf.nel == 4
C = hf.mos.C[0]
orb = list(map(int, hf.mos.irrep_indices[0]))
ints = RestrictedMOIntegrals(system, C, range(len(orb)))
np.testing.assert_allclose(ints.E + 2*np.trace(ints.H[:2,:2])
    + 2*np.einsum("ijij",ints.V[:2,:2,:2,:2]) - np.einsum("ijji",ints.V[:2,:2,:2,:2]),
    hf.E, atol=1e-9, rtol=0)
archive = dest/"hamiltonian.npz"
np.savez_compressed(archive, C=C,h=ints.H,V=ints.V,scalar_Eh=ints.E,orbital_irreps=orb)
rows = []
for mult in cfg["multiplicities"]:
    for label, sym in COTTON_LABELS["D2H"].items():
        solver = _CISingleStateSolver(mo_space=forte2.MOSpace(nmo=len(orb),active_orbitals=list(range(len(orb)))),
            state=forte2.State(nel=4,multiplicity=mult,ms=(mult-1)//2,symmetry=sym,symmetry_label=label),
            ints=ints,nroot=2,active_orbsym=[orb],ci_params=CIParams(ci_algorithm="hz"),
            davidson_liu_params=DavidsonLiuParams(maxiter=250,e_tol=1e-12,r_tol=1e-9),
            die_if_not_converged=True)
        if not solver._make_ci_strings().ndet:
            continue
        solver.run()
        apply_sigma = solver._make_sigma_builder()
        for idx, energy in enumerate(solver.evals):
            vec = np.ascontiguousarray(solver.evecs[:,idx:idx+1])
            sigma_vec = np.empty_like(vec)
            apply_sigma(vec,sigma_vec)
            residual = float(np.linalg.norm(sigma_vec-energy*vec))
            assert solver.eigensolver.converged and residual < 1e-8
            rows.append(dict(multiplicity=mult,irrep=label,irrep_root=idx+1,
                             total_energy_Eh=float(energy),residual_Eh=residual))
selected = []
for mult in cfg["multiplicities"]:
    ranked = sorted((s for s in rows if s["multiplicity"]==mult), key=lambda s:s["total_energy_Eh"])
    cutoff = ranked[cfg["roots_per_spin"]-1]["total_energy_Eh"]
    selected.extend(s for s in ranked if s["total_energy_Eh"] <= cutoff+1e-8)
revision = subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip()
result = dict(short_side_angstrom=width,long_side_angstrom=length,basis=basis,spatial_orbitals=len(orb),
              nuclear_repulsion_Eh=float(ints.E),rhf_total_energy_Eh=float(hf.E),states=selected,
              symmetry_roots=rows,forte2_revision=revision,host=platform.node(),
              hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
(dest/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
(dest/"README.md").write_text(f"# H₄ with {width:.2f} × {length:.3f} Å sides in {basis}\n\n[Results](results.json) · [Geometry](geometry.xyz) · [FCI output](run.out) · [Inputs and protocol](../../README.md)\n")
