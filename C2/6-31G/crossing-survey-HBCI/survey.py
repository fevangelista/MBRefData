"""Full-basis all-electron scouting energies for the C2 grid, in Hartree."""
import argparse
import json
import os
from pathlib import Path
from functools import lru_cache

import forte2
import numpy as np
from forte2.base_classes import DavidsonLiuParams, SelectedCIParams
from forte2.helpers import logger
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals
from forte2.system.basis_utils import BasisInfo
from forte2.lib.det import Determinant, hilbert_space
from forte2.sci.sci import _SelectedCISingleStateSolver

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("r", type=float)
parser.add_argument("--epsilon", type=float, default=0.002)
parser.add_argument("--cholesky-tol", type=float, default=1e-12)
args = parser.parse_args()
os.chdir(here.parent / "all-electron-FCI")
half = args.r / 2
system = forte2.System(xyz=f"C 0 0 {-half:.8f}\nC 0 0 {half:.8f}", unit="angstrom",
                       basis_set="carbon-6-31g.json", symmetry=True,
                       cholesky_tei=True, cholesky_tol=args.cholesky_tol)
hf = forte2.RHF(charge=0, e_tol=1e-12, d_tol=1e-9, maxiter=200,
                irrep_occupations={"ag":4,"b1u":4,"b2u":2,"b3u":2})(system)
hf.run()
assert hf.converged and system.nbf == 18 and hf.nel == 12 and system.point_group.upper() == "D2H"
ints = RestrictedMOIntegrals(system, hf.mos.C[0], range(18))
orb = np.array(hf.mos.irrep_indices[0])
pairs = orb[:,None] ^ orb[None,:]
for mat, forbidden in [(ints.H, pairs != 0), (ints.V, pairs[:,:,None,None] != pairs[None,None,:,:])]:
    assert np.linalg.norm(mat[forbidden]) < 1e-9
    mat[forbidden] = 0.
# A quarter turn about z sends px to py and py to -px on each carbon.
labels = BasisInfo(system, system.basis).basis_labels
ao_map = {(a.iatom,a.label()): a.abs_idx for a in labels}
rotation = np.eye(18)
for a in labels:
    name = a.label()
    if name.endswith(("px","py")):
        other = name[:-1] + ("y" if name.endswith("x") else "x")
        rotation[a.abs_idx,a.abs_idx] = 0
        rotation[ao_map[a.iatom,other],a.abs_idx] = 1 if name.endswith("x") else -1
C = hf.mos.C[0]
rotation_mo = np.linalg.solve(C, rotation @ C)
perm = np.argmax(abs(rotation_mo),axis=0)
phase = np.sign(rotation_mo[perm,np.arange(18)]).astype(int)
assert sorted(perm) == list(range(18))
np.testing.assert_allclose(rotation_mo, np.eye(18)[:,perm]*phase, atol=1e-7,rtol=0)

@lru_cache(None)
def rotate_string(occ):
    mapped = [int(perm[i]) for i in occ]
    inversions = sum(a>b for i,a in enumerate(mapped) for b in mapped[i+1:])
    return tuple(sorted(mapped)), int(np.prod(phase[list(occ)]))*(-1)**inversions

def projected_rotation(solver):
    labels = [(tuple(i for i in range(18) if d.na(i)),tuple(i for i in range(18) if d.nb(i)))
              for d in solver.dets]
    indices = {key:i for i,key in enumerate(labels)}
    rotated = np.zeros_like(solver.evecs)
    for i,(a,b) in enumerate(labels):
        ra,sa = rotate_string(a)
        rb,sb = rotate_string(b)
        j = indices.get((ra,rb))
        if j is not None:
            rotated[j] = sa*sb*solver.evecs[i]
    return (solver.evecs.T @ rotated).tolist()

blocks = {}
ref = Determinant("2"*6+"0"*12)
for label,irrep,nroots in [("Ag",0,3),("B1g",1,2),("B2u",6,1)]:
    seeds = hilbert_space(18,6,6,ref,2,8,orb.tolist(),irrep)
    state = forte2.State(nel=12,multiplicity=1,ms=0,symmetry=irrep,symmetry_label=label)
    solver = _SelectedCISingleStateSolver(mo_space=forte2.MOSpace(nmo=18,active_orbitals=list(range(18))),
            state=state,ints=ints,nroot=nroots,active_orbsym=[orb.tolist()],
            sci_params=SelectedCIParams(guess_dets=seeds,var_threshold=args.epsilon,
                                        pt2_threshold=args.epsilon,e_tol=1e-11,maxcycle=100),
            davidson_liu_params=DavidsonLiuParams(e_tol=1e-10,r_tol=1e-7,basis_per_root=14,
                                                  collapse_per_root=3,maxiter=200),
            die_if_not_converged=True,log_level=logger.VERBOSITY_INFO1)
    solver.run()
    helper = solver.sci_helper
    assert solver.eigensolver.converged and helper.num_new_dets_var()==0
    spin2 = np.array(helper.compute_spin2())
    c4 = projected_rotation(solver) if label != "B2u" else None
    helper.select_hbci(float("inf"),1e-6)
    e = np.array(solver.e_var)
    pt2 = np.array(helper.ept2_pt())
    blocks[label] = dict(ndet=helper.ndets(), S2=spin2.tolist(), C4=c4, Evar_Eh=e.tolist(),
                         Evar_plus_PT2_Eh=(e+pt2).tolist())
record = dict(distance_angstrom=args.r,cholesky_tol=args.cholesky_tol,epsilon_var=args.epsilon,epsilon_PT2=1e-6,
              nuclear_repulsion_Eh=float(ints.E),RHF_Eh=float(hf.E),blocks=blocks)
file = here/f"R-{args.r:.3f}-eps-{args.epsilon:g}.json"
file.with_suffix(".tmp").write_text(json.dumps(record,indent=2)+"\n")
file.with_suffix(".tmp").replace(file)
print(json.dumps(record),flush=True)
