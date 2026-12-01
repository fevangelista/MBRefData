"""Diagonalize one complete singlet symmetry block and verify each eigenpair."""
import hashlib
import json
import os
import socket
import subprocess
import sys
import time
from types import SimpleNamespace

import forte2
import numpy as np
from forte2 import MOSpace, State
from forte2.base_classes import CIParams, DavidsonLiuParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.helpers import logger
from pathlib import Path

from angular import angular_weights
from grid import cfg, point_name, root, save


def rotate(occupation, perm, phases):
    sign = 1
    rotated = []
    for spin in occupation:
        dest = [perm[i] for i in spin]
        parity = sum(i > j for k, i in enumerate(dest) for j in dest[k+1:])
        sign *= (-1)**parity * np.prod([phases[i] for i in spin])
        rotated.append(tuple(sorted(dest)))
    return tuple(rotated), sign


def quarter_turn(solver, coeff, perm, phases):
    # Keep complete rotation orbits. Unobserved norm bounds the omitted overlap.
    n = min(8192, len(coeff))
    indices = np.argpartition(np.abs(coeff), len(coeff)-n)[-n:]
    amplitudes = {}
    for i in indices:
        d = solver.dets[int(i)]
        occ = tuple(tuple(p for p in range(solver.norb) if test(p)) for test in (d.na, d.nb))
        amplitudes[occ] = float(coeff[i])
    weight = overlap = 0.
    for occ, value in amplitudes.items():
        # C4 squared is diagonal in these real s/px/py/pz orbitals.
        partner, sign = rotate(occ, perm, phases)
        if partner in amplitudes:
            weight += value**2
            overlap += value * sign * amplitudes[partner]
    error = max(0., 1-weight) + 1e-10
    return [max(-1., overlap-error), min(1., overlap+error)]


def main(distance, label, requested=None):
    point = root/point_name(distance)
    archive = point/"hamiltonian.npz"
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert digest == json.loads((point/"hamiltonian.json").read_text())["sha256"]
    irrep, count = cfg["roots"][label]
    count = int(requested) if requested else count
    with np.load(archive, allow_pickle=False) as data:
        ints = SimpleNamespace(E=float(data["scalar_Eh"]), H=data["h"], V=data["V"])
        orb = data["orbital_irreps"].tolist()
        perm = data["rotation_perm"].tolist()
        phases = data["rotation_phase"].tolist()
    assert len(orb) == cfg["orbitals"] and all(perm[perm[i]] == i for i in range(len(orb)))
    sys.path.insert(0,str(root.parents[3]/"N2/6-31G/all-electron-HBCI"))
    from davidson_recovery import enable_initial_basis_recovery
    repairs = enable_initial_basis_recovery()
    logger.set_verbosity_level(logger.VERBOSITY_INFO1)
    solver = _CISingleStateSolver(
        mo_space=MOSpace(nmo=len(orb),active_orbitals=list(range(len(orb)))),
        state=State(nel=cfg["electrons"],multiplicity=1,ms=0,symmetry=irrep,symmetry_label=label),
        ints=ints,nroot=count,active_orbsym=[orb],
        ci_params=CIParams(ci_algorithm="hz",ci_builder_memory=2048),
        davidson_liu_params=DavidsonLiuParams(
            basis_per_root=cfg["basis_per_root"],collapse_per_root=cfg["collapse_per_root"],
            maxiter=250,e_tol=cfg["energy_tol_Eh"],r_tol=cfg["residual_tol_Eh"]/3),
        log_level=logger.VERBOSITY_INFO1,die_if_not_converged=True)
    start = time.monotonic()
    revision = subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip()
    print(f"FCI {distance} Å {label} {revision} {digest}",flush=True)
    solver.run()
    assert solver.eigensolver.converged and len(solver.evals)==count
    apply_h = solver._make_sigma_builder()
    states = []
    for i, energy in enumerate(solver.evals):
        vector = np.ascontiguousarray(solver.evecs[:,i:i+1])
        sigma = np.empty_like(vector)
        apply_h(vector,sigma)
        residual = float(np.linalg.norm(sigma-energy*vector))
        if not np.isfinite(residual) or residual > cfg["residual_tol_Eh"]:
            raise ValueError(f"Independent residual {residual} for {label} root {i+1}")
        state = dict(rank=i+1,total_energy_Eh=float(energy),residual_norm_Eh=residual)
        if label=="Ag":
            # apply_h last transformed this root into the determinant buffer b_det.
            state["C4_expectation_bounds"] = quarter_turn(solver,solver.b_det,perm,phases)
        state["angular_weight_lower_bounds"] = angular_weights(solver,solver.b_det,perm,phases,orb)
        states.append(state)
        print(state,flush=True)
    record = dict(distance_angstrom=distance,irrep=label,spin_S=0,multiplicity=1,
                  n_determinants=int(solver.ndet),n_csfs=int(solver.basis_size),
                  hamiltonian_sha256=digest,forte2_revision=revision,numpy=np.__version__,
                  host=socket.gethostname(),omp_threads=int(os.environ["OMP_NUM_THREADS"]),
                  elapsed_seconds=time.monotonic()-start,initial_basis_repairs=repairs,roots=states)
    print("Verified all roots.",flush=True)
    name = f"{label}-n{count}" if requested else label
    save(point/(name+".json"), record)


if __name__ == "__main__":
    main(float(sys.argv[1]),*sys.argv[2:])
