"""Measure one full spin-adapted C2 H·v on a dense normalized CSF vector."""
import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from types import SimpleNamespace
from pathlib import Path

import forte2
import numpy as np
from forte2.base_classes import CIParams
from forte2.ci.ci import _CISingleStateSolver
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals

here = Path(__file__).resolve().parent
os.chdir(here.parent)
distance = 1.25
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--algorithm", choices=["kh","hz"], default="kh")
args = parser.parse_args()
archive = here / "hamiltonian.npz"
if not archive.exists():
    system = forte2.System(xyz="C 0 0 -0.625\nC 0 0 0.625", unit="angstrom",
                           basis_set="carbon-6-31g.json", symmetry=True,
                           cholesky_tei=True, cholesky_tol=1e-12)
    hf = forte2.RHF(charge=0, e_tol=1e-12, d_tol=1e-9, maxiter=200)(system)
    hf.run()
    assert hf.converged and hf.nel == 12 and system.nbf == 18 and system.point_group.upper() == "D2H"
    C = hf.mos.C[0]
    ints = RestrictedMOIntegrals(system, C, range(18))
    np.savez_compressed(archive, scalar_Eh=ints.E, h=ints.H, V=ints.V, C=C,
                        orbital_irreps=hf.mos.irrep_indices[0])
with np.load(archive, allow_pickle=False) as data:
    ints = SimpleNamespace(E=float(data["scalar_Eh"]),H=data["h"],V=data["V"])
    irreps = data["orbital_irreps"]
state = forte2.State(nel=12, multiplicity=1, ms=0, symmetry=0, symmetry_label="Ag")
worker = _CISingleStateSolver(
    mo_space=forte2.MOSpace(nmo=18, active_orbitals=list(range(18))),
    state=state, ints=ints, nroot=3, active_orbsym=[irreps.tolist()],
    ci_params=CIParams(ci_algorithm=args.algorithm,ci_builder_memory=2048),
)
start = time.perf_counter()
worker._ci_solver_startup()
worker.ci_sigma_builder = worker._make_sigma_builder_obj()
worker.ci_sigma_builder.set_memory(2048)
sigma = worker._make_sigma_builder()
v = np.random.default_rng(20261130).standard_normal((worker.basis_size, 1))
v /= np.linalg.norm(v)
out = np.empty_like(v)
ready = time.perf_counter()
print(f"Prepared {worker.basis_size} CSFs and {worker.ndet} determinants in {ready-start:.2f}s", flush=True)
sigma(v, out)
elapsed = time.perf_counter() - ready
norm = float(np.linalg.norm(out))
assert np.isfinite(norm) and norm > 0
try:
    version = subprocess.check_output(
        ["git", "-C", str(Path(forte2.__file__).parent), "rev-parse", "HEAD"],
        text=True, stderr=subprocess.DEVNULL).strip()
except (OSError, subprocess.CalledProcessError):
    version = None
results = dict(algorithm=args.algorithm, distance_angstrom=distance, measurement="one dense singlet Ag H times v", fci_states=[],
               electrons=12, orbitals=18, irrep_counts=np.bincount(irreps,minlength=8).tolist(),
               n_determinants=int(worker.ndet), n_csfs=int(worker.basis_size),
               setup_seconds=ready-start, sigma_seconds=elapsed, output_norm_Eh=norm,
               peak_process_GiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**30 if sys.platform=="darwin" else 2**20),
               forte2_revision=version, numpy=np.__version__, python=platform.python_version(), platform=platform.platform(),
               omp_threads=os.environ["OMP_NUM_THREADS"], blas_threads=os.environ["OPENBLAS_NUM_THREADS"],
               hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
(here/f"timing-{args.algorithm}.json").write_text(json.dumps(results, indent=2)+"\n")
print(json.dumps(results,indent=2))
