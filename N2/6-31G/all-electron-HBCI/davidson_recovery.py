"""Repeat the initial Davidson basis check after correcting small QR roundoff."""
import numpy as np
from forte2.helpers.davidsonliu import DavidsonLiuSolver


def enable_initial_basis_recovery():
    original = DavidsonLiuSolver.orthonormality_check
    corrections = []

    def checked(solver, basis, msg="Orthonormality check failed."):
        try:
            return original(solver, basis, msg)
        except ValueError:
            # Changing a basis after sigma evaluation would also require
            # transforming cached sigma vectors. Only repair a fresh guess.
            if solver._executed or msg != "Orthonormality check failed.":
                raise
            gram = basis.T.conj() @ basis
            deviation = float(np.max(np.abs(gram - np.eye(len(gram)))))
            if not np.isfinite(deviation) or deviation > 1e-8:
                raise

        # If G=L L*, then (B L^-*)* (B L^-*) = I. Apply in row
        # blocks to avoid a second full copy of a multimillion-row basis.
        factor = np.linalg.cholesky(gram)
        transform = np.linalg.solve(factor.T.conj(), np.eye(len(gram)))
        for offset in range(0, len(basis), 65536):
            rows = basis[offset:offset + 65536]
            rows[:] = rows @ transform
        original(solver, basis, msg)
        corrections.append(deviation)
        print("Passed original Davidson initial basis check after reorthogonalization", deviation, flush=True)

    DavidsonLiuSolver.orthonormality_check = checked
    return corrections
