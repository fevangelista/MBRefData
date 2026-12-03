# C₂ all-electron FCI in 6-31G

[Results index](results.json) · [43 geometries in XYZ format](grid.xyz) · [Options and worker assignments](input.json) · [Carbon basis](../carbon-6-31g.json)

The production curve spans 0.80–4.00 Å and targets X ¹Σg⁺, A ¹Πu, B ¹Δg and B′ ¹Σg⁺. The eight well-region points at 1.20 through 1.55 Å in steps of 0.05 Å have priority within each worker's queue. The full grid is the union of these eight points and the original [42 geometries](../grid.xyz), for a total of 43 geometries and 172 term energies.

## Hamiltonian and diagonalization

Each geometry folder holds the Cartesian coordinates, the Forte2 RHF output, and the archived Hamiltonian with its SHA-256, RHF energy, integral reconstruction error, NumPy version and Forte2 source revision. The bond lies along z. All 12 electrons and all 18 spherical 6-31G spatial orbitals enter the calculation. D₂h symmetry and Cholesky decomposition at 1e-12 are enabled. The fixed symmetry occupations define the RHF orbital basis. All energies include nuclear repulsion and are in hartree.

The FCI calculation diagonalizes the full spin-adapted singlet space using Forte2's Harrison–Zarrabian Hamiltonian application and Davidson–Liu. Each geometry starts with three Ag roots, two B1g roots and one each of B2u and B3u. The energy threshold is 1e-10 Eh. The internal residual threshold is 1e-8/3 Eh. Each eigenpair must also pass a fresh Hamiltonian application with residual norm at most 1e-8 Eh. Block JSON files record the solver revision, host, thread count, space dimensions, elapsed time, verified root energies and diagnostics. The corresponding .out files preserve the solver output.

## Following the crossing

Each eigenvector is projected onto absolute axial angular momentum within complete occupation classes of the real transverse orbital pairs. Summing those classes gives a lower bound on the norm in each |Λ| sector. The term assignment requires at least 90% certified weight in |Λ| = 0, 1 or 2. The Ag roots also have an independent sign check using bounds on the expectation of a quarter-turn. The lower and upper Σg⁺ adiabatic energies give X and B′ at each geometry. These labels describe energy order within the Σg⁺ symmetry and permit an exchange of configuration character. Neighboring-geometry configuration overlaps are outside this energy table.

The lowest Πu and Δg components must each match their partner in the other D₂h irrep within 1e-7 Eh. The reference energy uses B2u for Π and Ag for Δ. Each assigned term records its source root. When a term is missing the worker requests up to two further blocks with two additional roots per expansion in the affected irreps. Unresolved assignments remain explicit in results.json.

## Campaign status

FCI production was paused on December 2, 2026 after 4 complete geometries and 19 assigned term energies. The completed FCI results provide controls for the [HBCI calibration](../../all-electron-HBCI/README.md).

## Execution and publication

Run `python prepare.py DISTANCE` from a clean point to regenerate an integral archive. The archive contains the nuclear scalar, MO one- and two-electron integrals, coefficients, D₂h orbital indices and the signed MO permutation for an axial quarter-turn. The input basis file is in the parent directory.

Run `python -u run_grid.py WORKER` using a Forte2 installation. The worker names and disjoint geometry lists are in input.json. Each worker uses four OpenMP threads and one BLAS thread. Each Spark waits until at most one N₂ threshold solver is active and at least 48 GiB of memory is available before starting a new block. A restarted worker resumes from completed block JSON files. A worker ships complete block logs and energies through the workstation collector. In a dedicated main checkout, `python -u publish.py LOCAL_WORKER_CURVE_DIRECTORY` collects results and publishes the updated indexes every five minutes while the checkout can reach the workers and GitHub.
