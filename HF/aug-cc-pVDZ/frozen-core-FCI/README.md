# HF frozen-core FCI in aug-cc-pVDZ

[Curve results](results.json) · [Grid and target terms](input.json) · [H/F basis](basis.json)

The 51 distances from 0.60 to 4.50 Å match the HF/6-31G grid for direct comparison. The targets are the lowest ¹Σ⁺ and ¹Π valence branches in the selected C₂ᵥ blocks. Each geometry has a ground-state, single-root ¹A₁ CAS(8,5) reference spanning H 1s and F 2s/2p. Forte2 initializes the active space by atomic valence active space (AVAS) projection, optimizes the orbitals and semicanonicalizes by orbital space and irrep. The F 1s orbital is doubly occupied in CASSCF and frozen for FCI. The remaining eight electrons correlate in all 31 other spherical spatial orbitals.

[prepare.py](prepare.py) uses Cholesky integrals at 1e-12 and writes the XYZ coordinates, semicanonical orbitals, effective Hamiltonian, SHA-256 and Forte2 build provenance. RHF, CASSCF and nuclear repulsion energies are reported separately from the frozen-core scalar, which includes both the core electronic contribution and nuclear repulsion. Total energies are in hartree. The archives use chemists’ eightfold pair packing, documented in [the Be₂ dataset](../../../Be2/aug-cc-pVDZ/frozen-core-FCI/README.md). [verify.py](verify.py) reconstructs the CAS from the archived integrals and rediagonalizes it with Forte2’s dense spin-adapted Hamiltonian at every geometry. [Verification output](verify.out)

[solve.py](solve.py) diagonalizes the full spin-adapted space by symmetry with Harrison–Zarrabian and Davidson–Liu. Each completed block must have a directly evaluated residual below 1e-8 Eh. The index takes B1 for Π only when the B2 partner agrees within 1e-8 Eh. The two components count as one term. The singlet scan comprises 102 term energies from 153 symmetry blocks. Empty term lists indicate pending FCI energies. Previously completed triplet blocks are retained as raw records.

In a Forte2 environment run `python prepare_grid.py` to prepare missing points, then `python -u run_grid.py` to run missing FCI blocks. The queue begins at 0.95 Å, followed by 1.50 and 4.50 Å. Each spin and irrep has a separate raw log and JSON record. The dedicated workstation collector publishes completed blocks independently of the C₂ campaign.

The 0.95 Å singlet A₁ pilot used Forte2 `69ed51ce`. Subsequent HF jobs use PR 316 at `a654c171` after comparing the reduced-space energy and the full-space Hamiltonian action. Each block records its solver revision. [Timings and numerical checks](benchmarks/pr316/README.md)
