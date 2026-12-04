# Be₂ frozen-core FCI in aug-cc-pVDZ

[Curve results](results.json) · [Grid and target terms](input.json) · [Beryllium basis](be-basis.json)

The four spin-free curves follow the lowest roots of the selected symmetry sectors. The terms are X ¹Σg⁺, (1) ¹Πg, (1) ³Σu⁺ and (1) ³Πg. The two real components of each Πg term share a single entry in the curve index. These labels follow fixed symmetries through changes in the energy ordering. Energies include nuclear repulsion and are given in hartree. Distances are in ångström.

## Sampled minima

The 22 coarse points and 21 refinement points give 172 term energies. The lowest sampled energies are:

| Term | Distance (Å) | FCI total energy (Eh) |
|---|---:|---:|
| X ¹Σg⁺ | 2.60 | −29.2353587800 |
| (1) ¹Πg | 2.00 | −29.1666974495 |
| (1) ³Σu⁺ | 2.15 | −29.1977603967 |
| (1) ³Πg | 2.05 | −29.1926411894 |

The finite-basis X ¹Σg⁺ curve has a second, shallower local minimum at 4.00 Å (−29.2347639457 Eh). Each panel measures energy relative to its own lowest sampled value.

![Four frozen-core FCI curves for Be₂](curve.png)

## Orbital reference and FCI

The bond lies along z. Forte2 uses spherical aug-cc-pVDZ (Basis Set Exchange) and Cholesky integrals with threshold 1e-12. A symmetry-restricted RHF calculation supplies the initial orbitals. In the ground-state, single-root ¹Ag CAS(4,8), the Be 1s gerade and ungerade combinations are doubly occupied. The full-valence active space comprises two Ag, two B1u, one B2g, one B3g, one B2u and one B3u orbital. Forte2 optimizes the orbitals for this singlet and semicanonicalizes the final inactive, active and external spaces by irrep. All four FCI terms use the same two frozen CASSCF core orbitals at each distance.

FCI includes all four remaining electrons and all 44 remaining spatial orbitals. Forte2 uses spin-adapted configuration state functions, the Harrison–Zarrabian Hamiltonian application and Davidson–Liu diagonalization. Each energy must pass a fresh Hamiltonian application with residual norm below 1e-8 Eh. The two independently solved B2g and B3g components of each Πg term must agree to 1e-8 Eh. The term assignment also checks for determinant weight from purely σ orbitals (Σ⁺) or one π orbital with otherwise σ occupations (Π). The stored weight covers up to 300 leading determinants.

## Reproduction and files

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python scan.py` in the Forte2 environment. Set `BE2_WORKERS` to run multiple distances concurrently. The coarse grid uses 0.20 Å spacing. The driver fills both neighboring intervals of each sampled local minimum with 0.05 Å spacing. One-sided minima at a scan boundary receive finer sampling in the adjacent interval.

Each geometry directory contains the input coordinates, solver output, results and a SHA-256-identified NumPy Hamiltonian archive. `C` contains all 46 semicanonical orbitals in the original AO basis. Orbital indices are zero-based. `h` includes the frozen-core Coulomb and exchange potential. `scalar_Eh` includes the nuclear repulsion and the frozen-core electronic energy. The per-point results list the nuclear repulsion, RHF and ground-state CASSCF total energies separately.

The archive stores eightfold-packed two-electron integrals in chemists’ order. Orbital pairs and pair-pairs use NumPy lower-triangle ordering, retaining pair-pairs of equal D₂h product symmetry. [verify.py](verify.py) reconstructs the active block, rediagonalizes it with Forte2’s dense spin-adapted Hamiltonian and checks the CASSCF reference energy at every point. At 2.60 Å it rediagonalizes the full frozen-core Hamiltonian in the selected spin and symmetry sectors for all four terms. [Verification output](verify.out)
