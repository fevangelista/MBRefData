# HF all-electron FCI in 6-31G

[Term energies](results.json) · [Bond lengths and convergence settings](input.json) · [Archived H/F basis](basis.json)

The four curves are the lowest ¹Σ⁺, ¹Π, ³Σ⁺ and ³Π valence terms in this basis, defined by multiplicity and axial symmetry at each distance. These are the four spin-free terms associated with the neutral H(²S) + F(²P) dissociation channel. Each Π term contributes one energy to the index. Both real components are retained in the point results. Energies include nuclear repulsion and are in hartree. The model omits spin–orbit coupling.

The bond lies along z. The full CI space contains all ten electrons and all eleven spatial orbitals, including the fluorine 1s core. The finite 6-31G basis has only s and p functions on fluorine and s functions on hydrogen. The basis JSON was exported with Basis Set Exchange 0.12. The Forte2 RHF uses fixed C₂ᵥ occupations, a Cholesky tolerance of 1e-12, and energy and density tolerances of 1e-12 and 1e-9. The archived MO Hamiltonian reproduces the RHF total energy within 1e-9 Eh.

Forte2 diagonalizes spin-adapted singlet and triplet A₁, B₁ and B₂ blocks independently using Harrison–Zarrabian and Davidson–Liu. The calculated axial angular-momentum weights verify the Σ assignment in A₁ and the Π assignments in B₁ and B₂. Each accepted assignment requires a lower bound above 0.90 on the corresponding weight. The two Π components must agree within 1e-8 Eh. The index uses B₁ for Π. The energy convergence threshold is 1e-10 Eh, and a fresh Hamiltonian application must give a residual norm at most 1e-8 Eh.

Each point directory holds the geometry, Hamiltonian, raw output and results with the Forte2 revision, Hamiltonian SHA-256, component energies, axial weights and verified residual norms. To reproduce the curve in a clean copy, retain the production scripts, input settings, basis JSON and the repository's C₂ angular-momentum helper. Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python grid_run.py` in the Forte2 environment. The driver reuses completed points and checks their Hamiltonian hashes before building the index.

An independent PySCF 2.13.0 calculation at 0.95, 3.25 and 4.00 Å recomputed the integrals and all four energies. The largest absolute difference across the twelve comparisons was 0.016 µEh. The independently computed spin expectations were 0 and 2 for the singlets and triplets, respectively. [Verification inputs](verify.py) · [Verification output](verify.out)

The 51-point grid spans 0.60–4.50 Å. The 0.05 Å well-region grid is supplemented at 0.92, 0.94 and 0.96 Å. Long-bond refinements cover 3.10–4.10 Å in 0.05 Å steps. The sampled minima occur at 0.95 Å (¹Σ⁺), 3.55 Å (¹Π), 3.95 Å (³Σ⁺) and 3.30 Å (³Π). The shallow excited-state minima are properties of these finite-basis curves. Individual points record the local Forte2 checkout revision, either 4f1670d7 or 2e9ce174.
