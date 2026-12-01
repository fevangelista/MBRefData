# C₂ all-electron FCI in 6-31G

[Options and distances](input.json) · [42 geometries in XYZ format](grid.xyz) · [Singlet state-energy plot](../crossing-survey-HBCI/c2-states.png) · [Results and feasibility index](results.json) · [Full-space timing](pilot/README.md) · [HBCI crossing survey](../crossing-survey-HBCI/results.json)

The [FCI production curve](curve/README.md) includes 43 geometries and 172 target energies. The eight well points have priority in the queues. [Production results](curve/results.json)

The original 42-point grid covers 0.80–4.00 Å. Each XYZ frame places the two carbons on the z axis at ±R/2. The production target is the nonrelativistic clamped-nuclei Hamiltonian with all 12 electrons active in all 18 spatial orbitals, spherical 6-31G, and Cholesky integrals at 1e-12. The [carbon basis](carbon-6-31g.json) is archived from Basis Set Exchange. The timing pilot and selected-CI survey document how the production grid was chosen.

## Why these distances

- **Short bond and equilibrium.** Points at 1.20, 1.24 and 1.25 Å cover the well. The 1.30, 1.325, 1.335 and 1.35 Å points cover the crossing of B′ ¹Σg⁺ with B ¹Δg. In the full-basis HBCI scout at selection threshold 5e-4, E(Δ) − E(B′) changes from +1.175 mEh at 1.30 Å to −0.850 mEh at 1.35 Å. The inner pair narrows that sign change to 1.325–1.335 Å (+0.076 and −0.313 mEh).
- **The X ¹Σg⁺ and B ¹Δg crossing.** At selection threshold 2.5e-4, E(Δ) − E(X) is +0.287 mEh at 1.810 Å and −0.370 mEh at 1.825 Å. At 1.815 and 1.820 Å the gaps are +0.051 and −0.168 mEh. The B1g partner agrees with the Ag Δ component within 3.4 µEh at all four points. The production grid includes 1.810, 1.815, 1.820 and 1.825 Å. Exact calculations should first verify the sign change and then refine the bracket by bisection if a crossing location is required.
- **The two Σ states.** The same survey finds a B′–X gap close to 10 mEh at 1.80 Å. The two adiabatic Σ states can exchange configuration character at an avoided crossing. The grid samples both sides from 1.60 through 1.90 Å.
- **Dissociation.** From 2.50 to 4.00 Å the spacing is 0.25 Å. Low term splittings shrink and the exploratory selected-CI spin diagnostics deteriorate. Keep near-degenerate roots grouped until spin, angular symmetry and residuals resolve their identities.

The published 6-31G* FCI curves place the X–B crossing around 1.7 Å and the closest approach of the two Σ states around 1.6 Å. They motivated the survey. The sign brackets above were measured specifically for the unpolarized 6-31G Hamiltonian. [Abrams and Sherrill, J. Chem. Phys. 121, 9211 (2004)](https://repository.gatech.edu/server/api/core/bitstreams/d98f3289-ca0d-488c-87a6-5bd0e6d665a2/content)

## States and acceptance

Start with three spin-adapted singlet Ag roots, two B1g roots to identify the Δ partner, and one B2u root for A ¹Πu. Check the degenerate B3u partner of Πu at anchors. The singlet manifold includes an ungerade Π term below B ¹Δg around equilibrium. For example, at 1.25 Å the scout places Πu about 44 mEh below Δg. A global singlet ranking would require surveying additional irreps and expanding the root counts where needed.

Record energy rank, spectroscopic term, and ⟨S²⟩ separately. Apply the quarter-turn around z to distinguish Σ and Δ in Ag. Diagonalize its projection in a numerically degenerate root subspace and match the Δ energy to B1g. A quarter-turn resolves angular momentum modulo four. Where higher angular momenta could share a signature, use Lz² or a second axial rotation before assigning a term. Check that the manifold is complete, adding roots if a partner is missing. Track the two Σ states with neighboring-geometry CI overlaps constructed using the AO cross overlap, reporting both adiabatic energy order and configuration character. At unresolved degeneracy report subspace overlaps. For production require converged energies, independent residual norms at most 1e-8 Eh and consistent spin and spatial labels. Request tighter residuals if the gap under study approaches their scale.

## Staged FCI calculation

Start at 1.25, 1.325, 1.335, 1.810, 1.825, 2.50 and 4.00 Å. At the crossing anchors prioritize Ag and B1g. Complete a converged multi-root block before projecting a full-curve wall time. The [timing pilot](pilot/README.md) applies the actual Hamiltonian in 43,114,512 Ag determinants and 9,023,056 singlet Ag configuration state functions. The corresponding all-electron N₂ singlet Ag calculation has 25,099,184 CSFs. For C₂ a double-precision Ag vector takes 68.84 MiB. A three-root Davidson solve with six basis vectors per root reserves about 3.63 GiB for its basis, sigma and residual arrays combined, in addition to determinant lists, spin couplings, and integral-builder workspace.

On the 64 GiB M1 Max, one full singlet Ag H·v took 515 s with Harrison–Zarrabian and 629 s with Knowles–Handy. Peak memory was 13.5–13.7 GiB. Selected exact anchors are feasible. Budget the 42-geometry, multi-sector calculation as a multi-day campaign, with the first converged block used to calibrate throughput on the production hardware.
