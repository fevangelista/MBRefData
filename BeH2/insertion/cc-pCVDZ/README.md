# BeH₂ insertion, all-electron cc-pCVDZ FCI

Be lies at the origin. The two hydrogens have Cartesian coordinates (0, ±(2.54 − 0.46R), R) in bohr. The path spans R = 0 to 4 bohr, with the z axis fixed as the twofold axis and the molecule in the yz plane. The linear endpoint uses this same C₂ᵥ subgroup. The hydrogen displacement in this formula is half the H–H distance. [Published path, Table 1](https://simons.hec.utah.edu/papers/88.pdf)

The calculation uses spherical cc-pCVDZ on Be and cc-pVDZ on H, for which the basis library has no core-valence entry. All six electrons and all 28 spatial orbitals participate in FCI. Each point uses Cholesky integrals with threshold 1e-12. The closed-shell orbital reference occupies two a₁ orbitals and one b₂ orbital. Its constrained RHF total energy and the nuclear repulsion are recorded separately.

The spin-adapted Forte2 Harrison–Zarrabian solver requests the lowest four ¹A₁ roots and four ³A₁ roots. Each energy includes the nuclear repulsion. A fresh Hamiltonian application checks each residual against 1e-8 Eh. For every root the eigenvalues of the spin-summed one-particle density matrix are stored in descending order. They must sum to six and lie between zero and two to numerical tolerance. Root numbers denote adiabatic energy order within spin and symmetry.

The initial grid spacing is 0.20 bohr. After evaluating it, the driver adds points spaced by 0.05 bohr within 0.20 bohr of each spin's smallest sampled root-1-to-root-2 gap. It repeats with 0.01-bohr spacing within 0.05 bohr of the updated minima. Both spin blocks are evaluated at the union of those points. The index reports sampled minima and all three adjacent gaps for each spin.

[Curve and occupations](results.json) · [Grid options](input.json) · [Basis shells](basis.json) · [Calculation input](run.py) · [Refinement and indexing](grid.py)

Run `python run.py R` with the Forte2 environment and redirect output to the geometry's `run.out`. Each completed point contains its geometry, effective Hamiltonian, orbital coefficients and labels, raw output, spin-resolved records, and combined results. The Hamiltonian stores the nuclear repulsion in scalar_Eh, core one-electron matrix in h, and two-electron integrals in Forte2 physicists’ order in V. Run `python grid.py` to rebuild the index and list outstanding coordinates in hundredths of a bohr.

## Refined gaps

The completed scan contains 46 geometries and 368 state energies. The smallest sampled ¹A₁ root-1-to-root-2 gap is 0.039939543181 Eh at R = 2.84 bohr. The corresponding ³A₁ gap is 0.013336673998 Eh at R = 3.03 bohr. Both minima have computed neighbors on each side at 0.01-bohr spacing. [Singlet minimum](R-2.84/results.json) · [Triplet minimum](R-3.03/results.json)

## Curves and natural occupations

[Energy curves (PDF)](energy-curves.pdf) · [Natural occupations (PDF)](natural-occupations.pdf) · [Plotting script](plot.py)

The dashed line in each panel marks the minimum sampled gap between the two lowest roots of that spin. Occupation labels give the rank of a spin-summed natural occupation at each geometry. All 28 are shown. Lines connect calculated points.
