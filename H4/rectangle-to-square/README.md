# H₄ rectangle-to-square distortion

Four neutral hydrogen atoms occupy (±0.70, ±L/2, 0) in ångström. The long side L decreases from 2.80 to 1.40 Å. The grid is finer near the square. The short side, atom order and x, y, z axes are fixed for both basis sets. [Grid definition](input.json)

Each geometry has four correlated electrons and all spatial orbitals active. Forte2 constructs Cholesky integrals with a threshold of 1e-12 Eh. The closed-shell RHF reference doubly occupies one ag orbital and one b2u orbital. At the square this specifies the rectangular-limit orbital choice. The RHF energy is reported separately from the spin-adapted FCI total energies and the nuclear repulsion.

Forte2 solves the two lowest roots in every populated D₂ₕ symmetry block for each spin multiplicity. Every archived eigenpair has an explicitly recomputed residual below 1e-8 Eh. The selected states are the lowest two by energy for each spin, including partners within 1e-8 Eh of the second root. Use (multiplicity, irrep, irrep_root) to follow symmetry-resolved adiabatic energies through changes of energy order. At the D₄ₕ square the labels refer to the same edge-aligned D₂ₕ subgroup as at the rectangles.

[6-31G results](6-31G/results.json) · [cc-pVDZ results](cc-pVDZ/results.json)

## Reproduction

Run `python scan.py 6-31G` followed by `python scan.py cc-pVDZ` in a Forte2 environment. The per-point directory contains the coordinates, solver output, results and compressed Hamiltonian. The latter stores the AO-to-MO coefficient matrix C, one-electron matrix h, two-electron array V in Forte2 physicists’ order, nuclear repulsion scalar_Eh and D₂ₕ orbital indices. The basis JSON files contain the Basis Set Exchange hydrogen shells and their provenance.

Run `python verify.py BASIS` in a Forte2 environment to rebuild the orbitals and integrals from the XYZ coordinates and diagonalize the resulting Hamiltonians. The small 6-31G blocks use dense spin-adapted diagonalization. The cc-pVDZ blocks use Davidson–Liu. [FCI driver](run.py) · [Verification](verify.py)

At the square, the lowest triplet is ³B₁g. The next triplet has degenerate B₂u and B₃u components. The index retains both, for five entries at the square and four at each rectangle. In 6-31G the singlet–triplet ground-state gap at the square is 0.013828300332 Eh. In cc-pVDZ it is 0.005080148523 Eh.
