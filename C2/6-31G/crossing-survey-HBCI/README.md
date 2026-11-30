# C₂ crossing survey in 6-31G

This survey guides placement of the full-CI grid. It correlates all 12 electrons in 18 spatial orbitals. The [results index](results.json) records exploratory gaps in hartree for the crossing survey and its extension to the complete 42-point grid. The [state-energy plot](c2-states.png) ([vector PDF](c2-states.pdf)) shows the tightest available HBCI + PT2 energies on the requested grid. Its two upper panels use separate energy scales. Hollow markers preserve raw Ag energies where term assignments are unresolved. The Πu curve shows the low B2u candidate when its spin diagnostic passes. The [crossing plot](crossings.png) shows both signed gaps and marks the proposed grid points along each axis. Each source JSON has a matching raw Forte2 output. It contains the RHF energy, variational and deterministic EN-PT2 corrected energies, determinant counts, spin expectation values, and the calculated rotation matrices. Distances are in ångström.

## Calculation

The two carbons lie on the z axis at ±R/2. The input uses the [archived carbon 6-31G basis](../all-electron-FCI/carbon-6-31g.json), RHF with fixed closed-shell occupations (4 Ag, 4 B1u, 2 B2u, and 2 B3u electrons), and Cholesky threshold 1e-12. Orbitals remain active after the RHF step. At 0.80 and 0.90 Å the survey used a tighter Cholesky threshold of 1e-14 to pass the same symmetry-forbidden integral check. The three Ag roots share one selected space, the two B1g roots share a second, and B2u supplies a low ungerade singlet candidate. Seeds include single and double excitations from the RHF determinant. Each run uses the selection threshold in its filename and evaluates deterministic EN-PT2 at 1e-6 Eh. The quoted gaps use E(var) + E(PT2). These calculations have no reference-energy uncertainty qualification.

The [driver](survey.py) was run locally on Apple M1 Max with [Forte2 revision 6931265e](https://github.com/evangelistalab/forte2/commit/6931265ecec53de16d1c628c6b0e29c904803c35), two OpenMP threads and one requested BLAS thread. For example, from this directory run

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -u survey.py 1.825 --epsilon 0.00025 > R-1.825-eps-0.00025.out
python summarize.py
```

To regenerate the state-energy figure, run `python summarize.py` followed by `python plot_states.py`. The bottom panels compare calculations at a common selection threshold within each panel.

## State assignment

A +90° rotation around z sends px to py and py to −px. The driver maps the rotation from AOs to canonical MOs, verifies the signed permutation numerically, rotates each occupied spin string with fermionic reorder signs, and evaluates the rotation in the calculated CI root space. In the target low gerade manifold the Ag component of Δ has eigenvalue −1 and the Σ terms have +1. B1g supplies an independent Δ partner. The B2u calculation samples one Πu component for comparison with the gerade ordering.

For a scouting gap the index requires two Ag Σ candidates, an Ag Δ candidate and one matching B1g Δ component within 1 mEh. It requires absolute rotation expectation at least 0.9 and |⟨S²⟩| at most 0.02 for these candidates. These are exploratory assignment cutoffs. Across the six grid points from 2.75 through 4.00 Å, the coarse calculations leave the gerade term assignments unresolved. The underlying raw roots and diagnostics remain available. See the [FCI grid](../all-electron-FCI/README.md) for the production acceptance and tracking plan.
