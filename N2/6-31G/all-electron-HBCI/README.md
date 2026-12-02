# N₂ all-electron HBCI in 6-31G

[Curve results](results.json) · [Grid, basis and state definitions](input.json)

The curve contains 92 extrapolated total energies including nuclear repulsion. At each of 23 bond lengths, the two lowest singlet A_g states and the two lowest triplet B₁ᵤ states are ordered by energy within their D₂h sector. Each state has an empirical uncertainty below 1 µEh. For comparisons, use `qualified_states[].extrapolated_total_Eh` and `estimated_uncertainty_Eh`. The single production grid is `distances_angstrom` in [input.json](input.json).

Each distance has its own directory with the geometry, RHF preparation output, Hamiltonian and its metadata, raw HBCI outputs, threshold measurements, sector fits and results. Each fit lists the threshold files it used. The measurement records the SHA-256 of its Hamiltonian. At [4.00 Å](R-4.00/results.json), independent [four-root calculations](R-4.00/four-root/) establish the energy and rank of the second state in each sector. The point index links those states to their source.

## Hamiltonians and selection

All 14 electrons are correlated in 18 spatial orbitals. The RHF calculation uses a Cholesky threshold of 1e-12. The archived nitrogen basis, MO coefficients and orbital irreps fix the orbital convention. HBCI uses the symmetry-projected integrals and spin projection. Determinant selection spans all 18 orbitals.

The variational selection threshold starts at 0.002 and halves at each level. Qualification starts at 3.90625e-6, the floor established by earlier reduced-basis calibration. Fixed-wavefunction deterministic Epstein–Nesbet PT2 is refined until the change is at most 0.02 µEh or screening is removed. A threshold file ending in `-pt2` records a tighter recomputation.

The reference is the zero-PT2 intercept of a linear fit to the last four variational energies against their signed PT2 corrections. Fits to the last three and preceding four levels measure stability. The empirical uncertainty is four times the sum of the fit spread and largest PT2 screening change across these five levels. Acceptance also checks spin and root matching across thresholds. The [direct overlap](qualified-tracking.json) and [atom-centered overlap](qualified-transported-tracking.json) tables report how well the qualified states can be followed between geometries. A fixed energy rank can change character.

## Provenance and reproduction

The original Hamiltonians and initial thresholds used Forte2 2026.11.2 at commit `8378e93380939a6c93ad1d647f6087845a8ff850` on spark-66ea. The long-bond extension used commit `692ae30049bebc71d5f1c4dc01f8bbbce596d751` on spark-6ad0. Both machines ran refinements. Later threshold records identify the execution host. The [production solver](threshold.py) invokes [initial Davidson basis recovery](davidson_recovery.py) for two-root singlet calculations.

From this directory, run `python3 summarize.py` to rebuild the point and curve indexes from the archived calculations, or `python3 monitor.py --published --once` to display them. The interactive console also supports live Spark monitoring. To repeat the calculations in a fresh directory, copy the production scripts, basis, input settings and per-point geometries. In the matching Forte2 environment run [prepare.py](prepare.py) with each distance, then [campaign.py](campaign.py), followed by `python check_endpoint.py` and `python check_endpoint.py --triplet` before summarizing. To reuse the archived Hamiltonians, copy them and skip preparation.
