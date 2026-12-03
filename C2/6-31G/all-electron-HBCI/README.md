# C₂ all-electron HBCI in 6-31G

The production FCI workers are paused. The HBCI calibration uses the same [43-point grid, four singlet targets](../all-electron-FCI/curve/input.json) and archived all-electron Hamiltonians. Results at 1.25 Å can be compared directly to [all four FCI terms](../all-electron-FCI/curve/R-1.25/results.json).

[Calibration results](results.json) list energy errors in hartree. Each threshold has a raw solver log and a JSON measurement. The pilot jointly selects three Ag roots, two B1g roots and one root each in B2u and B3u, with deterministic fixed-wavefunction EN-PT2 refined to a screening change of at most 0.02 µEh or zero screening. Comparisons use the corresponding FCI energy rank within each irrep. At five levels the index also gives a four-point zero-PT2 intercept, its error against FCI and an empirical uncertainty estimated from fit stability and screening. These rank comparisons are for calibration. Qualifying the 43-point curve requires term tracking through the crossings and verification of the 1 µEh target.

Run `python pilot.py DISTANCE EPSILON` in the Forte2 environment for a completed FCI geometry and capture stdout in its threshold log. Run `python summarize.py` to update the calibration index.

## Refinement and production

Both Sparks were rebuilt from Forte2 main at `69ed51cef0ec4a3c4dac3bc70500d681bb25beb3` (2026.12.3). Each passed 57 Davidson and selected-CI regression tests, with one skipped. The staged campaign reads the existing 43-point FCI grid and the same 43 Hamiltonians. Threshold files record their Hamiltonian SHA-256, revision, host, energies, spin expectations and PT2 screening history.

[The coordinator](campaign.py) first refines 1.25 Å. It then applies the same adaptive rule independently at 1.20, 1.30 and 1.40 Å. Only after all four FCI geometries pass does it divide the 39 remaining distances between the Sparks. A control requires absolute errors strictly below 1 µEh for both the zero-PT2 extrapolate and latest HBCI+PT2 energy of every term. At other points the uncertainty is empirical. The maximum allowed selection threshold is set by the 1.25 Å calibration. Each geometry can refine further.

[The protocol](protocol.py) uses five consecutive halved thresholds from the rebuilt code. It estimates uncertainty as four times the sum of the intercept spread and the largest PT2 screening change. The extrapolate uses the newest four points, with the preceding four and newest three as checks. Each term must have estimated uncertainty below 1 µEh. The independently computed Π and Δ component splittings must also be below 1 µEh. Axial weights of at least 0.90 and spin expectations within 0.02 of singlet identify candidates before fitting. The final measurement requires spin expectations within 1e-5 for all four terms and both partners. Extra roots are requested if a block omits a required term. The first two rebuilt 1.25 Å pilot measurements use archived FCI ranks, and the tighter measurements and other geometries use independent angular assignments.

Run `python -u campaign.py` on the workstation with NumPy, SSH access to both hosts and a clean main checkout. The coordinator resumes from saved measurements, checks hashes, archives the raw logs and updates GitHub. The original five-threshold calibration remains in Git history and its raw measurements remain in the 1.25 Å directory.
