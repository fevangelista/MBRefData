# C₂ all-electron HBCI in 6-31G

The production FCI workers are paused. The HBCI calibration uses the same [43-point grid, four singlet targets](../all-electron-FCI/curve/input.json) and archived all-electron Hamiltonians. Results at 1.25 Å can be compared directly to [all four FCI terms](../all-electron-FCI/curve/R-1.25/results.json).

[Calibration results](results.json) list energy errors in hartree. Each threshold has a raw solver log and a JSON measurement. The pilot jointly selects three Ag roots, two B1g roots and one root each in B2u and B3u, with deterministic fixed-wavefunction EN-PT2 refined to a screening change of at most 0.02 µEh or zero screening. Comparisons use the corresponding FCI energy rank within each irrep. At five levels the index also gives a four-point zero-PT2 intercept, its error against FCI and an empirical uncertainty estimated from fit stability and screening. These rank comparisons are for calibration. Qualifying the 43-point curve requires term tracking through the crossings and verification of the 1 µEh target.

Run `python pilot.py DISTANCE EPSILON` in the Forte2 environment for a completed FCI geometry and capture stdout in its threshold log. Run `python summarize.py` to update the calibration index.
