# Forte2 PR #326 on the four N₂ singlet failures

[PR revision 663bd1d2](https://github.com/evangelistalab/forte2/commit/663bd1d2a1e6d6f2ff8d760871e5af478bc06222) · [Numerical results](results.json) · [Production options](../../README.md)

The archived failures occurred before the first Hamiltonian application in HBCI cycle 4. The molecular replays use the original all-electron N₂/6-31G Hamiltonians, both singlet Ag roots, four OpenMP threads, one BLAS thread and the original selection, energy and residual thresholds. The modified Davidson Python module runs on top of the production Forte2 installation on each Spark. The SHA-256 of that module is recorded for every replay. The campaign's initial-basis recovery hook is disabled.

| R (Å) | Original cycle-4 dimension | Original absolute overlap | PR molecular replay | Independent PR Gram defect | Largest cycle-4 energy difference (Eh) |
|---:|---:|---:|---|---:|---:|
| [1.70](R-1.70/results.json) | 19,476,740 | 1.16e-11 | cycle 4 converged | 2.22e-15 | 3.84e-12 |
| [1.80](R-1.80/results.json) | 26,963,421 | 1.48e-11 | cycle 4 converged | 1.78e-15 | 2.26e-12 |
| [2.50](R-2.50/results.json) | 22,610,740 | 1.06e-11 | cycle 4 in progress | 1.44e-15 | pending |
| [4.00](R-4.00/results.json) | 22,202,925 | 1.42e-11 | cycle 3 in progress | pending | pending |

At cycle 4 the driver also applies NumPy's original reduced QR and unblocked overlap check to the same fresh guesses, with the production basis strides. It then resets the basis before calling the PR solver. At the first Hamiltonian application of each cycle the observer independently sums the two-column Gram matrix using extended-precision products in chunks and compensated combination of the chunk sums. The replay records the first successful physical Hamiltonian application and both converged cycle-4 variational energies. Energy differences use the original campaign's cycle-4 energies printed to 12 decimal places in the following cycle's selection table. The tight replay stops after this Davidson block.

The 2.50 Å control used two OpenMP threads. The other controls used four. At selection threshold 0.002 all four molecular controls completed the full HBCI and deterministic PT2 protocol. The largest difference across eight variational energies was 2.48e-12 Eh (rounded up) and the largest corrected-energy difference was 1.12e-8 Eh (rounded up). All 13 tests in the PR's Davidson test file passed locally. In the separate synthetic long-tail startup test, the original check failed at all four historical dimensions. The PR reached the first sigma callback in all four, with a maximum independently measured Gram defect of 1.27e-13 (rounded up). [Stress-test output](startup.out) · [Davidson tests](pytest.out)

## Reproduction

Use the [pinned Davidson module](https://github.com/evangelistalab/forte2/blob/663bd1d2a1e6d6f2ff8d760871e5af478bc06222/forte2/helpers/davidsonliu.py) as `davidsonliu_pr.py` alongside `replay.py`. Stage the campaign's `N2/6-31G/all-electron-FCI/input.json`, the four geometry-specific Hamiltonians, and `all-electron-HBCI/{threshold.py,grid.py}` under that directory using their original relative paths. Remove the conditional call to `enable_initial_basis_recovery` in the staged threshold driver. The PR solver is the sole orthogonalizer. Use separate output directories from production.

Run `python -u replay.py 1.70 control` for the 0.002 energy control and `python -u replay.py 1.70 full` for the original threshold. Repeat for 1.80, 2.50 and 4.00. Run `python -u startup.py` on a Spark with single-threaded BLAS for the separate long-vector test. The two source builds used for native molecular operations were 8378e933 (spark-66ea) and 692ae300 (spark-6ad0).
