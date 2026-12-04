# Forte2 PR 316 on the HF 0.95 Å Hamiltonian

The baseline is the build used for the production pilot, `69ed51ce`. The second build is the [PR head](https://github.com/evangelistalab/forte2/pull/316), `a654c171`. Both run on spark-6ad0, pinned to cores 15–18, with four OpenMP threads, one OpenBLAS thread, the Harrison–Zarrabian builder and the same 1,024 MB builder setting. The production pilot was also running on this host. Each reported wall time is a single observation.

The reduced calculation retains the first 16 correlated orbitals in their archived order and all eight correlated electrons. It times the full singlet A₁ solve, including a fresh residual check. The full-size calculation uses all 31 correlated orbitals and times one Hamiltonian application to the same normalized pseudorandom determinant vector on each build. It compares all output coefficients. The full-size timing excludes setup, random-vector generation and disk I/O. Reduced-space energies are for code comparison only.

Run the following from a scratch directory, with `SCRIPT` set to the absolute path of [compare.py](compare.py) and the two Python executable paths set in `BASE` and `PR`. The full-size comparison writes a roughly 2 GB NumPy file in the scratch directory.

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
taskset -c 15-18 "$BASE" "$SCRIPT" 16 energy base
taskset -c 15-18 "$PR" "$SCRIPT" 16 energy pr
taskset -c 15-18 "$BASE" "$SCRIPT" 31 sigma base
taskset -c 15-18 "$PR" "$SCRIPT" 31 sigma pr
```

| Test | Baseline | PR 316 | Speedup | Numerical agreement |
|---|---:|---:|---:|---|
| 16-orbital FCI solve and residual | 20.09 s | 3.19 s | 6.29× | ΔE = 1.42e-14 Eh |
| 31-orbital Hamiltonian application | 852.06 s | 82.23 s | 10.36× | ‖Δ(Hv)‖₂ = 1.29e-14 Eh |

The full-size vector has 247,513,357 coefficients. Full-curve throughput also depends on Davidson iterations, spin, symmetry and geometry. [Measured results](results.json)
