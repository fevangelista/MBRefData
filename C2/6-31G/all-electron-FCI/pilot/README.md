# C₂ full-CI feasibility measurement

At 1.25 Å, the timing driver prepares the symmetry-resolved, spin-adapted Forte2 FCI space and applies H to one seeded, normalized dense vector. The run includes all 12 electrons and all 18 spatial orbitals in the archived [6-31G Hamiltonian](hamiltonian.npz). This benchmarks the operation repeated by the Davidson eigensolver. Each raw output contains the program input and execution log. The [results](results.json) include elapsed time, peak process memory, requested thread counts, Hamiltonian hash, and space dimensions. The FCI eigenpair list is empty.

The machine was an Apple M1 Max with 64 GiB unified memory. The runs used [Forte2 revision 6931265e](https://github.com/evangelistalab/forte2/commit/6931265ecec53de16d1c628c6b0e29c904803c35), four OpenMP threads, one requested BLAS thread and a 2048 MiB CI-builder memory setting. RHF and the Cholesky integrals use the options in [the grid input](../input.json). The archive stores the nuclear repulsion, one- and two-electron integrals, orbital coefficients and orbital irreps. Knowles–Handy and Harrison–Zarrabian use the same archive and random vector. Each time is for the first application, including any first-use setup in the kernel. The runs overlapped briefly with each other and with small HBCI survey jobs. Comparisons across machines require a new timing.

| Algorithm | Full-space setup (s) | First H·v (s) | Peak process memory (GiB) |
| --- | ---: | ---: | ---: |
| Harrison–Zarrabian | 29.4 | 514.6 | 13.65 |
| Knowles–Handy | 19.2 | 629.2 | 13.46 |

Both applied-vector norms were 39.19029625816 Eh. At these measured first-application rates, 50 vector applications would take about 7.1–8.7 hours for one block. This illustrates the cost scale. Iteration count, block size, warm-kernel performance and Spark throughput remain unmeasured.

From this directory run

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -u time_sigma.py --algorithm kh > time_sigma.out 2>&1
python -u time_sigma.py --algorithm hz > time_sigma-hz.out 2>&1
python summarize.py
```

The dimension count groups alpha and beta strings by their D₂h products. For each irrep, subtracting the Mₛ = 1 determinant count from the Mₛ = 0 count gives the number of singlet configuration state functions. The Ag count is independently verified against Forte2's actual spin-adapted basis. The reported peak memory covers the one-vector experiment. A full Davidson solve also stores trial vectors, sigma vectors, and residuals.
