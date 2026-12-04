# Independent FCI solver check at R = 2.60 bohr

PySCF 2.13.0 rediagonalizes the archived Forte2 Hamiltonian in C₂ᵥ symmetry at insertion coordinate 2.60 bohr. The comparison uses four A₁ roots per spin, PySCF's singlet solver and its spin-penalty triplet solver with Mₛ = 1. The PySCF Davidson energy convergence parameter is 5e-12 Eh. Both programs use the same orbitals, one- and two-electron integrals and nuclear scalar.

Run `python verify.py ..` from this directory. Each line in the output gives multiplicity, one-based root, PySCF minus Forte2 energy in Eh, and the largest absolute difference between their 28 sorted spin-summed natural occupations, in electrons. The program requires every requested root to converge. [Reference energies and occupations](../results.json)
