# MBRefData

Reference electronic-structure calculations. Each dataset includes a machine-readable results index, the calculation settings and inputs, and the original program outputs.

- [33 first-row diatomics, all-electron double-zeta HBCI spectroscopy](diatomics-2021/cc-pCVDZ/README.md)
- [N₂ all-electron HBCI in 6-31G](N2/6-31G/all-electron-HBCI/README.md)
- [C₂ all-electron FCI in 6-31G, 43 geometries](C2/6-31G/all-electron-FCI/curve/README.md)
- [C₂ 6-31G HBCI crossing survey](C2/6-31G/crossing-survey-HBCI/README.md)
- [C₂ all-electron HBCI calibration in 6-31G](C2/6-31G/all-electron-HBCI/README.md)
- [HF all-electron FCI in 6-31G](HF/6-31G/all-electron-FCI/README.md)
- [HF frozen-core FCI in aug-cc-pVDZ on ground-state CAS(8,5) orbitals](HF/aug-cc-pVDZ/frozen-core-FCI/README.md)
- [H₄ rectangle-to-square all-electron FCI in 6-31G and cc-pVDZ](H4/rectangle-to-square/README.md)
- [BeH₂ insertion, all-electron cc-pCVDZ FCI for four singlet and four triplet A₁ states](BeH2/insertion/cc-pCVDZ/README.md)
- [Be₂ frozen-core FCI in aug-cc-pVDZ on ground-state CAS(4,8) orbitals](Be2/aug-cc-pVDZ/frozen-core-FCI/README.md)

Each geometry in the results indexes and per-geometry results records the nuclear repulsion and reference energies in hartree. `nuclear_repulsion_Eh` is the internuclear Coulomb energy at that geometry. `rhf_total_energy_Eh` is the total restricted Hartree–Fock energy including nuclear repulsion. Datasets using CASSCF orbitals also record the corresponding total energy in `casscf_total_energy_Eh`. The reported correlated total energies also include nuclear repulsion.
