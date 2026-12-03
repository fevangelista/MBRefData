# MBRefData

Reference electronic-structure calculations. Each dataset includes a machine-readable results index, the calculation settings and inputs, and the original program outputs.

- [N₂ all-electron HBCI in 6-31G](N2/6-31G/all-electron-HBCI/README.md)
- [C₂ all-electron FCI in 6-31G, 43 geometries](C2/6-31G/all-electron-FCI/curve/README.md)
- [C₂ 6-31G HBCI crossing survey](C2/6-31G/crossing-survey-HBCI/README.md)
- [C₂ all-electron HBCI calibration in 6-31G](C2/6-31G/all-electron-HBCI/README.md)
- [HF all-electron FCI in 6-31G](HF/6-31G/all-electron-FCI/README.md)

Each geometry in the results indexes and per-geometry results carries two energies in hartree, shared by its states. `nuclear_repulsion_Eh` is the internuclear Coulomb energy at that geometry. `rhf_total_energy_Eh` is the total restricted Hartree–Fock energy of the calculation that supplied the orbitals, including nuclear repulsion. The reported correlated total energies also include nuclear repulsion.
