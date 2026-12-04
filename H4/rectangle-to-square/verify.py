"""Cross-check the two lowest energies of each spin with independent, direct PySCF integrals."""
import json
from pathlib import Path
import sys

import basis_set_exchange as bse
import numpy as np
import pyscf
from pyscf import ao2mo, fci, gto, scf

root = Path(__file__).resolve().parent
cfg = json.loads((root/"input.json").read_text())
basis = sys.argv[1]
folder = root / basis
source = json.loads((folder/"basis.json").read_text())
shells = gto.basis.parse(bse.writers.write_formatted_basis_str(source,"nwchem"))
points = []
for long_side in cfg["long_side_angstrom"]:
    dest = folder/f"L-{long_side:.3f}"
    result = json.loads((dest/"results.json").read_text())
    xyz = "\n".join((dest/"geometry.xyz").read_text().splitlines()[2:])
    atoms = [("H", np.array(line.split()[1:], dtype=float)/0.529177210903) for line in xyz.splitlines()]
    mol = gto.M(atom=atoms, basis={"H":shells}, unit="Bohr", verbose=0)
    # All orbitals are active, so any orthonormal orbital basis is sufficient.
    C = scf.addons.canonical_orth_(mol.intor("int1e_ovlp"))
    h = C.T @ scf.hf.get_hcore(mol) @ C
    eri = ao2mo.kernel(mol,C)
    errors = []
    for mult, electrons in [(1,(2,2)), (3,(3,1))]:
        solver = fci.direct_spin0.FCI() if mult == 1 else fci.direct_spin1.FCI()
        solver.conv_tol = 1e-12
        solver.max_cycle = 200
        energies, vecs = solver.kernel(h,eri,len(C),electrons,nroots=4,ecore=mol.energy_nuc())
        assert np.all(solver.converged)
        spin = [solver.spin_square(v,len(C),electrons)[0] for v in vecs]
        exact = sorted(e for e,s2 in zip(energies,spin) if abs(s2-(mult**2-1)/4)<1e-6)
        selected = [s["total_energy_Eh"] for s in result["states"] if s["multiplicity"]==mult]
        assert len(exact)>=len(selected)
        errors.extend(abs(np.array(selected)-exact[:len(selected)]))
    err=float(max(errors))
    assert err < 1e-8, (long_side,err)
    print(basis,long_side,err,flush=True)
    points.append(dict(file=f"{dest.name}/results.json",long_side_angstrom=long_side,
                       short_side_angstrom=cfg["short_side_angstrom"],nuclear_repulsion_Eh=result["nuclear_repulsion_Eh"],
                       rhf_total_energy_Eh=result["rhf_total_energy_Eh"],states=result["states"],
                       max_pyscf_difference_Eh=err))
(folder/"results.json").write_text(json.dumps(dict(basis=basis,pyscf_version=pyscf.__version__,points=points),indent=2)+"\n")
