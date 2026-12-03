"""Compare four terms at three distances using independent PySCF integrals and FCI."""
import json
from pathlib import Path
from pyscf import gto,scf,fci,ao2mo,symm
root = Path(__file__).resolve().parent

for r in (.95,3.25,4.):
    mol=gto.M(atom=f'H 0 0 0; F 0 0 {r}',basis='6-31g',symmetry='C2v',verbose=0)
    hf=scf.RHF(mol).run(conv_tol=1e-13)
    mo=hf.mo_coeff
    orb=symm.label_orb_symm(mol,mol.irrep_id,mol.symm_orb,mo)
    h=mo.T@hf.get_hcore()@mo
    eri=ao2mo.kernel(mol,mo)
    states=json.loads((root/f'R-{r:g}'/'results.json').read_text())['terms']
    for state in states:
        singlet=state['multiplicity']==1
        solver=(fci.direct_spin0_symm if singlet else fci.direct_spin1_symm).FCI(mol)
        solver.orbsym=orb
        solver.wfnsym=state['irrep']
        nelec=(5,5) if singlet else (6,4)
        e,v=solver.kernel(h,eri,11,nelec,ecore=mol.energy_nuc(),tol=1e-13,max_cycle=250)
        assert solver.converged
        s2=solver.spin_square(v,11,nelec)[0]
        diff=e-state['total_energy_Eh']
        print(r,state['multiplicity'],state['irrep'],diff,s2,flush=True)
        assert abs(diff)<1e-7 and abs(s2-(0 if singlet else 2))<1e-7
