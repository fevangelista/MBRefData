"""Prepare a full-valence CASSCF reference and run one all-electron HBCI threshold."""
from itertools import combinations
import json
import os
from pathlib import Path
import socket
import subprocess
import sys

import forte2
import numpy as np
import pyscf
from pyscf import ao2mo, gto, mcscf, scf, symm
from pyscf.data.elements import charge
from pyscf.fci import addons as fci_addons
from forte2.base_classes import DavidsonLiuParams, SelectedCIParams
from forte2.lib.det import Determinant
from forte2.sci.sci import _SelectedCISingleStateSolver
from types import SimpleNamespace

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
name,r,eps=sys.argv[1],float(sys.argv[2]),float(sys.argv[3])
atomic=r==0
spec=cfg["fragments" if atomic else "molecules"][name]
atoms=spec["atoms"]
dest=root/"atoms"/name if atomic else root/name/f"R-{r:.3f}"
dest.mkdir(parents=True,exist_ok=True)
group="D2h" if atomic or atoms[0]==atoms[-1] else "C2v"
geom=[(a,(0,0,0 if atomic else (i-.5)*r)) for i,a in enumerate(atoms)]
basis_data=json.loads((root/"basis.json").read_text())["elements"]
def shells(a):
    out=[]
    for sh in basis_data[str(charge(a))]["electron_shells"]:
        ls=sh["angular_momentum"]
        assert len(ls)==1
        out.append([ls[0],*[[float(ex),*[float(c[i]) for c in sh["coefficients"]]]
                            for i,ex in enumerate(sh["exponents"])]])
    return out
spin=spec["multiplicity"]-1
mol=gto.M(atom=geom,basis={a:shells(a) for a in atoms},unit="Angstrom",symmetry=group,
          charge=spec["charge"],spin=spin,verbose=4)
n=mol.nao
target=symm.irrep_name2id(group,spec["irrep"])
archive=dest/"hamiltonian.npz"
ref_file=dest/"reference.json"
if not ref_file.exists():
    heavy=sum(charge(a)>2 for a in atoms)
    mf=scf.ROHF(mol) if spin else scf.RHF(mol)
    mf.conv_tol=1e-12
    if mol.nelectron:
        mf.kernel()
        if not mf.converged:
            mf=mf.newton()
            mf.kernel()
        assert mf.converged
    exact=mol.nelectron<=1
    if exact:
        h=mf.get_hcore()
        from scipy.linalg import eigh
        e,c=eigh(h,mol.intor("int1e_ovlp"))
        ehf=ecas=float(e[0]*mol.nelectron+mol.energy_nuc())
        ncas,core=1,0
    else:
        core=heavy
        ncas=len(atoms)+3*heavy
        ne=mol.nelectron-2*core
        if ne==0: # Core-only ionic fragments
            c=mf.mo_coeff
            ehf=ecas=float(mf.e_tot)
        else:
            if atomic:
                cas={"Ag":1}
                if heavy: cas.update(B1u=1,B2u=1,B3u=1)
                core_ir={"Ag":core}
            elif group=="C2v":
                cas={"A1":len(atoms)+heavy,"B1":heavy,"B2":heavy}
                core_ir={"A1":core}
            else:
                cas={"Ag":1+heavy//2,"B1u":1+heavy//2}
                if heavy: cas.update(B2g=1,B3g=1,B2u=1,B3u=1)
                core_ir={"Ag":heavy//2,"B1u":heavy//2}
            mc=mcscf.CASSCF(mf,ncas,ne)
            mc.fcisolver.wfnsym=target
            mc.fix_spin_(shift=0.5,ss=spin*(spin+2)/4)
            mc.conv_tol=1e-11
            mc.max_cycle_macro=160
            mos=mcscf.sort_mo_by_irrep(mc,mf.mo_coeff,cas,core_ir)
            mc.kernel(mos)
            if not mc.converged:
                mc=mc.newton()
                mc.kernel(mc.mo_coeff,mc.ci)
            assert mc.converged
            c=mc.mo_coeff
            ehf,ecas=float(mf.e_tot),float(mc.e_tot)
    orb=np.zeros(n,dtype=int) if exact else symm.label_orb_symm(mol,mol.irrep_id,mol.symm_orb,c)
    ref=dict(species=name,geometry_angstrom=geom,r_angstrom=None if atomic else r,
             charge=spec["charge"],multiplicity=spin+1,irrep=spec["irrep"],electrons=mol.nelectron,
             nuclear_repulsion_Eh=mol.energy_nuc(),rhf_or_rohf_total_energy_Eh=ehf,
             casscf_total_energy_Eh=ecas,spatial_orbitals=n,casscf_core_orbitals=core,
             casscf_active_orbitals=ncas,frozen_hbci_orbitals=0,pyscf_version=pyscf.__version__)
    if not exact:
        h=c.T@mf.get_hcore()@c
        eri=ao2mo.restore(1,ao2mo.kernel(mol,c),n)
        np.savez_compressed(archive,h=h,V=eri.transpose(0,2,1,3),C=c,orb=orb)
    ref_file.write_text(json.dumps(ref,indent=2)+"\n")
ref=json.loads(ref_file.read_text())
if mol.nelectron<=1:
    evar=ref["casscf_total_energy_Eh"]
    pt=0.; ndets=1; s2=spin*(spin+2)/4
else:
    core=ref["casscf_core_orbitals"]; ncas=ref["casscf_active_orbitals"]
    with np.load(archive) as z:
        orb=z["orb"].tolist()
        ints=SimpleNamespace(H=z["h"],V=np.ascontiguousarray(z["V"]),E=ref["nuclear_repulsion_Eh"],system=SimpleNamespace(point_group=group.upper()))
    occ=range(core,core+ncas)
    seeds=[]
    for aa in combinations(occ,mol.nelec[0]-core):
        for bb in combinations(occ,mol.nelec[1]-core):
            ir=0
            for i in aa+bb: ir^=orb[i]
            if ir!=target: continue
            d=Determinant.zero()
            for i in (*range(core),*aa): d.set_na(i,True)
            for i in (*range(core),*bb): d.set_nb(i,True)
            seeds.append(d)
    assert seeds
    solver=_SelectedCISingleStateSolver(mo_space=forte2.MOSpace(nmo=n,active_orbitals=list(range(n))),
        state=forte2.State(nel=mol.nelectron,multiplicity=spin+1,ms=spin/2,symmetry=target,symmetry_label=spec["irrep"]),
        ints=ints,nroot=1,active_orbsym=[orb],sci_params=SelectedCIParams(guess_dets=seeds,
        num_batches_per_thread=int(os.getenv("HBCI_BATCHES_PER_THREAD","4")),
        var_threshold=eps,pt2_threshold=eps/10,e_tol=1e-12,maxcycle=250),
        davidson_liu_params=DavidsonLiuParams(e_tol=1e-11,r_tol=5e-8,basis_per_root=20,collapse_per_root=4,maxiter=300),
        die_if_not_converged=True)
    solver.run()
    helper=solver.sci_helper
    assert solver.eigensolver.converged and helper.num_new_dets_var()==0
    helper.select_hbci(float("inf"),0.)
    evar=float(solver.e_var[0]);pt=float(helper.ept2_pt()[0]);ndets=helper.ndets()
    s2=float(helper.compute_spin2()[0])
    assert abs(s2-spin*(spin+2)/4)<1e-4,(s2,spin)
row=dict(**ref,epsilon=eps,total_energy_Eh=evar+pt,variational_Eh=evar,pt2_Eh=pt,
         determinants=ndets,batches_per_thread=int(os.getenv("HBCI_BATCHES_PER_THREAD","4")),spin_squared=s2,host=socket.gethostname(),
         forte2_revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip())
path=dest/f"epsilon-{eps:.6g}.json"
tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(row,indent=2,allow_nan=False)+"\n");tmp.replace(path)
