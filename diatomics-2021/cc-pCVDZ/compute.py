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
from forte2.jkbuilder.mointegrals import RestrictedMOIntegrals
from forte2.symmetry.sym_utils import COTTON_LABELS, get_symmetry_ops
from scipy.linalg import eigh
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
os.chdir(root)
spin=spec["multiplicity"]-1
xyz="\n".join(f"{a} {x} {y} {z}" for a,(x,y,z) in geom)
system=forte2.System(xyz=xyz,unit="angstrom",basis_set="basis.json",symmetry=False,
                     cholesky_tei=True,cholesky_tol=1e-12)
system.point_group=group.upper()
system.symmetry=True
positions=system.atomic_positions
for op,matrix in get_symmetry_ops(system.point_group).items():
    matches=np.linalg.norm((positions@matrix.T)[:,None,:]-positions[None,:,:],axis=2)<1e-8
    assert np.all(matches.sum(axis=0)==1) and np.all(matches.sum(axis=1)==1)
    system.atom_map[op]=matches.argmax(axis=1)
n=system.nbf
nel=int(system.Zsum)-spec["charge"]
na,nb=(nel+spin)//2,(nel-spin)//2
target=COTTON_LABELS[system.point_group][spec["irrep"].lower()]
archive=dest/"hamiltonian.npz"
ref_file=dest/"reference.json"
if not ref_file.exists():
    core=sum(a not in ("H","He") for a in atoms)
    ncas=len(atoms)+3*core
    if nel<=1:
        ehf=ecas=float(nel*eigh(system.ints_hcore(),system.ints_overlap(),eigvals_only=True)[0]+system.nuclear_repulsion)
    else:
        opts=dict(charge=spec["charge"],e_tol=1e-11,d_tol=1e-8,maxiter=400)
        hf=(forte2.ROHF(ms=spin/2,**opts) if spin else forte2.RHF(**opts))(system)
        hf.run()
        assert hf.converged
        ehf=float(hf.E)
        subs=[f"{a}({shell})" for a in dict.fromkeys(atoms)
              for shell in (("1s",) if a in ("H","He") else ("2s","2p"))]
        avas=forte2.AVAS(subspace=subs,cas=(nel-2*core,ncas))(hf)
        ci=forte2.CISolver(forte2.State(nel=nel,multiplicity=spin+1,ms=spin/2,symmetry=target,symmetry_label=spec["irrep"]))
        mc=forte2.MCOptimizer(ci,final_orbitals="semicanonical",e_tol=1e-11,g_tol=1e-7,maxiter=500)(avas)
        mc.run()
        assert mc.converged
        ecas=float(mc.E)
        active=list(mc.mo_space.active_indices)
        inactive=list(mc.mo_space.core_indices)
        assert len(inactive)==core and len(active)==ncas
        order=inactive+active+[i for i in range(n) if i not in inactive+active]
        C=mc.mos.C[0][:,order]
        orb=np.asarray(mc.mos.irrep_indices[0])[order]
        ints=RestrictedMOIntegrals(system,C,range(n))
        np.savez_compressed(archive,h=ints.H,V=ints.V,C=C,orb=orb)
    ref=dict(species=name,geometry_angstrom=geom,r_angstrom=None if atomic else r,
             charge=spec["charge"],multiplicity=spin+1,irrep=spec["irrep"],electrons=nel,
             nuclear_repulsion_Eh=float(system.nuclear_repulsion),rhf_or_rohf_total_energy_Eh=ehf,
             casscf_total_energy_Eh=ecas,spatial_orbitals=n,casscf_core_orbitals=core,
             casscf_active_orbitals=ncas,frozen_hbci_orbitals=0,orbital_engine="Forte2",
             integral_engine="Forte2",cholesky_threshold=1e-12)
    ref_file.write_text(json.dumps(ref,indent=2)+"\n")
ref=json.loads(ref_file.read_text())
assert ref["orbital_engine"]=="Forte2"
if "--orbitals-only" in sys.argv[4:]:
    sys.exit(0)
selection_energy_tolerance=float(os.getenv("HBCI_SELECTION_ENERGY_TOL","1e-12"))
selection_batches=int(os.getenv("HBCI_BATCHES_PER_THREAD","4"))
# The production full-node workers on both Sparks use 20 OpenMP threads.
final_batches=64 if os.getenv("OMP_NUM_THREADS")=="20" else selection_batches
if nel<=1:
    evar=ref["casscf_total_energy_Eh"]
    pt=0.; ndets=1; s2=spin*(spin+2)/4
else:
    core=ref["casscf_core_orbitals"]; ncas=ref["casscf_active_orbitals"]
    with np.load(archive) as z:
        orb=z["orb"].tolist()
        ints=SimpleNamespace(H=z["h"],V=np.ascontiguousarray(z["V"]),E=ref["nuclear_repulsion_Eh"],system=SimpleNamespace(point_group=group.upper()))
    occ=range(core,core+ncas)
    seeds=[]
    for aa in combinations(occ,na-core):
        for bb in combinations(occ,nb-core):
            ir=0
            for i in aa+bb: ir^=orb[i]
            if ir!=target: continue
            d=Determinant.zero()
            for i in (*range(core),*aa): d.set_na(i,True)
            for i in (*range(core),*bb): d.set_nb(i,True)
            seeds.append(d)
    assert seeds
    solver=_SelectedCISingleStateSolver(mo_space=forte2.MOSpace(nmo=n,active_orbitals=list(range(n))),
        state=forte2.State(nel=nel,multiplicity=spin+1,ms=spin/2,symmetry=target,symmetry_label=spec["irrep"]),
        ints=ints,nroot=1,active_orbsym=[orb],sci_params=SelectedCIParams(guess_dets=seeds,
        num_batches_per_thread=selection_batches,
        var_threshold=eps,pt2_threshold=eps/10,e_tol=selection_energy_tolerance,maxcycle=250),
        davidson_liu_params=DavidsonLiuParams(e_tol=1e-11,r_tol=5e-8,basis_per_root=20,collapse_per_root=4,maxiter=300),
        die_if_not_converged=True)
    solver.run()
    helper=solver.sci_helper
    assert solver.eigensolver.converged and helper.num_new_dets_var()==0
    s2=float(helper.compute_spin2()[0])
    assert abs(s2-spin*(spin+2)/4)<1e-4,(s2,spin)
    helper.set_num_batches_per_thread(final_batches)
    helper.select_hbci(float("inf"),0.)
    evar=float(solver.e_var[0]);pt=float(helper.ept2_pt()[0]);ndets=helper.ndets()
row=dict(**ref,selection_energy_tolerance=selection_energy_tolerance,epsilon=eps,total_energy_Eh=evar+pt,variational_Eh=evar,pt2_Eh=pt,
         determinants=ndets,batches_per_thread=selection_batches,
         final_pt2_batches_per_thread=final_batches if nel>1 else None,spin_squared=s2,host=socket.gethostname(),
         forte2_revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip())
path=dest/f"epsilon-{eps:.6g}.json"
tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(row,indent=2,allow_nan=False)+"\n");tmp.replace(path)
