"""Measure one all-electron HBCI threshold and identify the four target terms."""
import hashlib
import json
from pathlib import Path
import socket
import subprocess
import sys
from types import SimpleNamespace

import forte2
import numpy as np
from forte2.base_classes import DavidsonLiuParams, SelectedCIParams
from forte2.helpers import logger
from forte2.lib.det import Determinant, hilbert_space
from forte2.sci.sci import _SelectedCISingleStateSolver

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/"all-electron-FCI/curve"))
from grid import cfg, point_name, save
from angular import angular_weights

distance,epsilon=float(sys.argv[1]),float(sys.argv[2])
name=point_name(distance)
source=root.parent/"all-electron-FCI/curve"/name
reference=json.loads((source/"results.json").read_text())
assert distance in cfg["distances_angstrom"] and epsilon>0
archive=source/"hamiltonian.npz"
digest=hashlib.sha256(archive.read_bytes()).hexdigest()
assert digest==json.loads((source/"hamiltonian.json").read_text())["sha256"]
with np.load(archive) as a:
    ints=SimpleNamespace(E=float(a["scalar_Eh"]),H=a["h"],V=a["V"])
    orb=a["orbital_irreps"].tolist()
    perm=a["rotation_perm"].tolist()
    phases=a["rotation_phase"]
orb_array=np.asarray(orb)
pairs=orb_array[:,None]^orb_array[None,:]
for arr,mask in [(ints.H,pairs!=0),(ints.V,pairs[:,:,None,None]!=pairs[None,None,:,:])]:
    assert np.linalg.norm(arr[mask])<1e-8
    arr[mask]=0
ref=Determinant("2"*6+"0"*12)
def measure(label,irrep,nroots):
    seeds=hilbert_space(18,6,6,ref,2,8,orb,irrep)
    solver=_SelectedCISingleStateSolver(mo_space=forte2.MOSpace(nmo=18,active_orbitals=list(range(18))),
        state=forte2.State(nel=12,multiplicity=1,ms=0,symmetry=irrep,symmetry_label=label),
        ints=ints,nroot=nroots,active_orbsym=[orb],
        sci_params=SelectedCIParams(guess_dets=seeds,var_threshold=epsilon,pt2_threshold=epsilon,e_tol=1e-12,maxcycle=150),
        davidson_liu_params=DavidsonLiuParams(e_tol=1e-11,r_tol=5e-8,basis_per_root=18,collapse_per_root=4,maxiter=250),
        die_if_not_converged=True,log_level=logger.VERBOSITY_INFO1)
    solver.run()
    helper=solver.sci_helper
    assert solver.eigensolver.converged and helper.num_new_dets_var()==0
    e=np.asarray(solver.e_var)
    history=[]
    for screen in (1e-5,2e-6,4e-7,8e-8,1.6e-8,3.2e-9,0.):
        helper.select_hbci(float("inf"),screen)
        correction=np.asarray(helper.ept2_pt()).copy()
        history.append(dict(threshold=screen,correction_Eh=correction.tolist()))
        if len(history)>1 and max(abs(correction-history[-2]["correction_Eh"]))<=2e-8:
            break
    indices={d:i for i,d in enumerate(solver.dets)}
    weights=[angular_weights(solver,solver.evecs[:,i],perm,phases,orb,indices) for i in range(nroots)]
    return dict(angular_weights=weights,variational_Eh=e.tolist(),corrected_Eh=(e+correction).tolist(),pt2_history=history,
                      spin_squared=list(helper.compute_spin2()),ndet=helper.ndets())
blocks={}
assigned={}
# Resolve angular character independently at each threshold, including both
# real components of each degenerate term. Sigma roots are in variational order.
required={"Ag": [("X",0,0),("Bprime",0,1),("Delta",2,0)],
          "B1g":[("Delta_partner",2,0)],"B2u":[("Pi",1,0)],"B3u":[("Pi_partner",1,0)]}
for label,(irrep,count) in cfg["roots"].items():
    for extra in (0,2,4):
        block=measure(label,irrep,count+extra)
        blocks[label]=block
        found={}
        for term,angular,rank in required[label]:
            candidates=[i for i,(w,s2) in enumerate(zip(block["angular_weights"],block["spin_squared"]))
                        if w.get(str(angular),0)>=0.9 and abs(s2)<1e-5]
            if len(candidates)>rank:
                found[term]={"irrep":label,"index":candidates[rank]}
        if len(found)==len(required[label]):
            break
    assigned.update(found)
comparisons={}
for label,state in reference.get("states",{}).items():
    index=state["rank"]-1
    block=blocks[state["irrep"]]
    if index<len(block["corrected_Eh"]):
        comparisons[label]=dict(irrep=state["irrep"],FCI_rank=state["rank"],FCI_Eh=state["total_energy_Eh"],
            candidate_minus_FCI_Eh=block["corrected_Eh"][index]-state["total_energy_Eh"])
folder=root/name
folder.mkdir(exist_ok=True)
save(folder/f"epsilon-{epsilon:.12g}.json",dict(distance_angstrom=distance,epsilon=epsilon,
    hamiltonian_sha256=digest,forte2_revision=subprocess.check_output(["git","-C",str(Path(forte2.__file__).parent),"rev-parse","HEAD"],text=True).strip(),
    host=socket.gethostname(),blocks=blocks,assigned=assigned,rank_comparisons=comparisons,status="measurement"))
