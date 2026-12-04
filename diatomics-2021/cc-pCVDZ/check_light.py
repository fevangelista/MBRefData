"""Independent full-CI curve and isolated-atom checks for H2 and He2+."""
import json
from pathlib import Path
import pyscf
from pyscf import fci,gto,scf
from fit import fit

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
def exact(spec,r):
    xyz=[(atom,(0,0,i*r)) for i,atom in enumerate(spec["atoms"])]
    m=gto.M(atom=xyz,unit="Angstrom",basis="cc-pvdz",charge=spec["charge"],spin=spec["multiplicity"]-1,verbose=0)
    mf=scf.ROHF(m) if m.spin else scf.RHF(m)
    mf.conv_tol=1e-13; mf.kernel()
    assert mf.converged
    if m.nelectron<=1: return mf.e_tot
    solver=fci.FCI(m,mf.mo_coeff);solver.conv_tol=1e-13;solver.max_cycle=200
    e,_=solver.kernel();assert solver.converged
    return e
for name in ("H2","He2+"):
    spec=cfg["molecules"][name]
    ref=json.loads((root/name/"results.json").read_text())
    points=[]; errors=[]
    for r in ref["grid_angstrom"]:
        e=exact(spec,r); points.append(dict(r_angstrom=r,total_energy_Eh=e))
        value=json.loads((root/name/f"R-{r:.3f}"/"results.json").read_text())["total_energy_Eh"]
        errors.append(abs(e-value))
    fragments=sum(exact(cfg['fragments'][s],0) for s in spec['fragments'])
    fresh=fit(points,fragments,[cfg['isotope_mass_u'][a] for a in spec['atoms']])
    delta={k:v-ref['properties'][k] for k,v in fresh.items()}
    assert max(errors)<1e-9 and abs(delta['omega_exe_cm1'])<.001,(name,errors,delta)
    report=dict(species=name,pyscf_version=pyscf.__version__,max_abs_molecular_energy_difference_Eh=max(errors),FCI_minus_HBCI=delta)
    (root/name/'fci-check.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
