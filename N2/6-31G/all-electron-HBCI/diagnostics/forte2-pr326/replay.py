"""Replay the N2 production HBCI input, auditing the fourth Davidson startup."""
import fcntl
import os
import hashlib
import json
from pathlib import Path
import runpy
import socket
import sys
import time
import numpy as np
import forte2
import forte2.sci.sci as sci
from davidsonliu_pr import DavidsonLiuSolver

here=Path(__file__).resolve().parent
pr="663bd1d2a1e6d6f2ff8d760871e5af478bc06222"
expected_sha="6b744825bdab0c6ffdc8d123dfc5a8fe369d737272f6cd8dccad68b223aaa815"
assert hashlib.sha256((here/"davidsonliu_pr.py").read_bytes()).hexdigest()==expected_sha
distance=sys.argv[1]
mode=sys.argv[2] if len(sys.argv)>2 else "full"
epsilon=1.220703125e-7 if distance=="1.80" else 2.44140625e-7
if mode=="control": epsilon=.002
directory=here/(("control-" if mode=="control" else "replay-")+distance)
directory.mkdir(exist_ok=True)
lock=(directory/"case.lock").open("a")
fcntl.flock(lock,fcntl.LOCK_EX)
if (directory/"results.json").exists():
    done=json.loads((directory/"results.json").read_text()).get("status")
    if done in ("fourth Davidson block converged","full threshold converged"):
        print("Verified result already present",distance,mode,flush=True)
        raise SystemExit(0)
root=here/"N2"/"6-31G"/"all-electron-HBCI"
archive=root.parent/"all-electron-FCI"/("R-"+distance)/"hamiltonian.npz"
metadata=dict(pr=pr,solver_sha256=expected_sha,host=socket.gethostname(),numpy=np.__version__,
              distance=distance,epsilon=epsilon,mode=mode,hamiltonian_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
              historical_size={"1.70":19476740,"1.80":26963421,"2.50":22610740,"4.00":22202925}[distance],cycles=[])
def save():
    temp=directory/"results.tmp"
    temp.write_text(json.dumps(metadata,indent=2,allow_nan=False)+"\n")
    temp.replace(directory/"results.json")
def gram(a):
    # Independent pairwise NumPy summation, long-double products within chunks.
    import math
    g=np.zeros((a.shape[1],a.shape[1]))
    for i in range(a.shape[1]):
        for j in range(i+1):
            parts=[]
            for offset in range(0,len(a),65536):
                x=np.asarray(a[offset:offset+65536,i],dtype=np.longdouble)
                y=np.asarray(a[offset:offset+65536,j],dtype=np.longdouble)
                parts.append(float(np.sum(x*y,dtype=np.longdouble)))
            g[i,j]=g[j,i]=math.fsum(parts)
    return g
class FourthCycleComplete(Exception): pass
class Audit(DavidsonLiuSolver):
    def solve(self):
        cycle=len(metadata["cycles"])+1
        rec=dict(cycle=cycle,rows=self.size)
        metadata["cycles"].append(rec)
        measured=cycle==4
        if measured:
            # Match the original strided basis layout for the baseline check.
            q,_=np.linalg.qr(self._guesses,mode="reduced")
            b=self.b[:,:q.shape[1]]
            b[:]=q
            del q
            original=b.T @ b
            rec["original_QR_unblocked_overlap"]=float(original[0,1])
            rec["original_QR_check_pass"]=bool(np.allclose(original,np.eye(2),atol=1e-11))
            b[:]=0
        apply=self._build_sigma
        def instrument(b,out):
            if "PR_initial_overlap" not in rec:
                assert b.shape[1]==2
                g=gram(b)
                rec["PR_initial_overlap"]=float(g[0,1])
                rec["PR_max_gram_defect"]=float(np.max(np.abs(g-np.eye(2))))
                assert rec["PR_max_gram_defect"]<1e-11
                save()
                apply(b,out)
                assert np.all(np.isfinite(out))
                rec["physical_sigma_complete"]=True
                save()
            else: apply(b,out)
        self._build_sigma=instrument
        e,v=super().solve()
        rec.update(davidson_converged=bool(self.converged),energies_Eh=e.tolist())
        save()
        if os.environ.get("WAIT_FOR_FIRST") and mode=="full" and cycle==2:
            first=here/"replay-1.70"/"results.json"
            while json.loads(first.read_text()).get("status")!="fourth Davidson block converged":
                metadata["waiting_for_capacity"]=True
                save()
                time.sleep(60)
            metadata.pop("waiting_for_capacity",None)
            save()
        if mode=="full" and measured:
            assert self.converged
            metadata["status"]="fourth Davidson block converged"
            save()
            raise FourthCycleComplete
        return e,v

sci.DavidsonLiuSolver=Audit
sys.path.insert(0,str(root))
sys.argv=[str(root/"threshold.py"),"full",distance,"singlet-Ag",str(epsilon)]
save()
try: runpy.run_path(sys.argv[0],run_name="__main__")
except FourthCycleComplete: pass
else:
    if mode=="control":
        rec=json.loads((root/"full"/("R-"+distance)/"singlet-Ag-0.002.json").read_text())
        metadata.update(status="full threshold converged",E_var_Eh=rec["E_var_Eh"],E_var_plus_PT2_Eh=rec["E_var_plus_PT2_Eh"])
        save()
    else: raise RuntimeError("Expected fourth-cycle checkpoint")
