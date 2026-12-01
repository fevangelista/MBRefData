"""Paired baseline and PR startup on the published two-column long-tail reproducer."""
import math
import json
from pathlib import Path
import hashlib
import numpy as np
from forte2.base_classes import DavidsonLiuParams
from davidsonliu_pr import DavidsonLiuSolver

class AtSigma(Exception): pass
cases=[("1.70",19476740),("1.80",26963421),("2.50",22610740),("4.00",22202925)]
def run(size):
    g=np.full((size,2),1.e-7)
    g[:2]=[[0.8,-0.6],[0.6,0.8]]
    p=DavidsonLiuParams(basis_per_root=18,collapse_per_root=4,maxiter=1)
    s=DavidsonLiuSolver(size=size,nroot=2,davidson_liu_params=p)
    # Actual layout used for initial guesses by the campaign.
    q,_=np.linalg.qr(g,mode="reduced")
    b=s.b[:,:2]
    b[:]=q
    del q
    gram=b.T@b
    data=dict(rows=size,baseline_overlap=float(gram[0,1]),
              baseline_accepted=bool(np.allclose(gram,np.eye(2),atol=1e-11)))
    b[:]=0
    s.add_guesses(g)
    s.add_h_diag(np.zeros(size))
    def sigma(b,out):
        gram=np.empty((2,2))
        for i in range(2):
            for j in range(2):
                gram[i,j]=math.fsum(float(np.sum(b[o:o+65536,i]*b[o:o+65536,j])) for o in range(0,size,65536))
        data.update(pr_overlap=float(gram[0,1]),independent_max_defect=float(abs(gram-np.eye(2)).max()),reached_sigma=True)
        raise AtSigma
    s.add_sigma_builder(sigma)
    try: s.solve()
    except AtSigma: pass
    assert not data["baseline_accepted"] and data["reached_sigma"] and data["independent_max_defect"]<1.e-11,data
    return data
if __name__=="__main__":
    out={}
    for r,n in cases:
        out[r]=run(n)
        print(r,out[r],flush=True)
        Path("startup-results.json").write_text(json.dumps(out,indent=2)+"\n")
