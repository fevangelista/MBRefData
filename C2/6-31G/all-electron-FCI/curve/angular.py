"""Lower bounds on axial angular-momentum weights from complete occupation classes."""
import numpy as np
from forte2.lib.det import Determinant


def angular_weights(solver, coeff, perm, phases, irreps, selected_index=None):
    # Each real transverse orbital and its C4 partner span a px/py pair.
    pairs = [(i,j) for i,j in enumerate(perm) if i<j]
    n = min(2048,len(coeff))
    largest = np.argpartition(abs(coeff),len(coeff)-n)[-n:]
    seen = set()
    weights = np.zeros(2*len(pairs)+1)
    for index in largest[np.argsort(-abs(coeff[largest]))]:
        det = solver.dets[int(index)]
        spins = [tuple(i for i in range(len(perm)) if test(i)) for test in (det.na,det.nb)]
        single = [(s,i,j) for s in range(2) for i,j in pairs if (i in spins[s])!=(j in spins[s])]
        fixed = [tuple(i for i in occ if perm[i]==i or perm[i] in occ) for occ in spins]
        key = (tuple(fixed),tuple(single))
        if key in seen: continue
        seen.add(key)
        size = 2**len(single)
        amplitudes = np.zeros(size)
        generator = np.zeros((size,size))
        for mask in range(size):
            occ = [list(o) for o in fixed]
            for k,(s,i,j) in enumerate(single):
                occ[s].append(j if (mask>>k)&1 else i)
            d = Determinant.zero()
            sym = 0
            for s,spin in enumerate(occ):
                for i in spin:
                    (d.set_nb if s else d.set_na)(i,True)
                    sym ^= irreps[i]
            if sym==solver.state.symmetry:
                if selected_index is None:
                    amplitudes[mask] = coeff[solver.ci_strings.determinant_index(d)]
                elif d in selected_index:
                    amplitudes[mask] = coeff[selected_index[d]]
            for k,(s,i,j) in enumerate(single):
                source = j if (mask>>k)&1 else i
                crossings = sum(i<p<j for p in occ[s])
                generator[mask^(1<<k),mask] = phases[source]*(-1)**crossings
        # -i d/d(theta) is Hermitian. Both signs of m belong to the same term.
        m, u = np.linalg.eigh(-1j*generator)
        np.add.at(weights,np.rint(abs(m)).astype(int),abs(u.conj().T@amplitudes)**2)
        if max(weights)>0.995: break
    assert sum(weights)<=1+1e-8
    return {str(i):float(w) for i,w in enumerate(weights) if w>1e-12}
