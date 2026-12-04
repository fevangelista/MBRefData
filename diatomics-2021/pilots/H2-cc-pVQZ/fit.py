"""Psi4 1.4 local weighted quartic fit and the paper's zero-point correction."""
import numpy as np

def fit(points,fragment_energy,masses):
    xs=np.array([p["r_angstrom"] for p in points])
    es=np.array([p["total_energy_Eh"] for p in points])
    assert len(xs)==19 and np.allclose(np.diff(xs),.005)
    r=xs[np.argmin(es)]
    for _ in range(30):
        dx=xs-r
        w=np.exp(-dx**2)/(dx**2+1.e-3)
        poly=np.polynomial.polynomial.polyfit(dx,es-es.min(),4,w=w)
        e,g,k2,k3,k4=poly*[1,1,2,6,24]
        if abs(g)<1e-9: break
        assert k2>0
        r-=g/k2
    else: raise ValueError("Equilibrium fit did not converge")
    assert xs[0]<r<xs[-1] and k2>0
    d2,d3,d4=np.array([k2,k3,k4])*4.3597447222071
    mu=masses[0]*masses[1]/sum(masses)*1.66053906660e-27
    we=5.3088375e-11*np.sqrt(d2/mu)
    wexe=1.2415491e-6*(we/d2)**2*(5*d3*d3/(3*d2)-d4)
    emin=e+es.min()
    d0=(fragment_energy-emin-(we/2-wexe/4)/219474.6313632)*627.5094740631
    return dict(re_pm=r*100,omega_e_cm1=we,omega_exe_cm1=wexe,D0_kcal_mol=d0,
                fitted_minimum_Eh=emin,fragment_sum_Eh=fragment_energy)
