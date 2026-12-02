"""Refine an endpoint four-root HBCI calculation and check its spectral ordering."""
import argparse
import json
from pathlib import Path
import sys

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from campaign import settings, uncertainty_multiplier, epsilons, fits, screening_target, solve, target, write

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--triplet",action="store_true")
args=parser.parse_args()
triplet=args.triplet
sector="triplet-B1u" if triplet else "singlet-Ag"
report_file="triplet-rank-check.json" if triplet else "singlet-rank-check.json"
space="full"
point=root/"R-4.00/four-root"
point.mkdir(exist_ok=True,parents=True)
limit=target
minimum=settings["minimum_refinement_to_epsilon"]
factor=uncertainty_multiplier
measurements=[]
for eps in epsilons:
    measurements.append(solve(space,4.0,sector,eps,buffer_roots=4))
    if len(measurements)<5:
        continue
    estimates=fits(measurements,sector,factor,limit)
    if eps<=minimum and estimates[1]["fit_stability_Eh"]<=5*limit:
        for i in range(len(measurements)-5,len(measurements)):
            if measurements[i]["pt2_screening_change_Eh"]>screening_target:
                measurements[i]=solve(space,4.0,sector,measurements[i]["epsilon_var"],strict=True,buffer_roots=4)
        estimates=fits(measurements,sector,factor,limit)
    first,second=estimates[:2]
    lower=lambda s: s["extrapolated_total_Eh"]-s["estimated_uncertainty_Eh"]
    upper=lambda s: s["extrapolated_total_Eh"]+s["estimated_uncertainty_Eh"]
    separated=upper(first)<lower(second) and upper(second)<min(lower(s) for s in estimates[2:])
    confirm=bool(eps<=minimum and second["diagnostics_pass"] and separated and first["root_match"] and
                 all(abs(s["spin_squared"]-(2 if triplet else 0))<1e-5 for s in estimates))
    report=dict(sector=sector,rank=2,rank_confirmed=confirm,target_Eh=limit,
                epsilon_var=eps,threshold_files=[q["_source"] for q in measurements],
                spectral_intervals_separated=separated,uncertainty_multiplier=factor,
                fits=estimates)
    write(point/report_file,report)
    print(eps,[round(s["estimated_uncertainty_Eh"]*1e6,4) for s in estimates],separated,confirm,flush=True)
    if confirm:
        break
else:
    raise RuntimeError("The rank or target precision of the second endpoint singlet remains unresolved")
