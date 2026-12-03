"""Collect reported HBCI term gaps for grid design. Energies in Hartree."""
import json
from pathlib import Path

root = Path(__file__).resolve().parent
rows = []
for path in sorted(root.glob("R-*-eps-*.json")):
    record = json.loads(path.read_text())
    a, b = (record["blocks"][s] for s in ("Ag","B1g"))
    def candidates(block, sign):
        return sorted(e for i,e in enumerate(block["Evar_plus_PT2_Eh"])
                      if sign*block["C4"][i][i] >= 0.9 and abs(block["S2"][i]) <= 0.02)
    sigma, delta, partner = candidates(a,1), candidates(a,-1), candidates(b,-1)
    row = dict(distance_angstrom=record["distance_angstrom"],epsilon_var=record["epsilon_var"],
               source=path.name, output=path.with_suffix(".out").name,
               term_assignment="unresolved")
    matched = [e for e in partner if len(delta)==1 and abs(e-delta[0])<1e-3]
    if len(sigma)==2 and len(delta)==len(matched)==1:
        row.update(term_assignment="scout",delta_minus_X_Eh=delta[0]-sigma[0],
                   delta_minus_Bprime_Eh=delta[0]-sigma[1], Bprime_minus_X_Eh=sigma[1]-sigma[0],
                   delta_component_difference_Eh=delta[0]-matched[0])
    r=record["distance_angstrom"]
    # Historical survey files use the same Forte2 Bohr-to-angstrom conversion.
    nuclear=record.get("nuclear_repulsion_Eh",36 * 0.529177210903 / r)
    row.update(nuclear_repulsion_Eh=nuclear,rhf_total_energy_Eh=record["RHF_Eh"])
    rows.append(row)
result = dict(method="Exploratory all-electron HBCI with deterministic EN-PT2",
              reference_energies_qualified=0,
              forte2_revision="6931265ecec53de16d1c628c6b0e29c904803c35",
              measurements=sorted(rows,key=lambda row:(row["distance_angstrom"],row["epsilon_var"])))
(root/"results.json").write_text(json.dumps(result,indent=2)+"\n")
