"""Select missing coarse and refined points, and rebuild the dataset index."""
import json
from pathlib import Path

root = Path(__file__).resolve().parent
cfg = json.loads((root/"input.json").read_text())
def records():
    return {round(row["R_bohr"]*100):row for path in root.glob("R-*/results.json")
            for row in [json.loads(path.read_text())]}

def gaps(row, spin):
    states = [s for s in row["states"] if s["multiplicity"]==spin]
    assert [s["root"] for s in states]==[1,2,3,4]
    return [b["total_energy_Eh"]-a["total_energy_Eh"] for a,b in zip(states,states[1:])]

def best(rows, grid, spin):
    return min(grid,key=lambda x:gaps(rows[x],spin)[0])

def next_points(rows):
    grid = {round(r*100) for r in cfg["coarse_R_bohr"]}
    previous = 20
    for step_bohr in cfg["refinement_steps_bohr"]:
        if grid-rows.keys():
            return sorted(grid-rows.keys())
        step = round(step_bohr*100)
        centers = [best(rows,grid,spin) for spin in cfg["multiplicities"]]
        for center in centers:
            grid.update(range(max(0,center-previous),min(400,center+previous)+1,step))
        previous = step
    return sorted(grid-rows.keys())

def summarize():
    rows = records()
    points = []
    for x,row in sorted(rows.items()):
        points.append(dict(file=f"R-{x/100:.2f}/results.json",**row,
            singlet_adjacent_gaps_Eh=gaps(row,1),triplet_adjacent_gaps_Eh=gaps(row,3)))
    minima = {}
    for spin in cfg["multiplicities"]:
        if rows:
            x = best(rows,rows,spin)
            minima[str(spin)] = dict(R_bohr=x/100,gap_Eh=gaps(rows[x],spin)[0])
    result = dict(complete=not next_points(rows),completed_points=len(rows),
                  sampled_root_1_to_2_gap_minima=minima,points=points)
    path = root/"results.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    tmp.replace(path)

if __name__=="__main__":
    summarize()
    print("Missing points in current stage:",next_points(records()))
