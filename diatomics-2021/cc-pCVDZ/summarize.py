"""Index published, threshold-tested spectroscopic constants."""
import json
from pathlib import Path

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
def summary():
    rows=[]
    for species in cfg["molecules"]:
        f=root/species/"results.json"
        row=dict(species=species,status="pending")
        if f.exists():
            d=json.loads(f.read_text())
            row.update(status=d["status"],properties=d["properties"],file=str(f.relative_to(root)),
                       finest_epsilon=d["history"][-1]["epsilon"])
        rows.append(row)
    complete=sum(row["status"]=="converged" for row in rows)
    data=dict(requested_species=len(rows),converged_species=complete,species=rows)
    requests=json.loads((root/"rerun-requests.json").read_text())
    coverage={}
    for host,paths in requests.items():
        native=0
        for path in paths:
            f=Path(path)
            f=root/"atoms"/host/Path(*f.parts[1:]) if f.parts[0]=="atoms" else root/f
            if f.exists():
                native+=json.loads(f.read_text()).get("orbital_engine")=="Forte2"
        coverage[host]=dict(requested=len(paths),completed=native)
    data["historical_threshold_reruns"]=coverage
    p=root/"results.json"
    p.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    return complete
if __name__=="__main__": print(summary())
