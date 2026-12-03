"""Collect residual-verified FCI blocks and assign the four adiabatic terms."""
import json
from grid import cfg, point_name, root, save


def point_result(distance):
    point = root/point_name(distance)
    ham = json.loads((point/"hamiltonian.json").read_text())
    digest = ham["sha256"]
    blocks = {}
    files = {}
    for label,(irrep,n) in cfg["roots"].items():
        for path in sorted([point/(label+".json"),*point.glob(label+"-n*.json")]):
            if not path.is_file(): continue
            block = json.loads(path.read_text())
            assert block["irrep"]==label and block["distance_angstrom"]==distance
            assert block["hamiltonian_sha256"]==digest and block["spin_S"]==0
            assert len(block["roots"])>=n and all(0<=s["residual_norm_Eh"]<=cfg["residual_tol_Eh"] for s in block["roots"])
            if len(block["roots"])>len(blocks.get(label,[])):
                blocks[label]=block["roots"]
                files[label]=path.name
    def classified(label, angular):
        candidates=[]
        for s in blocks.get(label,[]):
            if s["angular_weight_lower_bounds"].get(str(angular),0)<0.90: continue
            if label=="Ag":
                lo,hi=s["C4_expectation_bounds"]
                if (angular==0 and lo<=0) or (angular==2 and hi>=0): continue
            candidates.append(s)
        return candidates
    targets={}
    missing=set()
    def assign(name,label,entry,partner=None):
        targets[name]=dict(irrep=label,source=files[label],**entry)
        if partner: targets[name]["partner"]=partner
    sigmas=classified("Ag",0)
    for i,term in enumerate([cfg["targets"][0],cfg["targets"][3]]):
        if len(sigmas)>i: assign(term,"Ag",sigmas[i])
        else: missing.add("Ag")
    for term,angular,label,other in [(cfg["targets"][1],1,"B2u","B3u"),(cfg["targets"][2],2,"Ag","B1g")]:
        main=classified(label,angular)
        mates=classified(other,angular)
        if not main: missing.add(label)
        if not mates: missing.add(other)
        if not main or not mates: continue
        a,b=main[0],mates[0]
        gap=abs(a["total_energy_Eh"]-b["total_energy_Eh"])
        if gap<=cfg["partner_tol_Eh"]:
            assign(term,label,a,dict(irrep=other,source=files[other],rank=b["rank"],splitting_Eh=gap))
        else:
            missing.update([label,other])
    status="complete" if len(targets)==4 else ("partial" if files else "pending")
    return dict(distance_angstrom=distance,nuclear_repulsion_Eh=ham["nuclear_repulsion_Eh"],
                rhf_total_energy_Eh=ham["RHF_Eh"],method="FCI",status=status,blocks=files,states=targets,
                unresolved_terms=[t for t in cfg["targets"] if t not in targets],
                review_or_expand=sorted(missing) if len(files)==4 else [])


def summarize():
    points=[]
    for r in cfg["distances_angstrom"]:
        data=point_result(r)
        name=point_name(r)+"/results.json"
        save(root/name,data)
        points.append(dict(distance_angstrom=r,file=name,status=data["status"],terms=len(data["states"]),
                           nuclear_repulsion_Eh=data["nuclear_repulsion_Eh"],rhf_total_energy_Eh=data["rhf_total_energy_Eh"]))
    count=sum(p["terms"] for p in points)
    save(root/"results.json",dict(method="spin-adapted all-electron FCI",target_energies=4*len(points),
                                 assigned_energies=count,complete_geometries=sum(p["terms"]==4 for p in points),points=points))
    parent_file = root.parent/"results.json"
    index = json.loads(parent_file.read_text())
    index.update(status="complete" if count==4*len(points) else "FCI campaign in progress",
                 n_geometries=len(points),production_input="curve/input.json",
                 production_results="curve/results.json",completed_fci_geometries=sum(p["terms"]==4 for p in points),
                 assigned_fci_energies=count)
    index.pop("fci_states",None)
    save(parent_file,index)
    return count


if __name__=="__main__":
    summarize()
