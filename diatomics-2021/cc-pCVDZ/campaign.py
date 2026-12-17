"""Resume assigned species; bracket the minimum and test property stability across thresholds."""
import fcntl
import json
from pathlib import Path
import shutil
import subprocess
import sys
from fit import fit
from stopping import half_tolerance, limits

root=Path(__file__).resolve().parent
cfg=json.loads((root/"input.json").read_text())
def save(path,obj):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n");tmp.replace(path)

def point(name,r,eps):
    dest=root/"atoms"/name if r==0 else root/name/f"R-{r:.3f}"
    dest.mkdir(parents=True,exist_ok=True)
    stem=f"epsilon-{eps:.6g}"
    path=dest/(stem+".json")
    with (dest/".lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if not path.exists():
            log=dest/(stem+".out")
            if log.exists():
                attempt=1
                while log.with_suffix(f".attempt-{attempt}.out").exists():
                    attempt+=1
                shutil.copyfile(log,log.with_suffix(f".attempt-{attempt}.out"))
            with log.open("w") as out:
                subprocess.run([sys.executable,"-u",str(root/"compute.py"),name,str(r),str(eps)],
                               stdout=out,stderr=subprocess.STDOUT,check=True)
        row=json.loads(path.read_text())
        assert row["orbital_engine"]=="Forte2"
        assert row["species"]==name and row["epsilon"]==eps
        latest=dest/"results.json"
        if not latest.exists() or json.loads(latest.read_text())["epsilon"]>=eps:
            save(latest,row)
        (dest/"README.md").write_text(f"# {name} at {r:.3f} Å\n\n[Latest threshold result](results.json) · [Orbital reference](reference.json) · [Method and basis](../../README.md)\n" if r else f"# {name} atomic fragment\n\n[Latest threshold result](results.json) · [Orbital reference](reference.json) · [Protocol](../../README.md)\n")
        return row

def run(name):
    spec=cfg["molecules"][name];dest=root/name
    dest.mkdir(exist_ok=True)
    path=dest/"results.json"
    old=json.loads(path.read_text()) if path.exists() else {}
    if old.get("status") in ("converged", "provisional"): return
    center=round(old.get("center_angstrom",spec["center_angstrom"])*1000)
    history=[]
    masses = [cfg["isotope_mass_u"][a] for a in spec["atoms"]]
    previous = None
    for eps in cfg["variational_thresholds"]:
        fragments=[point(k,0,eps) for k in spec["fragments"]]
        for _ in range(12):
            pts=[point(name,r/1000,eps) for r in range(center-45,center+46,5)]
            i=min(range(19),key=lambda j:pts[j]["total_energy_Eh"])
            if 3<=i<=15: break
            center+=5*(i-9)
            history.clear()
        else: raise ValueError(f"Could not bracket {name}")
        props=fit(pts,sum(p["total_energy_Eh"] for p in fragments), masses)
        entry=dict(epsilon=eps,properties=props,fragment_energies_Eh=[p["total_energy_Eh"] for p in fragments])
        if history:
            delta={k:abs(props[k]-history[-1]["properties"][k]) for k in limits}
            entry.update(change=delta,stable=all(delta[k]<=v for k,v in limits.items()))
            entry["half_tolerance"] = half_tolerance(previous, (pts, fragments), props, masses)
        previous = pts, fragments
        history.append(entry)
        done=len(history)>=3 and all(h.get("stable") for h in history[-2:])
        row=dict(species=name,status="converged" if done else "refining",center_angstrom=center/1000,
                 properties=props,history=history,fragments=spec["fragments"],grid_angstrom=[p["r_angstrom"] for p in pts])
        if not done and entry.get("half_tolerance", {}).get("passed"):
            row["status"] = "provisional"
        # Preserve a completed finer fit while replaying checkpoints on restart.
        if old.get("history") and eps > old["history"][-1]["epsilon"]:
            continue
        save(path,row)
        (dest/"README.md").write_text(f"# {name} ground-state spectroscopy\n\n[Properties and convergence history](results.json) · [Basis and protocol](../README.md)\n")
        print(name,eps,row["status"],props,flush=True)
        if row["status"] != "refining":return
    raise RuntimeError(f"{name} needs additional threshold refinement")

if __name__=="__main__":
    failures=[]
    for name in sys.argv[1:]:
        try: run(name)
        except (RuntimeError,ValueError,subprocess.SubprocessError,AssertionError) as err:
            print(name,"incomplete",repr(err),flush=True);failures.append(name)
    if failures: sys.exit("Unfinished: "+", ".join(failures))
