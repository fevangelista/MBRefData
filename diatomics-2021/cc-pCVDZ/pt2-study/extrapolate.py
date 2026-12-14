"""Postprocess completed Forte2 grids. Run from the study directory on spark-66ea."""
import json
from pathlib import Path
import subprocess
import sys
import time

root = Path.home() / "MBRefData-runs/diatomics2021/dz-forte2"
remote = Path("spark-6ad0")
sys.path.insert(0, str(root))
from fit import fit

controls = "H2 He2+ BeH+ BeH LiH Li2 BH CH OH OH+ HF HF+".split()
limits = dict(re_pm=.001, omega_e_cm1=.1, omega_exe_cm1=.1, D0_kcal_mol=.01)


def read(path):
    return json.loads(path.read_text())


def prediction(a, b):
    # Fit Evar + PT2 against signed PT2. The intercept equals that of Evar.
    x, y = a["pt2_Eh"], b["pt2_Eh"]
    if abs(y) < 1e-14:
        return b["total_energy_Eh"]
    if abs(x - y) < 1e-14 or abs(y) >= abs(x):
        raise ValueError("PT2 failed to decrease or is numerically degenerate")
    return b["total_energy_Eh"] - y * (a["total_energy_Eh"] - b["total_energy_Eh"]) / (x - y)


def extrapolate(base, data, history, config):
    eps = [row["epsilon"] for row in history[-2:]]
    def energy(folder):
        pair = [read(folder / f"epsilon-{e:.6g}.json") for e in eps]
        if any(d["orbital_engine"] != "Forte2" or d["epsilon"] != e for d, e in zip(pair, eps)):
            raise ValueError("Inconsistent provenance")
        return prediction(*pair)
    species = data["species"]
    grid = data["grid_angstrom"]
    points = [dict(r_angstrom=r, total_energy_Eh=energy(base/species/f"R-{r:.3f}")) for r in grid]
    fragments = [energy(base/"atoms"/atom) for atom in data["fragments"]]
    masses = [config["isotope_mass_u"][a] for a in config["molecules"][species]["atoms"]]
    return dict(thresholds=eps, points=points, fragments_Eh=fragments,
                properties=fit(points, sum(fragments), masses))


def errors(predicted, target):
    return {key: abs(predicted[key]-target[key]) for key in limits}


def evaluate(base, name, config, validation):
    data = read(base/name/"results.json")
    history = data["history"]
    if validation:
        if data["status"] != "converged" or len(history) < 3:
            raise ValueError("Missing held-out grid")
        target = history[-1]["properties"]
        history = history[:-1]
    if len(history) < 2:
        return dict(status="waiting for second grid")
    result = extrapolate(base, data, history, config)
    if validation:
        delta = errors(result["properties"], target)
        result.update(held_out=target, raw_errors=errors(history[-1]["properties"], target),
                      extrapolated_errors=delta, passed=all(delta[k] <= limits[k] for k in limits))
    return result


def save(report):
    tmp = Path("results.tmp")
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    tmp.replace("results.json")


def update():
    b2 = read(root/"B2/results.json")
    if not any(h["epsilon"] == 1.5625e-6 for h in b2["history"]):
        return False
    subprocess.run(["rsync", "-a", "--include=*/", "--include=results.json", "--include=epsilon-*.json",
                    "--exclude=*", "spark-6ad0:MBRefData-runs/diatomics2021/dz-forte2/", "spark-6ad0/"],
                   check=True, timeout=180)
    bf = read(remote/"BF/results.json")
    if not any(h["epsilon"] == 6.25e-6 for h in bf["history"]):
        return False
    config = read(root/"input.json")
    def process(name, validation):
        base = remote if (remote/name/"results.json").exists() else root
        if not (base/name/"results.json").exists():
            return dict(status="waiting for first grid")
        try:
            return evaluate(base, name, config, validation)
        except (ValueError, AssertionError, FileNotFoundError) as error:
            return dict(status="ineligible", reason=str(error))
    tests = {name: process(name, True) for name in controls}
    passed = all(row.get("passed") for row in tests.values())
    report = dict(limits=limits, validation=tests, validation_passed=passed,
                  status="provisional estimates" if passed else "validation failed, diagnostic estimates only",
                  species={name: process(name, False) for name in config["molecules"]})
    save(report)
    print(time.ctime(), report["status"], flush=True)
    return all((base/name/"results.json").exists() and read(base/name/"results.json")["status"]=="converged"
               for name in config["molecules"]
               for base in [remote if (remote/name/"results.json").exists() else root])


if __name__ == "__main__":
    while True:
        try:
            if update():
                break
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            print(time.ctime(), repr(error), flush=True)
        time.sleep(900)
