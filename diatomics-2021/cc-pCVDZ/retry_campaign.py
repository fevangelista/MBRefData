"""Run assigned species sequentially, skipping spin-rejected thresholds."""
import subprocess
import sys

from campaign import cfg, root, run


def rejected_log(log):
    if not log.exists():
        return False
    with log.open("rb") as stream:
        stream.seek(max(0, log.stat().st_size - 2048))
        tail = stream.read()
    return b"assert abs(s2-spin*(spin+2)/4)<1e-4" in tail and b"AssertionError:" in tail


def spin_failure(error):
    args = error.cmd
    if len(args) < 6 or not str(args[2]).endswith("compute.py"):
        return False
    species, distance, epsilon = args[3:6]
    r = float(distance)
    folder = root / species / f"R-{r:.3f}" if r else root / "atoms" / species
    log = folder / f"epsilon-{float(epsilon):.6g}.out"
    return rejected_log(log)


def run_species(species, thresholds):
    failed = [e for e in thresholds
              if any(rejected_log(log) and not log.with_suffix(".json").exists()
                     for log in (root / species).glob(f"R-*/epsilon-{e:.6g}.out"))]
    cfg["variational_thresholds"] = [e for e in thresholds if not failed or e < min(failed)]
    while cfg["variational_thresholds"]:
        try:
            run(species)
            return
        except subprocess.CalledProcessError as error:
            if not spin_failure(error):
                raise
            failed = float(error.cmd[5])
            print(species, "spin check failed at", failed, flush=True)
            cfg["variational_thresholds"] = [e for e in thresholds if e < failed]
    raise RuntimeError("No tighter threshold remains")


if __name__ == "__main__":
    thresholds = cfg["variational_thresholds"].copy()
    failures = []
    for name in sys.argv[1:]:
        try:
            run_species(name, thresholds)
        except (RuntimeError, ValueError, subprocess.SubprocessError, AssertionError) as error:
            print(name, "incomplete", repr(error), flush=True)
            failures.append(name)
    if failures:
        sys.exit("Unfinished: " + ", ".join(failures))
