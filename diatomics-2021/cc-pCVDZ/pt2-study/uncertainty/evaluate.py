"""Replay each threshold decision using only information available at that step."""
import json
from pathlib import Path

folder = Path(__file__).parent
data = json.loads((folder / "inputs.json").read_text())
limits = data["limits"]


def difference(a, b):
    return {k: abs(a[k] - b[k]) for k in limits}


def score(delta):
    return max(delta[k] / limit for k, limit in limits.items())


trials = []
for name, history in data["histories"].items():
    for i in range(1, len(history) - 1):
        current = history[i]
        direct = current["direct"]
        gap = difference(direct, current["extrapolated"])
        error = difference(direct, history[-1]["direct"])
        change = difference(direct, history[i-1]["direct"])
        trials.append(dict(species=name, skipped=len(history)-1-i, epsilon=current["epsilon"],
                           gap=gap, error=error, change=change, gap_score=score(gap),
                           error_score=score(error), change_score=score(change),
                           stop=score(gap)<=1, direct_pass=score(error)<=1))

summary = {}
for skip in (1, 2, 3):
    rows = [r for r in trials if r["skipped"] == skip]
    accepted = [r for r in rows if r["stop"]]
    summary[skip] = dict(eligible=len(rows), stopped=len(accepted),
                         false_stops=[r["species"] for r in accepted if not r["direct_pass"]],
                         deferred=[r["species"] for r in rows if not r["stop"]],
                         direct_passes=sum(r["direct_pass"] for r in rows),
                         gap_covers_error={k:sum(r["gap"][k]>=r["error"][k] for r in rows) for k in limits})
def replay(rule):
    first = {}
    for row in trials:
        if rule(row):
            first.setdefault(row["species"], row)
    return dict(grids_saved={name: r["skipped"] for name, r in first.items()},
                false_stops=[name for name, r in first.items() if not r["direct_pass"]],
                total_grids_saved=sum(r["skipped"] for r in first.values()))


policies = dict(gap=replay(lambda r: r["stop"]),
                half_tolerance=replay(lambda r: r["gap_score"] <= .5),
                one_stable_change=replay(lambda r: r["change_score"] <= 1),
                both=replay(lambda r: r["stop"] and r["change_score"] <= 1))
report = dict(limits=limits, summary=summary, sequential_replay=policies, trials=trials)
(folder / "results.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
