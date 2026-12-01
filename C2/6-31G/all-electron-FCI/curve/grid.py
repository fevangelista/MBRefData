import json
from pathlib import Path

root = Path(__file__).resolve().parent
cfg = json.loads((root / "input.json").read_text())

def point_name(distance):
    return "R-" + (f"{distance:.2f}" if round(distance, 2) == distance else f"{distance:.3f}")

def save(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temp.replace(path)
