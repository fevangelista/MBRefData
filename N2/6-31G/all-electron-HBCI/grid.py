"""Read the HBCI grid and common all-electron Hamiltonian options."""
import json
from pathlib import Path

settings = json.loads(Path(__file__).with_name("input.json").read_text())
target = 1e-6
screening_target = 2e-8
uncertainty_multiplier = 4.0
