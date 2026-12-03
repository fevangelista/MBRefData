"""Summarize completed matrix-vector timings and count symmetry-resolved FCI spaces."""
import itertools
import json
import math
import operator
from collections import Counter
from functools import reduce
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
raw = [json.loads(p.read_text()) for p in sorted(here.glob("timing-*.json"))]
if not raw:
    raise SystemExit("Run time_sigma.py first")
assert len({r["hamiltonian_sha256"] for r in raw}) == 1
np.testing.assert_allclose([r["output_norm_Eh"] for r in raw],raw[0]["output_norm_Eh"],rtol=1e-10)
with np.load(here/"hamiltonian.npz") as file:
    nuclear = float(file["scalar_Eh"])
    v = file["V"][:6,:6,:6,:6]
    rhf = nuclear + 2*np.trace(file["h"][:6,:6]) + 2*np.einsum("ijij",v) - np.einsum("ijji",v)
    labels = file["orbital_irreps"].tolist()
strings = {k: Counter(reduce(operator.xor,occ,0) for occ in itertools.combinations(labels,k))
           for k in (5,6,7)}

def dimension(na, nb, irrep):
    return sum(strings[na][i]*strings[nb][i ^ irrep] for i in range(8))

blocks = {}
for irrep,label in enumerate(["Ag","B1g","B2g","B3g","Au","B1u","B2u","B3u"]):
    n0, n1 = dimension(6,6,irrep), dimension(7,5,irrep)
    blocks[label] = {"Ms0_determinants":n0,"singlet_csfs":n0-n1}
assert sum(b["Ms0_determinants"] for b in blocks.values()) == math.comb(18,6)**2
assert all((b["n_csfs"],b["n_determinants"]) ==
           (blocks["Ag"]["singlet_csfs"],blocks["Ag"]["Ms0_determinants"]) for b in raw)
result = {"nuclear_repulsion_Eh":nuclear,"rhf_total_energy_Eh":float(rhf),"status":"timing only","machine":"Apple M1 Max, 64 GiB unified memory",
          "basis":"6-31G","electrons":12,"spatial_orbitals":18,"frozen_core":0,
          "all_irreps_Ms0_determinants":math.comb(18,6)**2,"D2h_dimensions":blocks,
          "timings":raw,"fci_states":[]}
(here/"results.json").write_text(json.dumps(result,indent=2)+"\n")
