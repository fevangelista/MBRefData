"""Plot C2 survey energies on the requested grid and resolve its two crossings."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

root = Path(__file__).resolve().parent
grid = json.loads((root.parent / "all-electron-FCI/input.json").read_text())["distances_angstrom"]
records = json.loads((root / "results.json").read_text())["measurements"]
energies = np.full((len(grid), 4), np.nan)
unresolved = []
for i, r in enumerate(grid):
    row = min((d for d in records if d["distance_angstrom"] == r), key=lambda d: d["epsilon_var"])
    blocks = json.loads((root / row["source"]).read_text())["blocks"]
    ag = blocks["Ag"]
    if row["term_assignment"] == "scout":
        c4 = np.diag(ag["C4"])
        energy = np.asarray(ag["Evar_plus_PT2_Eh"])
        singlet = np.abs(ag["S2"]) <= 0.02
        energies[i, :2] = np.sort(energy[(c4 >= 0.9) & singlet])
        energies[i, 2] = energy[(c4 <= -0.9) & singlet].item()
    else:
        unresolved.extend((r, e) for e in ag["Evar_plus_PT2_Eh"])
    pi = blocks["B2u"]
    if abs(pi["S2"][0]) <= 0.02:
        energies[i, 3] = pi["Evar_plus_PT2_Eh"][0]

plt.rcParams.update({"font.size": 10, "axes.spines.right": False, "axes.spines.top": False,
                     "axes.axisbelow": True, "pdf.fonttype": 42})
fig = plt.figure(figsize=(11.2, 8.0))
gs = fig.add_gridspec(2, 2, height_ratios=(2.3, 1), left=.095, right=.975,
                      bottom=.105, top=.82, hspace=.51, wspace=.32)
top = gs[0, :].subgridspec(1, 2, width_ratios=(1, 2.65), wspace=.22)
compressed, well = (fig.add_subplot(top[0, j]) for j in (0,1))
fig.text(.095, .965, "Low-lying singlet states of C₂", size=21, weight="bold", va="top")
fig.text(.095, .915, f"All-electron 6-31G  ·  HBCI + deterministic PT2  ·  {len(grid)} bond lengths",
         color="#435466", size=11)

styles = [
    (r"$X\,{}^1\Sigma_g^+$", "#205989", "o", "-"),
    (r"$B^{\prime}\,{}^1\Sigma_g^+$", "#a4500d", "s", "--"),
    (r"$B\,{}^1\Delta_g$", "#007768", "^", "-"),
    (r"$A\,{}^1\Pi_u$ candidate", "#80569b", "D", ":"),
]
for ax, lo, hi, title in [(compressed, .8, 1.1, "Compressed region"), (well, 1.1, 4.0, "Well and dissociation")]:
    mask = (np.array(grid) >= lo) & (np.array(grid) <= hi)
    x = np.array(grid)[mask]
    for values, (label, color, marker, line) in zip(energies.T, styles):
        ax.plot(x, values[mask], color=color, marker=marker, ls=line, lw=1.5, ms=3.3, label=label)
    unknown = [(r, e) for r, e in unresolved if lo <= r <= hi]
    if unknown:
        ax.scatter(*zip(*unknown), s=20, facecolor="none", edgecolor="#616974", lw=.9,
                   zorder=4, label=r"Unassigned $A_g$ roots")
    ax.set(xlabel="C–C distance (Å)")
    ax.set_title(title, loc="left", size=11, weight="bold")
    ax.grid(axis="y", alpha=.18)
    ax.plot(x, [.014]*len(x), "|", color="#78818a", ms=4, transform=ax.get_xaxis_transform())
compressed.set_ylabel(r"Total energy ($E_{\mathrm{h}}$)")
well.set_ylabel(r"Total energy ($E_{\mathrm{h}}$)")
fig.legend(*well.get_legend_handles_labels(), loc="center left",
           bbox_to_anchor=(.085,.876), ncol=5, frameon=False, columnspacing=1.8)

for ax, key, title, eps, endpoints, bracket in [
    (fig.add_subplot(gs[1, 0]), "delta_minus_Bprime_Eh", r"$E(B\,{}^1\Delta_g)-E(B^{\prime}\,{}^1\Sigma_g^+)$",
     5e-4, (1.30, 1.35), (1.325, 1.335)),
    (fig.add_subplot(gs[1, 1]), "delta_minus_X_Eh", r"$E(B\,{}^1\Delta_g)-E(X\,{}^1\Sigma_g^+)$",
     2.5e-4, (1.810, 1.825), (1.815, 1.820)),
]:
    pts = sorted((d["distance_angstrom"], 1000*d[key]) for d in records
                 if key in d and endpoints[0] <= d["distance_angstrom"] <= endpoints[1]
                 and d["epsilon_var"] == eps)
    ax.axvspan(*bracket, color="#dceeea", zorder=0)
    ax.axhline(0, color="#4a515b", lw=.9)
    ax.plot(*zip(*pts), "-o", color="#007768", lw=1.5, ms=4.5)
    ax.set_title(title, loc="left", fontsize=12)
    ax.set(xlabel="C–C distance (Å)", ylabel="Energy gap (mEh)")
    ax.set_xticks([r for r, e in pts])
    ax.yaxis.set_major_locator(MaxNLocator(4))
    ax.grid(axis="y", alpha=.18)

fig.text(.095, .028, "Top: tightest survey at each distance.  Bottom: shaded intervals bracket sign changes in the HBCI gaps.",
         fontsize=9, color="#435466")
for suffix in ("png", "pdf"):
    fig.savefig(root / f"c2-states.{suffix}", dpi=180)
