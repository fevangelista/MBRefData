"""Plot the verified insertion energies and spin-summed occupation spectra."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

root = Path(__file__).resolve().parent
data = json.loads((root / "results.json").read_text())
points = sorted(data["points"], key=lambda p: p["R_bohr"])
r = np.array([p["R_bohr"] for p in points])
colors = ["#323c52", "#965a08", "#13749b", "#ce5637", "#268466", "#8255a0"]
labels = {1: "Singlets  ¹A₁", 3: "Triplets  ³A₁"}
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelcolor": "#283546", "text.color": "#202c3a",
                     "svg.fonttype": "none", "pdf.fonttype": 42})

def finish(fig, stem):
    for ext in ["png", "pdf"]:
        fig.savefig(root / f"{stem}.{ext}", dpi=185, bbox_inches="tight")
    plt.close(fig)

def block(spin, rank):
    return [next(s for s in p["states"] if s["multiplicity"]==spin and s["root"]==rank)
            for p in points]

fig, axes = plt.subplots(1,2,figsize=(11,4.3),sharey=True,layout="constrained")
for ax, spin in zip(axes, [1,3]):
    minimum = data["sampled_root_1_to_2_gap_minima"][str(spin)]
    ax.axvline(minimum["R_bohr"], color="#86909c", ls="--", lw=1)
    for rank, color in enumerate(colors[:4],1):
        energy = [s["total_energy_Eh"] for s in block(spin,rank)]
        ax.plot(r,energy,".-",color=color,lw=1.8,ms=3.3,label=f"Root {rank}")
    ax.set(title=labels[spin],xlabel="Insertion coordinate R (bohr)",xlim=(-0.04,4.04))
    ax.grid(axis="y",alpha=.18)
    ax.set_title(f"{labels[spin]}    ·    minimum gap {1000*minimum['gap_Eh']:.2f} mEh", fontsize=12)
axes[0].set_ylabel("FCI total energy (Eh)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center",ncol=4,frameon=False)
fig.suptitle("BeH₂ insertion  ·  Four lowest A₁ roots of each spin",fontsize=15)
finish(fig,"energy-curves")

fig, axes = plt.subplots(2,2,figsize=(10.5,6.9),sharex="col",sharey=True,layout="constrained")
for col,spin in enumerate([1,3]):
    center = data["sampled_root_1_to_2_gap_minima"][str(spin)]["R_bohr"]
    mask = np.abs(r-center)<=0.201
    for row,rank in enumerate([1,2]):
        ax=axes[row,col]
        occ=np.array([s["natural_occupations"] for s in block(spin,rank)])[mask]
        ax.plot(r[mask],occ[:,6:],color="#c1c5ca",lw=.8)
        ax.axvline(center,color="#86909c",ls="--",lw=1)
        for i,color in enumerate(colors):
            ax.plot(r[mask],occ[:,i],".-",color=color,lw=1.7,ms=3.5)
        ax.set(ylim=(-.045,2.06),title=f"{labels[spin]}   ·   root {rank}",xlim=(r[mask][0]-.004,r[mask][-1]+.004))
        ax.xaxis.set_major_locator(MultipleLocator(.1))
        ax.grid(axis="y",alpha=.18)
        if col==0: ax.set_ylabel("Occupation (electrons)")
        if row==1: ax.set_xlabel("Insertion coordinate R (bohr)")
    axes[0,col].set_title(f"{labels[spin]}   ·   root 1   ·   Rₘᵢₙ = {center:.2f}", fontsize=12)
handles=[Line2D([],[],color=c,label=f"n{i}") for i,c in enumerate(colors,1)]
handles.append(Line2D([],[],color="#c1c5ca",label="n7–n28"))
fig.legend(handles=handles,loc="outside lower center",ncol=7,frameon=False)
fig.suptitle("Natural occupations around the minimum gap between roots 1 and 2",fontsize=15)
finish(fig,"natural-occupations")
