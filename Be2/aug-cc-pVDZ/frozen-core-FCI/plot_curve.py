"""Plot total energies with independent vertical scales for the four terms."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

root=Path(__file__).resolve().parent
points=json.loads((root/"results.json").read_text())["points"]
r=np.array([p["distance_angstrom"] for p in points])
labels=[r"$X\,{}^1\Sigma_g^+$",r"$(1)\,{}^1\Pi_g$",r"$(1)\,{}^3\Sigma_u^+$",r"$(1)\,{}^3\Pi_g$"]
fig,axes=plt.subplots(2,2,figsize=(9.2,6.8),sharex=True,layout="constrained")
for k,(ax,label,color) in enumerate(zip(axes.flat,labels,["#145a76","#007f6d","#aa4f18","#78528a"])):
    energy=np.array([p["terms"][k]["total_energy_Eh"] for p in points])
    y=(energy-min(energy))*1000
    minima=np.where((y[1:-1]<y[:-2])&(y[1:-1]<y[2:]))[0]+1
    ax.plot(r,y,".-",ms=4,lw=1.2,color=color)
    ax.plot(r[minima],y[minima],"o",mfc="white",mec=color,ms=6)
    ax.set_title(label,loc="left",fontsize=14)
    ax.grid(axis="y",alpha=.2)
    ax.spines[["top","right"]].set_visible(False)
    if k==0:
        inset=ax.inset_axes([.34,.34,.62,.5])
        mask=r>=2.35
        inset.plot(r[mask],y[mask],".-",ms=2.5,lw=1,color=color)
        inset.plot(r[minima],y[minima],"o",ms=4,mfc="white",mec=color)
        inset.set_title("Well region (mEh)",fontsize=8)
        inset.yaxis.set_major_locator(MaxNLocator(3))
        inset.tick_params(labelsize=7)
for ax in axes[-1]:
    ax.set_xlabel("Be–Be distance (Å)")
for ax in axes[:,0]:
    ax.set_ylabel("Energy above sampled minimum (mEh)")
fig.suptitle("Be₂   ·   aug-cc-pVDZ frozen-core FCI",fontsize=16)
fig.savefig(root/"curve.png",dpi=170)
