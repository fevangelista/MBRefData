"""Plot the two term crossings used to select the bond grid."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
records = json.loads((root/"results.json").read_text())["measurements"]
grid = json.loads((root.parent/"all-electron-FCI/input.json").read_text())["distances_angstrom"]
fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.7), layout="constrained")
colors = {0.002:"#777777",0.0005:"#007766",0.00025:"#aa4400"}
markers = {0.002:"x",0.0005:"s",0.00025:"o"}
for ax,key,title,limits in [
    (axes[0],"delta_minus_Bprime_Eh","B ¹Δg relative to B′ ¹Σg⁺",(1.29,1.36)),
    (axes[1],"delta_minus_X_Eh","B ¹Δg relative to X ¹Σg⁺",(1.795,1.833)),
]:
    ax.axhline(0,color="black",lw=0.9)
    for eps,color in colors.items():
        pts = [(r["distance_angstrom"],r[key]*1000) for r in records if r.get(key) is not None
               and r["epsilon_var"] == eps and limits[0] < r["distance_angstrom"] < limits[1]]
        if pts:
            x,y=zip(*pts)
            ax.plot(x,y,marker=markers[eps],color=color,lw=1.1,ms=5,label=f"{eps:g}")
    ticks=[r for r in grid if limits[0]<r<limits[1]]
    ax.plot(ticks,[0.015]*len(ticks),"|",color="#596474",transform=ax.get_xaxis_transform(),ms=6)
    ax.set(xlim=limits,xlabel="C–C distance (Å)",title=title)
    ax.grid(axis="y",alpha=.2)
    ax.tick_params(axis="x",labelrotation=15)
    ax.legend(title="Selection ε (Eh)",frameon=False,fontsize=8,title_fontsize=8)
axes[0].set_ylabel("HBCI + PT2 energy difference (mEh)")
fig.savefig(root/"crossings.png",dpi=180)
