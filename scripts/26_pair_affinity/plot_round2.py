import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
r = pd.read_csv(D + "pair_affinity_round2.csv").sort_values("E20")

colors = {"Tier1": "#2c7fb8", "Tier2": "#f0a830", "Tier3局部": "#d9534f"}
bar_colors = [colors[t] for t in r.physics_tier]

fig, ax = plt.subplots(figsize=(9, 8))
y = range(len(r))
ax.barh(list(y), r.E20, color=bar_colors, edgecolor="black", linewidth=0.5)
ax.set_yticks(list(y))
ax.set_yticklabels(r.ligand_receptor, fontsize=9)
ax.invert_yaxis()
ax.set_xscale("log")
ax.set_xlabel("Enrichment factor for 20% occupancy, $E_{20}$ (log scale)", fontsize=11)
ax.set_title("Pair-specific affinity curation: $E_{20}$ across 22 recovered paths", fontsize=12)
ax.axvline(10, color="green", ls="--", lw=1.2)
ax.axvline(100, color="purple", ls="--", lw=1.2)
ax.text(10.5, len(r) - 0.3, "Tier1\n$E_{20}\\leq10$", color="green", fontsize=8, va="top")
ax.text(105, len(r) - 0.3, "Tier2\n$E_{20}\\leq100$", color="purple", fontsize=8, va="top")

from matplotlib.patches import Patch
en_label = {"Tier1": "Tier1", "Tier2": "Tier2", "Tier3局部": "Tier3 (local)"}
handles = [Patch(facecolor=colors[t], edgecolor="black", label=en_label[t]) for t in colors]
ax.legend(handles=handles, loc="lower right", fontsize=9, frameon=True)
ax.grid(axis="x", ls=":", alpha=0.4)
plt.tight_layout()
fig.savefig(D + "fig_round2_affinity.png", dpi=300)
fig.savefig(D + "fig_round2_affinity.pdf")
print("saved fig_round2_affinity.png/pdf")

# 第二张：占据 theta
fig2, ax2 = plt.subplots(figsize=(9, 8))
ax2.barh(list(y), r.theta, color=bar_colors, edgecolor="black", linewidth=0.5)
ax2.set_yticks(list(y)); ax2.set_yticklabels(r.ligand_receptor, fontsize=9)
ax2.invert_yaxis()
ax2.set_xlabel("Baseline plasma occupancy $\\theta_0$", fontsize=11)
ax2.set_title("Pair-specific curation: baseline receptor occupancy", fontsize=12)
ax2.axvline(0.2, color="green", ls="--", lw=1.2)
ax2.text(0.205, len(r) - 0.3, "20% occupancy", color="green", fontsize=8, va="top")
ax2.grid(axis="x", ls=":", alpha=0.4)
plt.tight_layout()
fig2.savefig(D + "fig_round2_occupancy.png", dpi=300)
fig2.savefig(D + "fig_round2_occupancy.pdf")
print("saved fig_round2_occupancy.png/pdf")
