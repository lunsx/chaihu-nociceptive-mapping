# -*- coding: utf-8 -*-
"""Re-draw the round-2 affinity/occupancy figures with colorblind-safe encoding.

Reads the repository pair-affinity table and writes PNG/PDF into figures/.
Tier is encoded by both a ColorBrewer Dark2 color and a hatch pattern, so the
tier remains distinguishable without relying on hue alone (colorblind readers
and grayscale print). Values are read from the CSV, not typed in.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

REPO = Path(__file__).resolve().parents[2]
CSV = REPO / "data" / "processed_small" / "decimap3_full" / "wp26_pair_affinity" / "pair_affinity_round2.csv"
FIG = REPO / "figures"

# ColorBrewer Dark2 (colorblind-safe) + hatch as a second visual channel.
TIER_STYLE = {
    "Tier1":      {"color": "#1b9e77", "hatch": "",    "label": "Tier1"},
    "Tier2":      {"color": "#d95f02", "hatch": "///",  "label": "Tier2"},
    "Tier3局部":  {"color": "#7570b3", "hatch": "xxx", "label": "Tier3 (local)"},
}

r = pd.read_csv(CSV).sort_values("E20").reset_index(drop=True)
y = list(range(len(r)))
colors = [TIER_STYLE[t]["color"] for t in r.physics_tier]
hatches = [TIER_STYLE[t]["hatch"] for t in r.physics_tier]

# --- E20 figure ---
fig, ax = plt.subplots(figsize=(9, 8))
bars = ax.barh(y, r.E20, color=colors, edgecolor="black", linewidth=0.5)
for bar, h in zip(bars, hatches):
    bar.set_hatch(h)
ax.set_yticks(y)
ax.set_yticklabels(r.ligand_receptor, fontsize=9)
ax.invert_yaxis()
ax.set_xscale("log")
ax.set_xlabel("Enrichment factor for 20% occupancy, $E_{20}$ (log scale)", fontsize=11)
ax.set_title("Pair-specific affinity curation: $E_{20}$ across 22 recovered paths", fontsize=12)
ax.axvline(10, color="#444444", ls="--", lw=1.2)
ax.axvline(100, color="#444444", ls="--", lw=1.2)
ax.text(10.5, 0.97, "Tier1\n$E_{20}\\leq10$", color="#444444", fontsize=8, va="top", transform=ax.get_xaxis_transform())
ax.text(105, 0.97, "Tier2\n$E_{20}\\leq100$", color="#444444", fontsize=8, va="top", transform=ax.get_xaxis_transform())
handles = [Patch(facecolor=s["color"], hatch=s["hatch"], edgecolor="black", label=s["label"])
           for s in TIER_STYLE.values()]
ax.legend(handles=handles, loc="lower right", fontsize=9, frameon=True)
ax.grid(axis="x", ls=":", alpha=0.4)
plt.tight_layout()
fig.savefig(FIG / "fig_round2_affinity.png", dpi=300)
fig.savefig(FIG / "fig_round2_affinity.pdf")
plt.close(fig)

# --- Occupancy figure ---
fig2, ax2 = plt.subplots(figsize=(9, 8))
bars2 = ax2.barh(y, r.theta, color=colors, edgecolor="black", linewidth=0.5)
for bar, h in zip(bars2, hatches):
    bar.set_hatch(h)
ax2.set_yticks(y)
ax2.set_yticklabels(r.ligand_receptor, fontsize=9)
ax2.invert_yaxis()
ax2.set_xlabel("Baseline plasma occupancy $\\theta_0$", fontsize=11)
ax2.set_title("Pair-specific curation: baseline receptor occupancy", fontsize=12)
ax2.axvline(0.2, color="#444444", ls="--", lw=1.2)
ax2.text(0.205, 0.97, "20% occupancy", color="#444444", fontsize=8, va="top", transform=ax2.get_xaxis_transform())
handles2 = [Patch(facecolor=s["color"], hatch=s["hatch"], edgecolor="black", label=s["label"])
            for s in TIER_STYLE.values()]
ax2.legend(handles=handles2, loc="lower right", fontsize=9, frameon=True)
ax2.grid(axis="x", ls=":", alpha=0.4)
plt.tight_layout()
fig2.savefig(FIG / "fig_round2_occupancy.png", dpi=300)
fig2.savefig(FIG / "fig_round2_occupancy.pdf")
plt.close(fig2)

print("saved fig_round2_affinity and fig_round2_occupancy (png/pdf)")
