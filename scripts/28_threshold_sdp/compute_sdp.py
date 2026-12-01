"""
WP32 threshold robustness: Same-Decision Probability (SDP) for E20 tiers.

The baseline rule assigns Tier1 when E20 <= 10, Tier2 when E20 <= 100, else
Tier3. Here we scan a threshold grid and compute, for every path with an E20,
the fraction of grid combinations that keep the baseline tier unchanged
(SDP). Low SDP paths are flagged as threshold-sensitive.

Grid: T1 in {5, 10, 20}, T2 in {50, 100, 200} (9 combinations).
"""

import os
import itertools
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(
    REPO, "data", "processed_small", "decimap3_full",
    "wp26_pair_affinity", "falsifier_results_updated.csv",
)
OUT_DIR = os.path.join(
    REPO, "data", "processed_small", "decimap3_full", "wp28_threshold_sdp",
)
FIG_DIR = os.path.join(REPO, "figures")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

T1_GRID = [5, 10, 20]
T2_GRID = [50, 100, 200]
BASE_T1, BASE_T2 = 10, 100


def tier(e20, t1, t2):
    if pd.isna(e20):
        return np.nan
    if e20 <= t1:
        return 1
    if e20 <= t2:
        return 2
    return 3


def main():
    df = pd.read_csv(SRC)
    df["E20"] = df["round2_E20"].fillna(df["pair_E20"])
    d = df[df["E20"].notna()].copy().reset_index(drop=True)

    combos = list(itertools.product(T1_GRID, T2_GRID))
    base_tier = [tier(e, BASE_T1, BASE_T2) for e in d["E20"]]

    rows = []
    tier_matrix = []
    for i, e in enumerate(d["E20"]):
        tiers = [tier(e, t1, t2) for t1, t2 in combos]
        base = base_tier[i]
        sdp = float(np.mean([t == base for t in tiers]))
        n_flip = int(np.sum([t != base for t in tiers]))
        rows.append({
            "path_id": d.loc[i, "path_id"],
            "ligand_symbol": d.loc[i, "ligand_symbol"],
            "receptor_partner": d.loc[i, "receptor_partner"],
            "E20": round(float(e), 4),
            "base_tier": int(base),
            "SDP": round(sdp, 3),
            "n_threshold_flip": n_flip,
            "robustness": "stable" if sdp == 1.0 else "threshold-sensitive",
        })
        tier_matrix.append(tiers)

    out = pd.DataFrame(rows)
    tier_arr = np.array(tier_matrix)

    combo_labels = [f"T1={t1}/T2={t2}" for t1, t2 in combos]
    tier_df = pd.DataFrame(tier_arr, columns=combo_labels)
    result = pd.concat([out, tier_df], axis=1)
    result.to_csv(
        os.path.join(OUT_DIR, "threshold_sdp_table.csv"),
        index=False, encoding="utf-8-sig",
    )

    # Grid-level tier counts
    grid_counts = []
    for j, label in enumerate(combo_labels):
        col = tier_arr[:, j]
        grid_counts.append({
            "threshold": label,
            "Tier1": int((col == 1).sum()),
            "Tier2": int((col == 2).sum()),
            "Tier3": int((col == 3).sum()),
        })
    grid_df = pd.DataFrame(grid_counts)
    grid_df.to_csv(
        os.path.join(OUT_DIR, "threshold_sdp_grid_counts.csv"),
        index=False, encoding="utf-8-sig",
    )

    summary = {
        "n_paths_with_E20": len(out),
        "stable_SDP1": int((out.robustness == "stable").sum()),
        "threshold_sensitive": int((out.robustness == "threshold-sensitive").sum()),
        "median_SDP": round(float(out.SDP.median()), 3),
        "min_SDP": round(float(out.SDP.min()), 3),
    }
    pd.DataFrame([summary]).to_csv(
        os.path.join(OUT_DIR, "threshold_sdp_summary.csv"),
        index=False, encoding="utf-8-sig",
    )

    print("Paths with E20:", summary["n_paths_with_E20"])
    print("Stable (SDP=1):", summary["stable_SDP1"])
    print("Threshold-sensitive:", summary["threshold_sensitive"])
    print("Median SDP:", summary["median_SDP"], "Min SDP:", summary["min_SDP"])
    print("\nThreshold-sensitive paths:")
    print(out[out.robustness == "threshold-sensitive"]
          [["path_id", "ligand_symbol", "E20", "base_tier", "SDP"]].to_string(index=False))
    print("\nGrid tier counts:")
    print(grid_df.to_string(index=False))

    # Heatmap (colorblind-friendly: blue/white/orange diverging)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap

        order = out.sort_values(["base_tier", "E20"]).index.tolist()
        mat = tier_arr[order, :]
        labels_y = [f"{out.loc[i,'ligand_symbol']}→{out.loc[i,'receptor_partner']}"
                    for i in order]
        cmap = ListedColormap(["#2c7fb8", "#7fcdbb", "#fec44f"])

        fig, ax = plt.subplots(figsize=(9, max(4, 0.35 * len(order))))
        ax.imshow(mat, aspect="auto", cmap=cmap, vmin=1, vmax=3)
        ax.set_xticks(range(len(combo_labels)))
        ax.set_xticklabels(combo_labels, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(labels_y, fontsize=7)
        for r in range(mat.shape[0]):
            for c in range(mat.shape[1]):
                ax.text(c, r, str(int(mat[r, c])), ha="center", va="center",
                        fontsize=7, color="black")
        ax.set_title("E20 tier under threshold grid (1=Tier1, 2=Tier2, 3=Tier3)")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig_threshold_sdp.png"), dpi=200)
        fig.savefig(os.path.join(FIG_DIR, "fig_threshold_sdp.pdf"))
        print("\nHeatmap saved to figures/fig_threshold_sdp.png/.pdf")
    except Exception as exc:  # pragma: no cover - plotting is optional
        print("Plotting skipped:", exc)


if __name__ == "__main__":
    main()
