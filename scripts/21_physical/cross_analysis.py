import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp21_physical")
sc = pd.read_csv(OUT + r"\circulation_accessibility_scoring.csv")
lodo = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "lodo_direction_stability.csv"))
post = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "ligand_supply_posterior.csv"))

# EDN1 分层
print("=== EDN1 路径分层 ===")
print(sc[sc.ligand_symbol == "EDN1"][["path_id", "receptor_partner",
      "circulation_tier", "c_plasma_pM", "affinity_median_nM",
      "enrichment_needed_20pct"]].to_string(index=False))

# 严格稳健配体（LODO 稳定 + PSC≥0.1 + normal≥0.01）
print("\n=== lodo 表结构 ===")
print(lodo.columns.tolist(), lodo.shape)

# 供给侧：每个配体取最稳健/最高 PSC 信号
agg = post.groupby("ligand_symbol").agg(
    max_PSC=("PSC", "max"), max_normal=("normal", "max"),
    max_logFC=("logFC_PSC", "max")).reset_index()
strict = agg[(agg.max_PSC >= 0.1) & (agg.max_normal >= 0.01)]
strict_lig = set(strict.ligand_symbol)
print("\n供给侧强信号配体数:", len(strict_lig))

# 与 Tier1/Tier2 交集
good = sc[sc.circulation_tier.isin(["Tier1_循环可达", "Tier2_需局部富集"])]
inter = good[good.ligand_symbol.isin(strict_lig)]
print("=== 供给侧强信号 × 循环可达/需富集 路径 ===", len(inter))
cols = ["ligand_symbol", "receptor_partner", "circulation_tier",
        "c_plasma_pM", "affinity_median_nM", "theta_no_enrichment",
        "enrichment_needed_20pct"]
print(inter[cols].sort_values(["circulation_tier",
      "theta_no_enrichment"], ascending=[True, False]).to_string(index=False))
