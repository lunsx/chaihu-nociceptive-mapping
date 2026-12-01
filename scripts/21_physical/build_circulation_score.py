import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp21_physical")

# ============ 数据加载 ============
reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))
phys = pd.read_csv(OUT + r"\ligand_physical_features.csv")
aff = pd.read_csv(OUT + r"\receptor_affinity_summary.csv")
blood = pd.read_csv(OUT + r"\ligand_blood_concentration.csv")

# 配体物理特征（取配体级）
phys_l = phys[["ligand_uniprot", "kDa", "GPI_anchor",
               "single_pass_membrane", "secreted"]].drop_duplicates(
    "ligand_uniprot")

# 血浆浓度：优先 IM，缺失用 MS
b = blood.copy()
b["blood_pg_per_L"] = b["blood_IM_pg_per_L"].fillna(b["blood_MS_pg_per_L"])
b["blood_source"] = np.where(b["blood_IM_pg_per_L"].notna(), "IM",
                      np.where(b["blood_MS_pg_per_L"].notna(), "MS", "none"))
b = b[["ligand_ensembl", "blood_pg_per_L", "blood_source"]]

# ============ 关联到 path ============
df = reg.merge(phys_l, on="ligand_uniprot", how="left")
df = df.merge(b, on="ligand_ensembl", how="left")
# 单蛋白受体关联 Kd；复合物受体无单一 Kd
df = df.merge(aff[["receptor_partner", "affinity_source",
                   "affinity_median_nM"]], on="receptor_partner", how="left")

# ============ 单位转换 ============
# 血浆 pg/L -> M（用配体 MW，kDa*1000）
mw = df["kDa"] * 1000.0
df["c_plasma_M"] = df["blood_pg_per_L"] * 1e-12 / mw
df["c_plasma_pM"] = df["c_plasma_M"] / 1e-12
df["Kd_M"] = df["affinity_median_nM"] * 1e-9

# ============ 无富集占据（核心物理判据）============
df["c_over_Kd"] = df["c_plasma_M"] / df["Kd_M"]
df["theta_no_enrichment"] = df["c_plasma_M"] / (df["c_plasma_M"] + df["Kd_M"])

# 达到 20% 占据所需富集倍数：L 需 = 0.25 Kd，enrich = 0.25 Kd / c_plasma
df["enrichment_needed_20pct"] = (0.25 * df["Kd_M"]) / df["c_plasma_M"]

# ============ 物理可及性标志 ============
df["is_soluble"] = (~df["GPI_anchor"].fillna(False)) & \
                   (~df["single_pass_membrane"].fillna(False)) & \
                   (~df["membrane_associated"].fillna(False))

# ============ Tier 分层 ============
def tier(r):
    if r["receptor_is_complex"]:
        return "Tier_复合物(无单一Kd)"
    if pd.isna(r["Kd_M"]) or pd.isna(r["c_plasma_M"]):
        return "Tier_数据不足"
    if not r["is_soluble"]:
        return "Tier3_仅局部(膜锚定)"
    e = r["enrichment_needed_20pct"]
    if e <= 10:
        return "Tier1_循环可达"
    if e <= 100:
        return "Tier2_需局部富集"
    return "Tier3_仅局部旁分泌"

df["circulation_tier"] = df.apply(tier, axis=1)
print("=== Tier 分布（856 条路径）===")
print(df["circulation_tier"].value_counts())

# Tier1 路径明细
t1 = df[df["circulation_tier"] == "Tier1_循环可达"]
print("\n=== Tier1 循环可达路径 ===", len(t1))
print(t1[["ligand_symbol", "receptor_partner", "c_plasma_pM",
          "affinity_median_nM", "theta_no_enrichment",
          "enrichment_needed_20pct"]].sort_values(
    "theta_no_enrichment", ascending=False).head(20).to_string(index=False))

df.to_csv(OUT + r"\circulation_accessibility_scoring.csv",
          index=False, encoding="utf-8-sig")
print("\n已保存 circulation_accessibility_scoring.csv，路径数:", len(df))
