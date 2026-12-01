import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp23_falsifier")

# ============ 主表（856 路径，含物理 final_tier）============
cs = pd.read_csv(os.path.join(str(PATHS["work"]), "wp21_physical", "circulation_score_refined.csv"))

# ============ 1. 供给侧：配体稳健标记 ============
lodo = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "lodo_direction_stability.csv"))
lodo = lodo[["ligand_symbol", "cell_type", "direction_consistent"]]
supply = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "ligand_supply_posterior.csv"))
smerge = lodo.merge(supply, on=["ligand_symbol", "cell_type"], how="left")
# 严格稳健：方向一致 + PSC≥0.1 + normal≥0.01
smerge["strict_robust"] = (smerge.direction_consistent &
                           (smerge.PSC >= 0.1) & (smerge.normal >= 0.01))
lig_supply = smerge.groupby("ligand_symbol").agg(
    any_strict=("strict_robust", "any"),
    any_direction=("direction_consistent", "any"),
    max_logFC=("logFC_PSC", "max")).reset_index()

# ============ 2. 响应侧：受体 DRG 可测标记 ============
ra = pd.read_csv(os.path.join(str(PATHS["work"]), "wp22_response", "receptor_abundance.csv"))
# 单蛋白受体按 receptor_partner；复合物受体的亚基已在 receptor_abundance 中以复合受体名登记
rec_resp = ra.groupby("receptor_partner").agg(
    detectable=("zero_mrna_flag", lambda z: (~z).any()),
    max_mrna=("receptor_mrna", "max"),
    max_protein=("protein_rel_median", "max")).reset_index()

# ============ 3. 遗传锚点（prior_provenance，仅 EDN1 有锚点）============
prior = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "prior_provenance.csv"))
anchored_lig = set(prior.loc[prior.iloc[:, 0].notna(),
                   prior.columns[0]])  # 占位，下面单独判断

# ============ 整合 ============
df = cs.merge(lig_supply, on="ligand_symbol", how="left")
df = df.merge(rec_resp, on="receptor_partner", how="left")
df["any_strict"] = df["any_strict"].fillna(False)
df["any_direction"] = df["any_direction"].fillna(False)
df["detectable"] = df["detectable"].fillna(False)

# 遗传锚点：EDN1 有，其余无
df["genetic_anchor"] = np.where(df.ligand_symbol == "EDN1", "anchored", "none")

# ============ 四维证伪布尔 ============
df["fail_supply"] = ~df.any_strict
df["fail_physical"] = df.final_tier.isin(
    ["剔除_误关联", "前体_需加工后评估"])
df["fail_response"] = ~df.detectable

# 存活判据：供给稳健 + 受体可测 + 物理非误关联/前体
df["survives_falsification"] = (~df.fail_supply) & (~df.fail_response) & \
                                (~df.fail_physical)

# ============ Tier 分层 ============
def tier(r):
    if r.final_tier == "剔除_误关联":
        return "剔除_误关联"
    if r.fail_response:
        return "剔除_受体DRG不可测"
    if not r.any_strict:
        return "Tier3_供给不稳健"
    if r.final_tier == "Tier1_循环可达":
        return "Tier1_循环可达+供给稳健"
    if r.final_tier == "Tier2_需局部富集":
        return "Tier2_需局部富集+供给稳健"
    if r.final_tier in ("Tier3_仅局部旁分泌", "Tier3_仅局部(膜锚定)"):
        return "Tier3_局部旁分泌+供给稳健"
    if r.final_tier == "前体_需加工后评估":
        return "前体_需加工"
    return "Tier3_其他"

df["evidence_tier"] = df.apply(tier, axis=1)
print("=== 证伪后 Tier 分布 ===")
print(df["evidence_tier"].value_counts())
print("\n存活路径数:", int(df.survives_falsification.sum()))

df.to_csv(OUT + r"\falsifier_results.csv", index=False, encoding="utf-8-sig")
print("已保存 falsifier_results.csv")
