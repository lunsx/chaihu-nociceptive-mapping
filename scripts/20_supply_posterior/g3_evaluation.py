import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd
import numpy as np

post_w = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "ligand_supply_posterior.csv"))
stab = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "lodo_direction_stability.csv"))
long = pd.read_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "ligand_supply_long.csv"))

m = stab.merge(post_w, on=["ligand_symbol", "cell_type", "logFC_PSC"], how="left")

# 严格 G3：方向稳定 + PSC 有实质表达 + normal 非纯零
strict = m[(m["direction_consistent"]) &
           (m["PSC"] >= 0.1) &
           (m["normal"] >= 0.01)].copy()
print("严格稳健组合(稳定+PSC≥0.1+normal≥0.01):", len(strict))
print("涉及独立配体:", strict["ligand_symbol"].nunique())

# 仅方向稳定（不设表达门槛）
print("全部方向稳定组合:", m["direction_consistent"].sum())

# 分档看稳定性与表达
print("\n=== 按 PSC 表达量分档的方向稳定率 ===")
for lo, hi, lab in [(0,0.05,"0-0.05"),(0.05,0.2,"0.05-0.2"),
                    (0.2,0.5,"0.2-0.5"),(0.5,99,">0.5")]:
    seg = m[(m["PSC"]>=lo)&(m["PSC"]<hi)]
    if len(seg):
        print(f"{lab:9s} n={len(seg):5d} 稳定率={seg['direction_consistent'].mean():.3f}")

print("\n=== 严格稳健 top 20（按 logFC）===")
print(strict.nlargest(20,"logFC_PSC")[
    ["ligand_symbol","cell_type","normal","PSC","logFC_PSC"]].to_string(index=False))

# EDN1 专项
print("\n=== EDN1 供给后验 ===")
e = post_w[post_w["ligand_symbol"]=="EDN1"][
    ["cell_type","normal","PSC","logFC_PSC"]].sort_values("logFC_PSC",ascending=False)
print(e.to_string(index=False))
es = stab[stab["ligand_symbol"]=="EDN1"][
    ["cell_type","logFC_PSC","direction_consistent"]]
print("\nEDN1 留一稳定性:")
print(es.to_string(index=False))
