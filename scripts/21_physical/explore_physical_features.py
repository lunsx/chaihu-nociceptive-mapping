import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp21_physical")
up = pd.read_csv(OUT + r"\ligand_uniprot_info.csv")
reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))

# 配体级表（去重）
lig = reg[["ligand_uniprot", "ligand_symbol",
           "membrane_associated"]].drop_duplicates("ligand_uniprot")
m = lig.merge(up, left_on="ligand_uniprot", right_on="Entry", how="left")

# 定位文本里的膜锚定信号
loc = m["Subcellular location [CC]"].fillna("")
m["GPI_anchor"] = loc.str.contains("GPI-anchor|Lipid-anchor", case=False)
m["single_pass_membrane"] = loc.str.contains("Single-pass membrane", case=False)
m["secreted"] = loc.str.contains("Secreted", case=False)

# 分子量分层（kDa）
m["kDa"] = m["Mass"] / 1000
bins = [0, 10, 25, 60, 150, 10000]
m["mass_class"] = pd.cut(m["kDa"], bins=bins,
                         labels=["<10k", "10-25k", "25-60k", "60-150k", ">150k"])

print("=== 分子量分布 ===")
print(m["mass_class"].value_counts().sort_index())
print("\n=== 膜相关 / GPI / 单次跨膜 ===")
print("membrane_associated:", m["membrane_associated"].sum())
print("GPI/lipid anchor:", m["GPI_anchor"].sum())
print("single-pass:", m["single_pass_membrane"].sum())
print("注释含 Secreted:", m["secreted"].sum(), "/", len(m))

# 初步"可溶循环"候选：非膜相关、无GPI、无单次跨膜、10-60k
sol = m[(~m["membrane_associated"]) & (~m["GPI_anchor"]) &
        (~m["single_pass_membrane"]) & (m["kDa"].between(10, 60))]
print("\n=== 初步可溶循环候选(10-60k,非膜锚定) ===")
print("数量:", len(sol))
print(sol[["ligand_symbol", "kDa"]].sort_values("kDa").head(25).to_string(index=False))

m.to_csv(OUT + r"\ligand_physical_features.csv", index=False,
         encoding="utf-8-sig")
print("\n已保存 ligand_physical_features.csv，总配体:", len(m))
