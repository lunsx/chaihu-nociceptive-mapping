import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import anndata as ad
import pandas as pd

liver = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"), backed="r")
obs = liver.obs

# donor × disease
dd = obs.groupby("donor_id")["disease"].agg(lambda s: sorted(set(s)))
print("donor 总数:", len(dd))
print("\n每个 donor 的疾病（检查是否单一疾病）:")
multi = [d for d, v in dd.items() if len(v) > 1]
print("跨多个疾病状态的 donor 数:", len(multi))
print(dd.to_string())

# 每个 disease 的 donor 数
print("\n=== 各疾病 donor 数 ===")
print(obs.groupby("disease")["donor_id"].nunique())

# 每个 cell_type × disease 的 donor 数与细胞数
print("\n=== cell_type × disease: donor 数 / 细胞数（前 25）===")
g = obs.groupby(["cell_type", "disease"]).agg(
    n_donor=("donor_id", "nunique"), n_cell=("donor_id", "size"))
print(g.head(25).to_string())
print("\n总 cell_type 数:", obs["cell_type"].nunique())
