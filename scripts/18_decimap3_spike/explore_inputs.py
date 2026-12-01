import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

cpdb = os.path.join(str(PATHS["work"]), "cellphonedb-data", "data")
print("=== interaction_input.csv ===")
inter = pd.read_csv(cpdb + r"\interaction_input.csv")
print("列:", list(inter.columns))
print("行数:", len(inter))
print(inter.head(3).to_string())
print("\n方向值:", inter["direction"].unique() if "direction" in inter else "NA")

print("\n=== complex_input.csv ===")
comp = pd.read_csv(cpdb + r"\complex_input.csv")
print("列:", list(comp.columns), "行数:", len(comp))

import anndata as ad
print("\n=== 肝 psc_canonical.h5ad ===")
psc = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"), backed="r")
print("shape:", psc.shape)
print("obs 列:", list(psc.obs.columns))
for col in ["cell_type", "disease", "donor_id"]:
    if col in psc.obs:
        print(f"\n{col} 分布:")
        print(psc.obs[col].value_counts().head(30))

print("\n=== DRG human_drg.h5ad ===")
drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"), backed="r")
print("shape:", drg.shape)
print("obs 列:", list(drg.obs.columns))
for col in drg.obs.columns:
    if drg.obs[col].dtype.name in ("category", "object"):
        print(f"\n{col} 分布:")
        print(drg.obs[col].value_counts().head(20))
