import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"))
sym2ens = {}
for ens, sym in drg.var["hgnc_symbol"].items():
    if isinstance(sym, str):
        sym2ens.setdefault(sym, ens)

targets = ["CCR2", "EGFR", "IL1R1", "IL1RAP", "AXL", "MERTK", "TYRO3",
           "CALCRL", "RAMP1", "RAMP2", "RAMP3", "TGFBR1", "TGFBR2",
           "EDNRA", "EDNRB", "ERBB4", "NCAM1", "PLXNA4", "SLC22A17",
           "GPR37L1", "TMEM219", "NTRK2", "LRP8"]

avail = {s: sym2ens[s] for s in targets if s in sym2ens}
missing = [s for s in targets if s not in sym2ens]
print("缺失受体:", missing)

idx = [drg.var.index.get_loc(e) for e in avail.values()]
Xr = drg.X[:, idx]
if not sp.issparse(Xr):
    Xr = sp.csr_matrix(Xr)

clusters = pd.Categorical(drg.obs["clusters"].astype(str))
n_g = len(clusters.categories)
ind = sp.csr_matrix(
    (np.ones(len(drg)), (clusters.codes, np.arange(len(drg)))),
    shape=(n_g, len(drg)))
counts = np.asarray(ind.sum(axis=1)).ravel()
means = (ind @ Xr).multiply(1.0 / counts[:, None]).toarray()
df = pd.DataFrame(means, index=clusters.categories,
                  columns=list(avail.keys()))

# 每个受体的最大 cluster 表达 + 全细胞平均
summary = pd.DataFrame({
    "max_cluster_expr": df.max(),
    "top_cluster": df.idxmax(),
    "overall_mean": df.mean(),
})
print("\n=== DRG 关键受体表达（按最大表达排序）===")
print(summary.sort_values("max_cluster_expr", ascending=False).to_string())
df.to_csv(os.path.join(str(PATHS["work"]), "key_receptor_cluster_expr.csv"),
          encoding="utf-8-sig")
print("\nsaved cluster matrix.")
