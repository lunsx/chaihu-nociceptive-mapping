import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

psc = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"))
print("X type:", type(psc.X))
X = psc.X
if sp.issparse(X):
    print("X max:", X.data.max())
else:
    print("X max:", X.max())

lr = pd.read_csv(os.path.join(str(PATHS["work"]), "lr_reference.csv"))
lig_ens = lr["ligand_ensembl"].dropna().unique()
present = [g for g in lig_ens if g in psc.var.index]
print("measurable ligands:", len(present))

idx = [psc.var.index.get_loc(g) for g in present]
Xl = psc.X[:, idx]
if not sp.issparse(Xl):
    Xl = sp.csr_matrix(Xl)

obs = psc.obs.reset_index(drop=True)
sym_map = psc.var["feature_name"]

group_labels = obs["cell_type"].astype(str) + "|" + obs["disease"].astype(str)
groups = pd.Categorical(group_labels)
cats = groups.categories
n_g = len(cats)
n_cells = len(obs)
ones = np.ones(n_cells)
row_idx = groups.codes
col_idx = np.arange(n_cells)
indicator = sp.csr_matrix((ones, (row_idx, col_idx)), shape=(n_g, n_cells))

counts = np.asarray(indicator.sum(axis=1)).ravel()
sums = indicator @ Xl
mean_dense = sums.multiply(1.0 / counts[:, None]).toarray()
mean_df = pd.DataFrame(mean_dense, index=cats, columns=present)

keywords = ["hepatocyte", "Kupffer", "macrophage", "stellate",
            "cholangiocyte", "monocyte", "dendritic", "endothelial",
            "neutrophil", "mast"]
secretory = [c for c in mean_df.index if any(k in c for k in keywords)]

records = []
for g in present:
    sym = sym_map.get(g, g)
    for c in secretory:
        cell, dis = c.split("|")
        records.append({"gene": sym, "ensembl": g, "cell_type": cell,
                        "disease": dis, "mean_expr": mean_df.loc[c, g]})

long = pd.DataFrame(records)
piv = long.pivot_table(index=["gene", "ensembl", "cell_type"],
                       columns="disease", values="mean_expr").reset_index()

dis_map = [("primary sclerosing cholangitis", "PSC"),
           ("primary biliary cholangitis", "PBC")]
for full, tag in dis_map:
    if full in piv.columns and "normal" in piv.columns:
        piv["logFC_" + tag] = np.log2((piv[full] + 1e-3) /
                                      (piv["normal"] + 1e-3))
        piv["mean_" + tag] = piv[full]
piv["mean_normal"] = piv["normal"]

out = os.path.join(str(PATHS["work"]), "liver_ligand_disease_logFC.csv")
piv.to_csv(out, index=False, encoding="utf-8-sig")
print("saved:", out, "rows:", len(piv))

if "logFC_PSC" in piv.columns:
    top = piv[piv["mean_PSC"] > 0.3].nlargest(25, "logFC_PSC")
    print("\n=== top upregulated ligands in PSC ===")
    print(top[["gene", "cell_type", "mean_normal", "mean_PSC",
               "logFC_PSC"]].to_string(index=False))
