import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

# ---------- 输入 ----------
reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))
ligands = reg[["ligand_ensembl", "ligand_symbol"]].drop_duplicates()
print("候选配体数:", len(ligands))

liver = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"))
obs = liver.obs.reset_index(drop=True)
present = [g for g in ligands["ligand_ensembl"] if g in liver.var.index]
sym_of = dict(zip(ligands["ligand_ensembl"], ligands["ligand_symbol"]))
idx = [liver.var.index.get_loc(g) for g in present]
Xl = liver.X[:, idx]
if not sp.issparse(Xl):
    Xl = sp.csr_matrix(Xl)

# donor -> disease
donor_disease = obs.groupby("donor_id")["disease"].first()

# ---------- donor | cell_type 分组均值 ----------
grp_label = obs["donor_id"].astype(str) + "|" + obs["cell_type"].astype(str)
grp = pd.Categorical(grp_label)
n_g = len(grp.categories)
indicator = sp.csr_matrix(
    (np.ones(len(obs)), (grp.codes, np.arange(len(obs)))),
    shape=(n_g, len(obs)))
counts = np.asarray(indicator.sum(axis=1)).ravel()
means = (indicator @ Xl).multiply(1.0 / counts[:, None]).toarray()
donor_cell = pd.DataFrame(means, index=grp.categories, columns=present)

# 解析分组名
dc_index = pd.DataFrame([s.split("|") for s in donor_cell.index],
                        index=donor_cell.index, columns=["donor_id", "cell_type"])
dc_index["disease"] = [donor_disease[d] for d in dc_index["donor_id"]]

# ---------- 按 cell_type × disease 跨 donor 汇总 ----------
records = []
for (cell, dis), sub in dc_index.groupby(["cell_type", "disease"]):
    vals = donor_cell.loc[sub.index]  # donor x ligand
    n_don = len(sub)
    for g in present:
        v = vals[g].values
        records.append({
            "ligand_symbol": sym_of[g], "ligand_ensembl": g,
            "cell_type": cell, "disease": dis,
            "mean_expr": v.mean(),
            "donor_sd": v.std(ddof=1) if n_don > 1 else 0.0,
            "n_donor": n_don,
        })
post = pd.DataFrame(records)

# ---------- 宽表：疾病对比 ----------
tag = {"primary sclerosing cholangitis": "PSC",
       "primary biliary cholangitis": "PBC", "normal": "normal"}
post["dtag"] = post["disease"].map(tag)
mean_w = post.pivot_table(index=["ligand_symbol", "ligand_ensembl", "cell_type"],
                         columns="dtag", values="mean_expr").reset_index()
n_w = post.pivot_table(index=["ligand_symbol", "ligand_ensembl", "cell_type"],
                      columns="dtag", values="n_donor").reset_index()
for t in ["PSC", "PBC"]:
    if t in mean_w:
        mean_w["logFC_" + t] = np.log2((mean_w[t] + 1e-3) /
                                       (mean_w["normal"] + 1e-3))
out_mean = os.path.join(str(PATHS["work"]), "wp20_supply", "ligand_supply_posterior.csv")
mean_w.to_csv(out_mean, index=False, encoding="utf-8-sig")
post.to_csv(os.path.join(str(PATHS["work"]), "wp20_supply", "ligand_supply_long.csv"),
            index=False, encoding="utf-8-sig")

# ---------- 留一 donor 方向稳定性（PSC vs normal）----------
stab_rows = []
for cell in dc_index["cell_type"].unique():
    psc_d = dc_index[(dc_index["cell_type"] == cell) &
                     (dc_index["dtag" if "dtag" in dc_index else "disease"] ==
                      "primary sclerosing cholangitis")].index
    norm_d = dc_index[(dc_index["cell_type"] == cell) &
                      (dc_index["disease"] == "normal")].index
    if len(psc_d) < 2 or len(norm_d) < 2:
        continue
    for g in present:
        base = np.log2((donor_cell.loc[psc_d, g].mean() + 1e-3) /
                       (donor_cell.loc[norm_d, g].mean() + 1e-3))
        signs = []
        for drop in list(psc_d) + list(norm_d):
            p = [d for d in psc_d if d != drop]
            n = [d for d in norm_d if d != drop]
            if not p or not n:
                continue
            lfc = np.log2((donor_cell.loc[p, g].mean() + 1e-3) /
                          (donor_cell.loc[n, g].mean() + 1e-3))
            signs.append(lfc > 0)
        consistent = all(signs) if signs else False
        stab_rows.append({"ligand_symbol": sym_of[g], "cell_type": cell,
                          "logFC_PSC": base,
                          "n_lodo": len(signs),
                          "direction_consistent": consistent})
stab = pd.DataFrame(stab_rows)
out_stab = os.path.join(str(PATHS["work"]), "wp20_supply", "lodo_direction_stability.csv")
stab.to_csv(out_stab, index=False, encoding="utf-8-sig")

# ---------- 诊断 ----------
print("\n供给后验路径行(宽表):", len(mean_w))
print("含 PSC 对比的配体-细胞组合:", mean_w["logFC_PSC"].notna().sum())
up = mean_w[mean_w["logFC_PSC"] > 0]
print("PSC 上调组合数:", len(up))
print("留一稳定组合中方向一致比例:",
      round(stab["direction_consistent"].mean(), 3))
print("\n=== PSC 上调且稳定的 top 15 ===")
m = stab[stab["direction_consistent"]].merge(
    mean_w[["ligand_symbol", "cell_type", "logFC_PSC", "PSC", "normal"]],
    on=["ligand_symbol", "cell_type", "logFC_PSC"])
print(m.nlargest(15, "logFC_PSC")[
    ["ligand_symbol", "cell_type", "normal", "PSC", "logFC_PSC"]].to_string(index=False))
print("\n已保存:", out_mean, out_stab)
