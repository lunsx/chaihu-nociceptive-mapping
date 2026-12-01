import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.optimize import linprog

OUT = str(PATHS["work"])


def type_mean_and_abundance(adata, gene_ens, group_col, subset=None):
    obs = adata.obs
    if subset is not None:
        mask = subset(obs)
        adata2 = adata[mask]
    else:
        adata2 = adata
    gpos = adata2.var.index.get_loc(gene_ens)
    x = adata2.X[:, gpos]
    if sp.issparse(x):
        x = np.asarray(x.todense()).ravel()
    else:
        x = np.asarray(x).ravel()
    labels = adata2.obs[group_col].astype(str).values
    cats = pd.Categorical(labels).categories
    means, abund = [], []
    total = len(labels)
    for c in cats:
        m = labels == c
        means.append(x[m].mean() if m.sum() > 0 else 0.0)
        abund.append(m.sum() / total)
    return list(cats), np.array(means), np.array(abund)


def sinkhorn(a, b, C, reg, n_iter=2000, tol=1e-10):
    K = np.exp(-C / reg)
    u = np.ones_like(a)
    for _ in range(n_iter):
        v = b / (K.T @ u + 1e-300)
        u_new = a / (K @ v + 1e-300)
        if np.max(np.abs(u_new - u)) < tol:
            u = u_new
            break
        u = u_new
    v = b / (K.T @ u + 1e-300)
    return np.diag(u) @ K @ np.diag(v)


def exact_ot(a, b, C):
    n, m = C.shape
    # 变量 x 按行展开，等式约束：行和=a，列和=b
    A_eq = []
    b_eq = []
    for i in range(n):
        row = np.zeros(n * m)
        row[i * m:(i + 1) * m] = 1
        A_eq.append(row)
        b_eq.append(a[i])
    for j in range(m):
        row = np.zeros(n * m)
        row[j::m] = 1
        A_eq.append(row)
        b_eq.append(b[j])
    res = linprog(C.ravel(), A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                  bounds=(0, None), method="highs")
    return res.x.reshape(n, m)


psc = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"))
drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"))

edn1 = psc.var.index[psc.var["feature_name"] == "EDN1"][0]
ednra = drg.var.index[drg.var["hgnc_symbol"] == "EDNRA"][0]
print("EDN1:", edn1, "| EDNRA:", ednra)

drg_cats, r_mean, r_ab = type_mean_and_abundance(
    drg, ednra, "clusters")

results = {}
for condition, filt in [
    ("PSC", lambda o: o["disease"] == "primary sclerosing cholangitis"),
    ("normal", lambda o: o["disease"] == "normal"),
]:
    l_cats, l_mean, l_ab = type_mean_and_abundance(
        psc, edn1, "cell_type", filt)
    # 成本：配体-受体协同越高，成本越低
    interaction = np.outer(l_mean, r_mean)
    C = -interaction
    C = (C - C.min()) / (C.max() - C.min() + 1e-12)
    a, b = l_ab.copy(), r_ab.copy()
    a = a / a.sum()
    b = b / b.sum()

    gamma_s = sinkhorn(a, b, C, reg=0.05)
    gamma_e = exact_ot(a, b, C)
    results[condition] = {
        "liver_cats": l_cats, "l_mean": l_mean, "l_ab": l_ab,
        "gamma_sinkhorn": gamma_s, "gamma_exact": gamma_e,
        "interaction": interaction,
    }
    print(f"\n===== {condition} =====")
    print("肝 EDN1 表达前5:",
          [(l_cats[i], round(l_mean[i], 3)) for i in
           np.argsort(-l_mean)[:5]])
    # 耦合质量：加权平均配体-受体协同
    qual = (gamma_s * interaction).sum()
    print("Sinkhorn 耦合的加权通讯强度:", round(qual, 4))

# 保存 PSC 主结果耦合矩阵
r = results["PSC"]
gdf = pd.DataFrame(r["gamma_sinkhorn"], index=r["liver_cats"],
                   columns=drg_cats)
gdf.to_csv(OUT + r"\ot_coupling_PSC_sinkhorn.csv", encoding="utf-8-sig")
edf = pd.DataFrame(r["gamma_exact"], index=r["liver_cats"],
                   columns=drg_cats)
edf.to_csv(OUT + r"\ot_coupling_PSC_exact.csv", encoding="utf-8-sig")
idf = pd.DataFrame(r["interaction"], index=r["liver_cats"],
                   columns=drg_cats)
idf.to_csv(OUT + r"\ot_interaction_PSC.csv", encoding="utf-8-sig")

# 每个 DRG cluster 最主要的肝来源细胞
print("\n=== PSC：各 DRG cluster 概率最高的肝来源（Sinkhorn）===")
for j, cl in enumerate(drg_cats):
    i = gdf.iloc[:, j].idxmax()
    print(f"  {cl}: {i} (耦合质量 {gdf.iloc[:, j].max():.4f},"
          f" EDNRA {r_mean[j]:.3f})")
print("\nsaved OT matrices.")
