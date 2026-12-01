# DRG 中 ECE 转化酶与 EDNRA/EDNRB 的共定位分析
# 目的：验证"循环 big ET-1 可在 DRG 被局部 ECE 激活为成熟 ET-1"的酶学前提
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

DRG = os.path.join(str(PATHS["drg"]), "human_drg.h5ad")
OUTDIR = str(PATHS["work"])
GENES = ["ECE1", "ECE2", "MME", "EDN1", "EDNRA", "EDNRB"]


def col_means(a, gene, cl):
    symcol = "hgnc_symbol" if "hgnc_symbol" in a.var.columns else "feature_name"
    a.var["sym"] = a.var[symcol].astype(str)
    idx = a.var.index[a.var.sym == gene]
    if len(idx) == 0:
        return None
    X = a[:, idx[0]].X
    v = np.asarray(X.todense()).ravel() if sp.issparse(X) else np.asarray(X).ravel()
    overall = {"overall_mean": v.mean(), "pct_expressing": (v > 0).mean()}
    by_cl = {c: v[cl.values == c].mean() for c in sorted(cl.unique())}
    return overall, by_cl


def main():
    a = ad.read_h5ad(DRG, backed="r")
    cl = a.obs["clusters"].astype(str)
    summary_rows, cluster_tbl = [], {}
    for g in GENES:
        r = col_means(a, g, cl)
        if r is None:
            continue
        overall, by_cl = r
        summary_rows.append({"gene": g, "overall_mean": round(overall["overall_mean"], 4),
                             "pct_expressing": round(100 * overall["pct_expressing"], 2)})
        cluster_tbl[g] = {c: round(v, 3) for c, v in by_cl.items()}
    pd.DataFrame(summary_rows).to_csv(os.path.join(OUTDIR, "ece_overall_summary.csv"), index=False)
    df = pd.DataFrame(cluster_tbl).T
    df.to_csv(os.path.join(OUTDIR, "ece_receptor_colocalization.csv"))
    print(df.to_string())
    print("\nsaved ece_receptor_colocalization.csv, ece_overall_summary.csv")


if __name__ == "__main__":
    main()
