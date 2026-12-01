# GSE298413 目标基因表达分析（3 个 10x snRNA 样本：3M 成年、21M 老年 x2）
# 先按 total UMI 过滤空液滴，再在真实核上量化 Edn1/Ednra/Ednrb 及 SGC/内皮/神经元 marker
import os, gzip, tarfile
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

BASE = os.path.join(str(PATHS["work"]), "geo_gse298413")
TAR = os.path.join(BASE, "GSE298413_RAW.tar")
EXTRACT = os.path.join(BASE, "extracted")

SAMPLES = {
    "GSM9013795": "3M_adult",
    "GSM9013796": "21M_aged_rep1",
    "GSM9013797": "21M_aged_rep2",
}
TARGETS = ["Edn1", "Ednra", "Ednrb", "Gja1", "S100b", "Slc1a3",
           "Pecam1", "Kdr", "Rbfox3", "Sox10", "Mpz", "Aqp1"]
UMI_THRESHOLDS = [200, 500, 1000]


def extract_all():
    os.makedirs(EXTRACT, exist_ok=True)
    with tarfile.open(TAR) as tf:
        tf.extractall(EXTRACT, filter="data")


def read_sample(prefix):
    mtx_f = [f for f in os.listdir(EXTRACT)
             if f.startswith(prefix) and "matrix" in f][0]
    feat_f = [f for f in os.listdir(EXTRACT)
              if f.startswith(prefix) and "features" in f][0]
    X = sparse.csr_matrix(mmread(os.path.join(EXTRACT, mtx_f)))
    feats = pd.read_csv(os.path.join(EXTRACT, feat_f), sep="\t",
                        header=None, compression="gzip")
    symbols = feats[1].astype(str).tolist() if feats.shape[1] >= 2 else feats[0].astype(str).tolist()
    return X, symbols


def gene_rows(symbols, gene):
    return [i for i, s in enumerate(symbols) if s == gene]


def stats_for(X, symbols, label, umi_thr):
    totals = np.asarray(X.sum(axis=0)).ravel()
    keep = totals >= umi_thr
    Xf = X[:, keep]
    n_nuc = int(keep.sum())
    out = []
    for g in TARGETS:
        rows = gene_rows(symbols, g)
        n_expr, mean_acc = 0, 0.0
        for r in rows:
            col = Xf[r, :]
            n_expr = max(n_expr, int((col.data > 0).sum()))
            mean_acc += float(np.asarray(col.mean()).ravel()[0])
        pct = 100.0 * n_expr / n_nuc if n_nuc else 0.0
        out.append([label, umi_thr, n_nuc, g, n_expr, round(pct, 3), round(mean_acc, 4)])
    return out


def main():
    if not os.path.isdir(EXTRACT) or len(os.listdir(EXTRACT)) == 0:
        extract_all()
    records = []
    for prefix, label in SAMPLES.items():
        X, symbols = read_sample(prefix)
        for thr in UMI_THRESHOLDS:
            records.extend(stats_for(X, symbols, label, thr))
    df = pd.DataFrame(records, columns=["sample", "umi_threshold", "n_nuclei",
                                       "gene", "n_expressing", "pct_expressing", "mean_expr"])
    out = os.path.join(str(PATHS["work"]), "gse298413_gene_expression.csv")
    df.to_csv(out, index=False)
    # 主阈值 500 打印
    print(df[df.umi_threshold == 500].to_string(index=False))
    print("\nsaved:", out)


if __name__ == "__main__":
    main()
