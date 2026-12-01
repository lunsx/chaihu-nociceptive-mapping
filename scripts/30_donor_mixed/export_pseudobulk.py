# -*- coding: utf-8 -*-
"""
WP30 步骤一：从肝 h5ad 导出供体(donor)×细胞类型(cell_type) 的 pseudobulk 计数矩阵，
供 R dreamlet/variancePartition 供体随机效应混合模型使用。

输出 wp30_donor_mixed/：
  counts_pseudobulk.csv      宽表：基因(行) × pseudobulk 样本(列)，原始 UMI 计数
  metadata_pseudobulk.csv    样本元数据：sample, donor_id, disease, cell_type, n_cells
  candidate_ligands.csv       存活路径涉及的候选配体清单（供模型结果提取用）
"""
import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT

REPO = str(REPO_ROOT)
# Heavy h5ad input lives outside version control; relocate the local
# heavy-IO root with the CHAIHU_DOCK_ROOT environment variable.
H5 = str(PATHS["psc"] / "psc_canonical.h5ad")
OUT = os.path.join(REPO, "data", "processed_small", "decimap3_full", "wp30_donor_mixed")
os.makedirs(OUT, exist_ok=True)

MIN_CELLS_PER_SAMPLE = 10   # pseudobulk 样本最少细胞数
MIN_SAMPLES_PER_GENE = 3    # 基因至少在 3 个样本有表达

print("reading h5ad ...")
a = ad.read_h5ad(H5)
raw = a.raw
X = raw.X
if not sp.issparse(X):
    X = sp.csr_matrix(X)
X = X.tocsr()

# 基因符号去重，保留蛋白编码
var = raw.var.copy()
var["gene"] = var["feature_name"].astype(str)
var = var[var["feature_type"] == "protein_coding"]
var = var[~var["gene"].duplicated(keep="first")]
gene_idx = var.index.tolist()
gene_names = var["gene"].tolist()
gene_pos = [raw.var.index.get_loc(g) for g in gene_idx]

obs = a.obs[["donor_id", "disease", "cell_type"]].copy().reset_index(drop=True)
obs["sample"] = obs["donor_id"].astype(str) + "||" + obs["cell_type"].astype(str)

# 候选配体：来自证伪主表
fals = os.path.join(REPO, "data", "processed_small", "decimap3_full",
                    "wp26_pair_affinity", "falsifier_results_updated.csv")
fdf = pd.read_csv(fals)
cand_lig = sorted(fdf.loc[fdf["survives_falsification"] == True, "ligand_symbol"].dropna().unique())
pd.DataFrame({"ligand_symbol": cand_lig}).to_csv(
    os.path.join(OUT, "candidate_ligands.csv"), index=False, encoding="utf-8-sig")
print(f"candidate surviving ligands: {len(cand_lig)}")

# 聚合每个 pseudobulk 样本
samples = obs["sample"].unique().tolist()
sample_meta = []
groups = {}
for s, idx in obs.groupby("sample").groups.items():
    idx = list(idx)
    if len(idx) < MIN_CELLS_PER_SAMPLE:
        continue
    groups[s] = idx
    row = obs.loc[idx[0], ["donor_id", "disease", "cell_type"]]
    sample_meta.append({"sample": s, "donor_id": row["donor_id"],
                        "disease": row["disease"], "cell_type": row["cell_type"],
                        "n_cells": len(idx)})

sample_meta = pd.DataFrame(sample_meta).sort_values("sample").reset_index(drop=True)
print(f"pseudobulk samples (>= {MIN_CELLS_PER_SAMPLE} cells): {len(sample_meta)}")

# 聚合计数（基因 × 样本）
Xsub = X[:, gene_pos]
counts = np.zeros((len(gene_names), len(groups)), dtype=np.float64)
sample_order = sample_meta["sample"].tolist()
for j, s in enumerate(sample_order):
    idx = groups[s]
    counts[:, j] = np.asarray(Xsub[idx, :].sum(axis=0)).ravel()

# 基因过滤：至少在 MIN_SAMPLES_PER_GENE 个样本 >0
keep_gene = (counts > 0).sum(axis=1) >= MIN_SAMPLES_PER_GENE
counts = counts[keep_gene]
gene_names_f = [g for g, k in zip(gene_names, keep_gene) if k]
print(f"genes retained: {len(gene_names_f)}")

counts_df = pd.DataFrame(counts, index=gene_names_f, columns=sample_order)
counts_df.index.name = "gene"

counts_df.to_csv(os.path.join(OUT, "counts_pseudobulk.csv"), encoding="utf-8-sig")
sample_meta.to_csv(os.path.join(OUT, "metadata_pseudobulk.csv"), index=False, encoding="utf-8-sig")

print("\nmetadata head:")
print(sample_meta.head().to_string(index=False))
print("\ndisease x donor summary:")
print(sample_meta.groupby("disease")["donor_id"].nunique().to_string())
print("\nexported to", OUT)
