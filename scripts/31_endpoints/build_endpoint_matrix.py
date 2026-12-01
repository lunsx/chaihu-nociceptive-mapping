# -*- coding: utf-8 -*-
"""
WP31 多终点外部验证矩阵构建。
把现有外部验证结果拆为三个独立终点并分别标注：
  - endpoint_expression : 表达复制（现有，明确其含义：受体/配体可检测，不等于通讯成立）
  - endpoint_response  : 扰动/损伤/治疗响应（仅在有对应处理的数据集上可判；受体侧表达响应，非下游信号签名）
  - endpoint_spatial   : 空间邻近（本地公开数据池无空间转录组；跨器官配对无法在单切片共定位，全部不可判）
输出：
  wp31_endpoints/endpoint_matrix.csv   路径级三终点状态
  wp31_endpoints/endpoint_summary.csv 各终点可判/阳性比例与一致性
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import REPO_ROOT

REPO = str(REPO_ROOT)
BASE = os.path.join(REPO, "data", "processed_small", "decimap3_full")
OUT = os.path.join(BASE, "wp31_endpoints")
os.makedirs(OUT, exist_ok=True)


def read(name):
    p = os.path.join(BASE, name)
    return pd.read_csv(p) if os.path.exists(p) else None


# 主表：113 条存活路径
ext = read("external_validation.csv")
hum = read("human_drg_replication.csv")
comp = read("complete_drg_replication.csv")
hpsc = read("hpsc_sensory_replication.csv")
pbmc = read("pbmc_disease_treatment.csv")

df = ext[["path_id", "ligand_symbol", "receptor_partner", "evidence_tier"]].copy()

# --- 表达复制终点：分数据集保留布尔 ---
if hum is not None:
    df = df.merge(
        hum[["path_id", "human_drg_replicated", "receptor_weakest_logexpr"]],
        on="path_id", how="left")
if comp is not None:
    df = df.merge(
        comp[["path_id", "replicated_complete_drg", "injury_change"]],
        on="path_id", how="left")
if hpsc is not None:
    df = df.merge(
        hpsc[["path_id", "baseline_expressed", "tgfb_induction"]],
        on="path_id", how="left")

# 表达复制：任一独立神经数据集复制即记 expression_replicated
expr_cols = [c for c in ["human_drg_replicated", "replicated_complete_drg", "baseline_expressed"] if c in df.columns]
df["expression_replicated"] = df[expr_cols].apply(
    lambda r: bool(r.fillna(False).any()), axis=1)

# --- 扰动/响应终点 ---
# 1) TGF-beta 刺激下受体侧表达响应（hPSC 感觉神经元，GSE307973）
if "tgfb_induction" in df.columns:
    df["tgfb_response_up"] = np.where(
        df["baseline_expressed"].fillna(False) & (df["tgfb_induction"] > 0), True,
        np.where(df["baseline_expressed"].fillna(False) & (df["tgfb_induction"] <= 0), False, np.nan))
# 2) 损伤后受体检测率变化（完整小鼠 DRG，GSE139103）
if "injury_change" in df.columns:
    df["injury_response_up"] = np.where(df["injury_change"] > 0, True,
                                 np.where(df["injury_change"].isna(), np.nan, False))

# 3) 疾病升高 + 治疗逆转（PBMC，GSE239592），按配体聚合
if pbmc is not None:
    pbmc_agg = pbmc.groupby("ligand_symbol").agg(
        pbmc_n_celltypes=("cell_type", "nunique"),
        pbmc_disease_up_any=("disease_up", "any"),
        pbmc_reversed_any=("reversed_by_treatment", "any"),
    ).reset_index()
    df = df.merge(pbmc_agg, on="ligand_symbol", how="left")
    df["disease_treatment_reversed"] = (
        df["pbmc_disease_up_any"].fillna(False) & df["pbmc_reversed_any"].fillna(False))
else:
    df["disease_treatment_reversed"] = np.nan

# 响应终点可判：至少在一个响应数据集上有非 NA 状态
resp_cols = ["tgfb_response_up", "injury_response_up", "disease_treatment_reversed"]
df["response_assessable"] = df[resp_cols].notna().any(axis=1)
df["response_positive"] = df[resp_cols].apply(
    lambda r: bool(r.dropna().any()), axis=1)

# --- 空间邻近终点：本地公开数据池无空间转录组 ---
df["spatial_assessable"] = False
df["spatial_note"] = ("No spatial transcriptomics dataset in the public local pool; "
                      "a cross-organ liver-to-DRG pair cannot be co-localized in a single section.")

# 终点证据层级标注（避免表达复制被当作通讯验证）
df["expression_evidence_level"] = "receptor/ligand detectability only; does not establish communication"
df["response_evidence_level"] = ("receptor-side expression response to a perturbation/injury/treatment; "
                                "not a downstream signaling-signature test")

# --- 汇总 ---
n = len(df)
summary = []


def add(endpoint, assessable, positive=None, note=""):
    summary.append({
        "endpoint": endpoint,
        "n_paths": n,
        "assessable": int(assessable.sum()) if hasattr(assessable, "sum") else int(assessable),
        "assessable_pct": round(float(assessable.mean() * 100), 1) if hasattr(assessable, "mean") else None,
        "positive": int(positive.sum()) if positive is not None and hasattr(positive, "sum") else None,
        "positive_pct_of_assessable": (round(float(positive[assessable].mean() * 100), 1)
                                      if positive is not None and assessable.any() else None),
        "note": note,
    })


add("expression_replication", df["expression_replicated"].notna(), df["expression_replicated"],
    "Detectability replication across human DRG / mouse sciatic nerve / hPSC sensory neuron.")
add("perturbation_injury_treatment_response", df["response_assessable"], df["response_positive"],
    "Receptor-side response to TGF-beta stimulation, nerve injury, or disease/treatment; partial coverage only.")
add("spatial_proximity", df["spatial_assessable"], None,
    "Not assessable: no spatial dataset; cross-organ pair cannot be co-localized in one section.")

# 表达层内多数据集一致性（ESICCC 思路：报告交集而非单方法结论）
rep = df[expr_cols].fillna(False)
df["expr_n_datasets_replicated"] = rep.sum(axis=1)
consistency = {
    "endpoint": "expression_method_consistency",
    "n_paths": n,
    "assessable": int((rep.any(axis=1)).sum()),
    "assessable_pct": round(float(rep.any(axis=1).mean() * 100), 1),
    "positive": int((rep.all(axis=1)).sum()),
    "positive_pct_of_assessable": round(float(rep.all(axis=1).mean() * 100), 1),
    "note": "Paths replicated in ALL three expression datasets (intersection); single-method replication not treated as consensus.",
}
summary.append(consistency)

summary_df = pd.DataFrame(summary)

df.to_csv(os.path.join(OUT, "endpoint_matrix.csv"), index=False, encoding="utf-8-sig")
summary_df.to_csv(os.path.join(OUT, "endpoint_summary.csv"), index=False, encoding="utf-8-sig")

print("endpoint_matrix:", df.shape)
print(summary_df.to_string(index=False))
print("\nExpression replication by dataset:")
for c in expr_cols:
    print(f"  {c}: {int(df[c].fillna(False).sum())}/{n}")
print("\nResponse positive breakdown:")
for c in resp_cols:
    print(f"  {c}: assessable={int(df[c].notna().sum())}, positive={int(df[c].fillna(False).sum())}")
