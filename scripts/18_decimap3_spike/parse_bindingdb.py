import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import json
import re
import numpy as np
import pandas as pd

d = json.load(open(os.path.join(str(PATHS["work"]), "bindingdb_ednra.json")))
aff = d["getLindsByUniprotsResponse"]["affinities"]


def parse_affinity(s):
    s = str(s).strip()
    relation = "="
    if s[0] in (">", "<"):
        relation = s[0]
        s = s[1:]
    try:
        return relation, float(s)
    except ValueError:
        return relation, np.nan


rows = []
for a in aff:
    rel, val = parse_affinity(a["affinity"])
    rows.append({
        "monomerid": a["monomerid"],
        "smile": a["smile"],
        "affinity_type": a["affinity_type"],
        "relation": rel,
        "affinity_nM": val,
        "pmid": a["pmid"],
        "doi": a["doi"],
    })
df = pd.DataFrame(rows)
df.to_csv(os.path.join(str(PATHS["work"]), "bindingdb_ednra.csv"), index=False,
          encoding="utf-8-sig")
print("总记录:", len(df))

ki = df[(df["affinity_type"] == "Ki") & df["affinity_nM"].notna()
        & (df["relation"] == "=")]
print("\n=== EDNRA 小分子 Ki（平衡亲和力，nM）===")
print("可用精确值:", len(ki))
print("Ki 分位数:", np.percentile(ki["affinity_nM"],
      [5, 25, 50, 75, 95]).round(3))
print("最强 Ki 前10:")
print(ki.nsmallest(10, "affinity_nM")[["monomerid", "affinity_nM",
      "pmid"]].to_string(index=False))

# 检查是否有肽类配体（ET-1 自身，SMILES 含多个酰胺/氨基酸特征）
print("\n=== 检查 ET-1 肽本身 ===")
# ET-1 是 21 肽，BindingDB 小分子通常 SMILES 较短；超长 SMILES 可能是肽
long_smi = df[df["smile"].str.len() > 200]
print("超长 SMILES 记录数:", len(long_smi))
# 经典 EDNRA 拮抗剂关键词无法直接看名字，先看 Ki 最强的结构
ic50 = df[(df["affinity_type"] == "IC50") & df["affinity_nM"].notna()
          & (df["relation"] == "=")]
print("\n=== IC50（nM）中位:", ic50["affinity_nM"].median().round(3),
      "| 25分位:", np.percentile(ic50["affinity_nM"], 25).round(3))
