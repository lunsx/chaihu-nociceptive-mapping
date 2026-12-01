import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp24_external")
PCT_THRESH = 0.05  # 检测率阈值

# ============ 读入小鼠坐骨神经 pseudobulk ============
def load_pb(prefix):
    avg = pd.read_csv(f"{prefix}_avg.csv", index_col=0)
    pct = pd.read_csv(f"{prefix}_pct.csv", index_col=0)
    return avg, pct

sn_avg, sn_pct = load_pb(OUT + r"\sn")
cd_avg, cd_pct = load_pb(OUT + r"\cd45")
mouse_genes = set(sn_pct.index) | set(cd_pct.index)

# 人->鼠符号：首字母大写其余小写
def human_to_mouse(g):
    if not isinstance(g, str) or not g:
        return None
    m = g[0].upper() + g[1:].lower()
    return m if m in mouse_genes else None

# ============ 存活路径 ============
f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
surv = f[f.survives_falsification].copy()

# 局部细胞类型（坐骨神经 sn 数据）
local_cell_types = list(sn_pct.columns)

def gene_detectable(mg, pct_df):
    if mg is None or mg not in pct_df.index:
        return False, None, 0.0
    row = pct_df.loc[mg]
    best_ct = row.idxmax()
    return (row.max() >= PCT_THRESH), best_ct, float(row.max())

# ============ 逐路径验证 ============
rows = []
for _, r in surv.iterrows():
    # 受体：统一用 receptor_subunit_symbols（分号分隔），单蛋白为单元素，复合物全部需可测
    subunits = str(r.receptor_subunit_symbols).split(";")
    mapped = [human_to_mouse(s) for s in subunits]
    rec_ok = all(m is not None and gene_detectable(m, sn_pct)[0] for m in mapped)
    rec_mapped = ";".join(m if m else "NA" for m in mapped)
    # 取最弱亚基的细胞类型作为代表
    if r.receptor_is_complex:
        rec_ct, rec_pctv = "complex", np.nan
    else:
        rec_ct, rec_pctv = gene_detectable(mapped[0], sn_pct)[1:] if mapped[0] else (None, np.nan)
    # 配体局部来源
    lg = human_to_mouse(r.ligand_symbol)
    lig_ok, lig_ct, lig_pctv = gene_detectable(lg, sn_pct)
    # 配体也可能由 CD45+ 免疫细胞表达
    if not lig_ok and lg is not None and lg in cd_pct.index:
        cdrow = cd_pct.loc[lg]
        if cdrow.max() >= PCT_THRESH:
            lig_ok, lig_ct, lig_pctv = True, "CD45:" + cdrow.idxmax(), float(cdrow.max())

    rows.append({
        "path_id": r.path_id,
        "ligand_symbol": r.ligand_symbol,
        "receptor_partner": r.receptor_partner,
        "evidence_tier": r.evidence_tier,
        "receptor_mouse_symbol": rec_mapped,
        "receptor_replicated": rec_ok,
        "receptor_best_celltype": rec_ct,
        "receptor_max_pct": rec_pctv,
        "ligand_mouse_symbol": lg,
        "ligand_local_source": lig_ok,
        "ligand_best_celltype": lig_ct,
        "ligand_max_pct": lig_pctv,
    })

res = pd.DataFrame(rows)
res.to_csv(OUT + r"\external_validation.csv", index=False, encoding="utf-8-sig")

# ============ 复制率汇总 ============
print("=== 外部独立验证（GSE291435 小鼠坐骨神经）===")
print("验证路径数:", len(res))
print("\n受体表达复制率: %.1f%%" % (100 * res.receptor_replicated.mean()))
print("配体局部来源比例: %.1f%%" % (100 * res.ligand_local_source.mean()))
both = res.receptor_replicated & res.ligand_local_source
print("受体复制且配体局部可产（完整局部单元）: %.1f%%" % (100 * both.mean()))
print("\n按 Tier 的受体复制率:")
print(res.groupby("evidence_tier").receptor_replicated.agg(["count", "mean"]))
