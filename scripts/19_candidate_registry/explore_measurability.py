import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import anndata as ad
import pandas as pd

# backed 模式，不加载全量
liver = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"), backed="r")
drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"), backed="r")
lr = pd.read_csv(os.path.join(str(PATHS["work"]), "lr_reference.csv"))

print("=== liver var 字段 ===")
print(list(liver.var.columns))
print("liver var 索引示例:", list(liver.var.index[:3]))
print("liver obs 字段:", list(liver.obs.columns))
print()
print("=== drg var 字段 ===")
print(list(drg.var.columns))
print("drg var 索引示例:", list(drg.var.index[:3]))
print()

liver_genes = set(liver.var.index)
drg_genes = set(drg.var.index)

# 配体可测性
lig_ens = lr["ligand_ensembl"].dropna().unique()
lig_in_liver = [g for g in lig_ens if g in liver_genes]
print(f"配体基因 {len(lig_ens)} 个，肝可测 {len(lig_in_liver)}")

# 受体可测性（展开复合物）
rec_genes = set()
for x in lr["receptor_ensembl_list"].dropna():
    for g in str(x).split(";"):
        rec_genes.add(g)
rec_in_drg = [g for g in rec_genes if g in drg_genes]
print(f"受体亚基 {len(rec_genes)} 个，DRG 可测 {len(rec_in_drg)}")

# 每条路径：配体肝可测 + 受体全部亚基 DRG 可测
def path_measurable(row):
    if row["ligand_ensembl"] not in liver_genes:
        return False
    subs = [g for g in str(row["receptor_ensembl_list"]).split(";")]
    return all(g in drg_genes for g in subs)

lr["both_measurable"] = lr.apply(path_measurable, axis=1)
print("\n两端都可测的 LR 路径数:", lr["both_measurable"].sum())

# 粘附/接触依赖分类
adhesion = lr["classification"].str.startswith("Adhesion")
print("其中 Adhesion 接触依赖类:", (lr["both_measurable"] & adhesion).sum())
print("非 Adhesion 类:", (lr["both_measurable"] & ~adhesion).sum())

# 非粘附、两端可测，按 classification 分布
keep = lr[lr["both_measurable"] & ~adhesion]
print("\n=== 候选(非粘附,两端可测) classification 分布 ===")
print(keep.groupby("classification").size().sort_values(ascending=False).head(25))
print("\n候选独立配体数:", keep["ligand_ensembl"].nunique())
print("候选路径数:", len(keep))
