import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import anndata as ad
import pandas as pd
import numpy as np

# ---------- 输入 ----------
cpdb = os.path.join(str(PATHS["work"]), "cellphonedb-data", "data")
prot = pd.read_csv(cpdb + r"\protein_input.csv")
gene = pd.read_csv(cpdb + r"\gene_input.csv")
comp = pd.read_csv(cpdb + r"\complex_input.csv")
lr = pd.read_csv(os.path.join(str(PATHS["work"]), "lr_reference.csv"))

liver = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"), backed="r")
drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"), backed="r")

# ---------- 可信分泌配体（secreted 且非 receptor）----------
true_secreted = set(prot[(prot["secreted"]) & (~prot["receptor"])]["uniprot"])
u2ens = dict(zip(gene["uniprot"], gene["ensembl"]))
u2sym = dict(zip(gene["uniprot"], gene["hgnc_symbol"]))
secreted_ens = {u2ens[u] for u in true_secreted if u in u2ens}
tm_set = set(prot[prot["transmembrane"]]["uniprot"])

# 复合物组成
complex_cols = ["uniprot_1", "uniprot_2", "uniprot_3", "uniprot_4", "uniprot_5"]
complex_members = {}
for _, r in comp.iterrows():
    complex_members[r["complex_name"]] = [r[c] for c in complex_cols if pd.notna(r[c])]

liver_genes = set(liver.var.index)
drg_genes = set(drg.var.index)
drg_sym = drg.var["hgnc_symbol"]

# ---------- 逐路径构建 ----------
rows = []
for _, r in lr.iterrows():
    # 仅保留方向正确的真分泌配体
    if r["ligand_ensembl"] not in secreted_ens:
        continue
    if str(r["classification"]).startswith("Adhesion"):
        continue
    lig_u = r["ligand_uniprot"]
    subs_ens = [g for g in str(r["receptor_ensembl_list"]).split(";")]
    lig_ok = r["ligand_ensembl"] in liver_genes
    rec_ok = all(g in drg_genes for g in subs_ens)
    if not (lig_ok and rec_ok):
        continue
    # 受体亚基符号
    if r["receptor_is_complex"] and r["receptor_partner"] in complex_members:
        sub_syms = [u2sym.get(u, u) for u in complex_members[r["receptor_partner"]]]
    else:
        sub_syms = [drg_sym.get(g, g) for g in subs_ens]
    rows.append({
        "ligand_uniprot": lig_u,
        "ligand_symbol": r["ligand_symbol"],
        "ligand_ensembl": r["ligand_ensembl"],
        "receptor_partner": r["receptor_partner"],
        "receptor_ensembl_list": r["receptor_ensembl_list"],
        "receptor_is_complex": bool(r["receptor_is_complex"]),
        "receptor_subunit_symbols": ";".join(sub_syms),
        "classification": r["classification"],
        "membrane_associated": lig_u in tm_set,
    })

reg = pd.DataFrame(rows).drop_duplicates(
    subset=["ligand_ensembl", "receptor_ensembl_list"]).reset_index(drop=True)
reg.insert(0, "path_id", ["P{:04d}".format(i + 1) for i in range(len(reg))])

out = os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv")
reg.to_csv(out, index=False, encoding="utf-8-sig")

# ---------- 诊断 ----------
print("候选路径数:", len(reg))
print("独立配体数:", reg["ligand_ensembl"].nunique())
print("独立受体(partner)数:", reg["receptor_partner"].nunique())
print("膜相关路径数:", reg["membrane_associated"].sum())
print("复合物受体路径数:", reg["receptor_is_complex"].sum())
print("\n=== 按 classification Top 20 ===")
print(reg.groupby("classification").size().sort_values(ascending=False).head(20))
print("\n=== 膜相关配体清单（供物理模块重点核查）===")
print(sorted(reg[reg["membrane_associated"]]["ligand_symbol"].unique()))
print("\n已保存:", out)
