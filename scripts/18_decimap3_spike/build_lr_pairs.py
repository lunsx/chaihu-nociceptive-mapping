import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

cpdb = os.path.join(str(PATHS["work"]), "cellphonedb-data", "data")
inter = pd.read_csv(cpdb + r"\interaction_input.csv")
gene = pd.read_csv(cpdb + r"\gene_input.csv")
prot = pd.read_csv(cpdb + r"\protein_input.csv")
comp = pd.read_csv(cpdb + r"\complex_input.csv")

print("directionality 分布:")
print(inter["directionality"].value_counts())

# uniprot -> ensembl / symbol
u2ens = dict(zip(gene["uniprot"], gene["ensembl"]))
u2sym = dict(zip(gene["uniprot"], gene["hgnc_symbol"]))
secreted = set(prot.loc[prot["secreted"], "uniprot"])
receptor = set(prot.loc[prot["receptor"], "uniprot"])

# 复合物 -> 组成 uniprot
complex_cols = ["uniprot_1", "uniprot_2", "uniprot_3", "uniprot_4", "uniprot_5"]
complex_members = {}
for _, r in comp.iterrows():
    members = [r[c] for c in complex_cols if pd.notna(r[c])]
    complex_members[r["complex_name"]] = members

def is_complex(x):
    return x in complex_members

def to_ensembl(x):
    if is_complex(x):
        return [u2ens.get(m) for m in complex_members[x] if m in u2ens]
    return [u2ens.get(x)] if x in u2ens else []

# 只看 Ligand-Receptor
lr = inter[inter["directionality"] == "Ligand-Receptor"].copy()
print("\nLigand-Receptor 交互数:", len(lr))

rows = []
for _, r in lr.iterrows():
    a, b = r["partner_a"], r["partner_b"]
    # 判断哪一侧是分泌配体：单蛋白且 secreted，或非受体
    a_sec = (a in secreted)
    b_sec = (b in secreted)
    if a_sec and not b_sec:
        lig, rec = a, b
    elif b_sec and not a_sec:
        lig, rec = b, a
    else:
        # 兜底：非复合物、非受体的一侧当配体
        if not is_complex(a) and a not in receptor:
            lig, rec = a, b
        else:
            lig, rec = b, a
    lig_ens = to_ensembl(lig)
    rec_ens = to_ensembl(rec)
    if not lig_ens or not rec_ens:
        continue
    rows.append({
        "ligand_uniprot": lig,
        "ligand_symbol": u2sym.get(lig, lig),
        "ligand_ensembl": lig_ens[0],
        "receptor_partner": rec,
        "receptor_ensembl_list": ";".join(rec_ens),
        "receptor_is_complex": is_complex(rec),
        "classification": r["classification"],
    })

lr_table = pd.DataFrame(rows).drop_duplicates(subset=["ligand_ensembl", "receptor_ensembl_list"])
print("可映射 LR 对数:", len(lr_table))
print("独立分泌配体数:", lr_table["ligand_ensembl"].nunique())
out = os.path.join(str(PATHS["work"]), "lr_reference.csv")
lr_table.to_csv(out, index=False, encoding="utf-8-sig")
print("已保存:", out)
print(lr_table.head(10).to_string())
