import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

cpdb = os.path.join(str(PATHS["work"]), "cellphonedb-data", "data")
prot = pd.read_csv(cpdb + r"\protein_input.csv")
gene = pd.read_csv(cpdb + r"\gene_input.csv")

print("protein_input 列:", list(prot.columns))
print("secreted 标记数:", prot["secreted"].sum(), " receptor 标记数:", prot["receptor"].sum())

# 真分泌蛋白：secreted=True 且 receptor=False
true_secreted = set(prot[(prot["secreted"]) & (~prot["receptor"])]["uniprot"])
print("secreted 且非 receptor 的蛋白数:", len(true_secreted))

u2ens = dict(zip(gene["uniprot"], gene["ensembl"]))
secreted_ens = {u2ens[u] for u in true_secreted if u in u2ens}
print("对应 ensembl 数:", len(secreted_ens))

# 检查被误判的"配体"在源表里的标记
checks = ["GRIA1", "HTR1A", "NR3C1", "PTGER1", "GABBR1", "ADRA1A",
          "EDN1", "CCL2", "IL10", "TNF", "FGF2", "VEGFA", "WNT1",
          "DLL1", "EFNA1", "SEMA3A", "IL35_receptor", "TNFRSF14"]
sym2u = dict(zip(gene["hgnc_symbol"], gene["uniprot"]))
print("\n符号 | uniprot | secreted | receptor | 在真分泌集合")
for s in checks:
    u = sym2u.get(s)
    if u is None:
        print(f"{s:14s} (gene表无此符号)"); continue
    row = prot[prot["uniprot"] == u]
    sec = bool(row["secreted"].iloc[0]) if len(row) else False
    rec = bool(row["receptor"].iloc[0]) if len(row) else False
    print(f"{s:14s} {u:10s} sec={sec} rec={rec} 真分泌={u in true_secreted}")
