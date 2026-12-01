import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

cpdb = os.path.join(str(PATHS["work"]), "cellphonedb-data", "data")
prot = pd.read_csv(cpdb + r"\protein_input.csv")
gene = pd.read_csv(cpdb + r"\gene_input.csv")

true_sec = prot[(prot["secreted"]) & (~prot["receptor"])].copy()
print("477 真分泌蛋白中 transmembrane=True 数:", true_sec["transmembrane"].sum())
print("peripheral=True 数:", true_sec["peripheral"].sum())

u2sym = dict(zip(gene["uniprot"], gene["hgnc_symbol"]))
tm = true_sec[true_sec["transmembrane"]]
print("\n=== 标 secreted 但同时 transmembrane 的蛋白（膜锚定/短程）===")
names = [u2sym.get(u, u) for u in tm["uniprot"]]
print(names)

# 看几个关键的
for u in tm["uniprot"]:
    r = prot[prot["uniprot"] == u].iloc[0]
    if u2sym.get(u) in ["EFNA1", "WNT5A", "SEMA3A", "DKK1", "BMP2", "VEGFA", "EDN1"]:
        print(f"\n{u2sym.get(u)}: tm={r['transmembrane']} peripheral={r['peripheral']} desc={r['secreted_desc']}")
