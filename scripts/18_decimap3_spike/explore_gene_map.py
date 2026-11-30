import pandas as pd
import anndata as ad

cpdb = r"C:\dockwork\decimap\cellphonedb-data\data"

print("=== gene_input.csv ===")
gene = pd.read_csv(cpdb + r"\gene_input.csv")
print("列:", list(gene.columns), "行数:", len(gene))
print(gene.head(3).to_string())

print("\n=== protein_input.csv ===")
prot = pd.read_csv(cpdb + r"\protein_input.csv")
print("列:", list(prot.columns), "行数:", len(prot))
print(prot.head(3).to_string())

psc = ad.read_h5ad(r"C:\dockwork\psc\psc_canonical.h5ad", backed="r")
print("\n=== 肝 var ===")
print("index 前10:", list(psc.var.index[:10]))
print("var 列:", list(psc.var.columns))
if len(psc.var.columns) > 0:
    print(psc.var.head(3).to_string())

drg = ad.read_h5ad(r"C:\dockwork\drg\human_drg.h5ad", backed="r")
print("\n=== DRG var ===")
print("index 前10:", list(drg.var.index[:10]))
print("var 列:", list(drg.var.columns))
