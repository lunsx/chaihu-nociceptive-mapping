import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import anndata as ad
import pandas as pd

liver = ad.read_h5ad(os.path.join(str(PATHS["psc"]), "psc_canonical.h5ad"), backed="r")
lr = pd.read_csv(os.path.join(str(PATHS["work"]), "lr_reference.csv"))

# 配体 biotype
bio = liver.var["feature_biotype"]
sym = liver.var["feature_name"]

suspect_classes = ["Signaling by Glutamate", "Signaling by GABA",
                   "Signaling by Serotonin", "Signaling by Notch",
                   "Signaling by Ephrin", "Signaling by WNT",
                   "Signaling by Steroids", "Signaling by Noradrenaline",
                   "Signaling by Prostaglandin", "Signaling by Choline acetyltransferase",
                   "Signaling by Semaphorin"]
for c in suspect_classes:
    sub = lr[lr["classification"] == c]
    ligs = sub["ligand_symbol"].unique()[:12]
    print(f"--- {c} (配体数 {sub['ligand_symbol'].nunique()}) ---")
    print("  ", list(ligs))

# 经典分泌蛋白类对照
print("\n===== 经典可溶分泌类 =====")
good = ["Signaling by Chemokines", "Signaling by Interleukin",
        "Signaling by Tumor necrosis factor", "Signaling by Endothelin",
        "Signaling by Fibroblast growth factor", "Signaling by Vascular endothelial growth factor",
        "Signaling by Transforming growth factor", "Signaling by Galanin"]
for c in good:
    sub = lr[lr["classification"] == c]
    print(f"--- {c} ---")
    print("  ", list(sub["ligand_symbol"].unique()[:12]))

# 全部配体的 biotype 分布
lig_bio = lr["ligand_ensembl"].map(lambda g: bio.get(g))
print("\n=== 配体 feature_biotype 分布 ===")
print(lig_bio.value_counts())
