import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
ppb = pd.read_excel(D + "PPB-Affinity.xlsx")
ppb["all"] = (ppb["Ligand Name"].astype(str) + " || " + ppb["Receptor Name"].astype(str)).str.upper()

# 配体 symbol -> 名称关键词（官方全称核心词/别名，手动策展）
KW = {
 "ADM": ["ADRENOMEDULLIN"], "AGRN": ["AGRIN"], "ANXA1": ["ANNEXIN A1"],
 "APOE": ["APOLIPOPROTEIN E"], "CCL2": ["C-C MOTIF CHEMOKINE 2", "MCP-1", "MONOCYTE CHEMOATTRACTANT PROTEIN 1"],
 "CCL21": ["C-C MOTIF CHEMOKINE 21"], "CCL28": ["C-C MOTIF CHEMOKINE 28"], "CCL4": ["C-C MOTIF CHEMOKINE 4"],
 "CCL5": ["C-C MOTIF CHEMOKINE 5", "RANTES"], "CXCL14": ["C-X-C MOTIF CHEMOKINE 14"],
 "CXCL3": ["C-X-C MOTIF CHEMOKINE 3"], "CXCL8": ["INTERLEUKIN-8", "INTERLEUKIN 8", "C-X-C MOTIF CHEMOKINE 8"],
 "AREG": ["AMPHIREGULIN"], "GDF2": ["GROWTH/DIFFERENTIATION FACTOR 2", "BMP-9", "BMP9"],
 "IGFBP3": ["INSULIN-LIKE GROWTH FACTOR-BINDING PROTEIN 3"], "IL18": ["INTERLEUKIN-18", "INTERLEUKIN 18"],
 "IL1B": ["INTERLEUKIN-1 BETA", "INTERLEUKIN 1 BETA"], "MDK": ["MIDKINE"], "NTN4": ["NETRIN-4", "NETRIN 4"],
 "NTF3": ["NEUROTROPHIN-3", "NEUROTROPHIN 3"], "PDGFB": ["PLATELET-DERIVED GROWTH FACTOR", "PDGF"],
 "PSAP": ["PROSAPOSIN"], "RSPO3": ["R-SPONDIN-3", "R-SPONDIN 3"], "RELN": ["REELIN"],
 "SEMA3F": ["SEMAPHORIN-3F", "SEMAPHORIN 3F"], "TGFB1": ["TRANSFORMING GROWTH FACTOR BETA-1", "TGF-BETA-1", "TGF BETA-1"],
 "TGFB3": ["TRANSFORMING GROWTH FACTOR BETA-3", "TGF-BETA-3", "TGF BETA-3"],
 "FASLG": ["FAS LIGAND", "SUPERFAMILY MEMBER 6"], "TNFSF10": ["APOPTOSIS-INDUCING LIGAND", "TRAIL", "SUPERFAMILY MEMBER 10"],
 "TNFRSF11B": ["OSTEOPROTEGERIN", "SUPERFAMILY MEMBER 11B"], "TNFSF13": ["SUPERFAMILY MEMBER 13", "APRIL"],
 "TNFSF13B": ["B-CELL ACTIVATION FACTOR", "BAFF", "SUPERFAMILY MEMBER 13B"],
 "TNFSF14": ["SUPERFAMILY MEMBER 14", "LIGHT"], "VEGFA": ["VASCULAR ENDOTHELIAL GROWTH FACTOR A"],
 "VEGFB": ["VASCULAR ENDOTHELIAL GROWTH FACTOR B"], "ALCAM": ["CD166"], "CD40LG": ["CD40 LIGAND"],
 "SIGLEC10": ["SIGLEC-10", "SIGLEC 10"], "FBN1": ["FIBRILLIN-1", "FIBRILLIN 1"],
 "LAMA2": ["LAMININ SUBUNIT ALPHA-2", "LAMININ SUBUNIT ALPHA 2"],
 "LCN2": ["LIPOCALIN-2", "LIPOCALIN 2", "GELATINASE-ASSOCIATED LIPOCALIN"],
 "TGM2": ["GAMMA-GLUTAMYLTRANSFERASE 2", "GLUTAMINE GAMMA-GLUTAMYLTRANSFERASE 2"],
}

audit = []
for sym, kws in KW.items():
    mask = ppb["all"].apply(lambda s: any(k in s for k in kws))
    sub = ppb[mask]
    for _, r in sub.iterrows():
        audit.append({"ligand_symbol": sym, "PDB": r["PDB"], "Ligand Name": r["Ligand Name"],
                      "Receptor Name": r["Receptor Name"], "KD(M)": r["KD(M)"],
                      "Affinity Method": r["Affinity Method"], "Source": r["Source Data Set"]})

au = pd.DataFrame(audit)
print("配体在 PPB 中有记录的:", au.ligand_symbol.nunique() if len(au) else 0)
print(au.groupby("ligand_symbol").size().sort_values(ascending=False).to_string())
au.to_csv(D + "ppb_ligand_audit.csv", index=False, encoding="utf-8-sig")
print("\n审计表已存 ppb_ligand_audit.csv，总记录:", len(au))
