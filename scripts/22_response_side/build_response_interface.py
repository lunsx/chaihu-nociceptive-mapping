import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp22_response")
reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))

# 受体级（去重），保留分类
rec = reg[["receptor_partner", "classification",
           "receptor_is_complex"]].drop_duplicates("receptor_partner")

# ============ 家族 -> 信号机制/近端效应/功能接口（经典信号生物学）============
def map_signal(c):
    c = str(c)
    # 规则顺序：先特异后宽泛
    if "Chemokines" in c:
        return ("GPCR Gi/o", "PI3K/钙动员", "神经炎症/趋化", "弱-中")
    if "Complement" in c:
        return ("GPCR(C3a/C5a)", "钙动员", "神经炎症", "弱-中")
    if "Interleukin" in c or "Interferon" in c or "Tumor necrosis" in c:
        return ("细胞因子受体", "JAK/STAT, NF-kB", "神经炎症", "中")
    if any(k in c for k in ["Transforming growth", "BMP", "Inhibin",
                            "Growth differentiation"]):
        return ("Ser/Thr 激酶", "SMAD 转录", "再生/转录程序", "间接")
    if any(k in c for k in ["fibroblast", "Platelet-derived", "Vascular endothelial",
                            "Insulin-like", "Neurotrophin", "Ephrin"]):
        return ("受体酪氨酸激酶", "MAPK/PI3K-AKT", "再生/存活,离子通道磷酸化", "中-强")
    if "WNT" in c or "R-spondin" in c:
        return ("Wnt 通路", "beta-catenin/PCP", "发育/再生", "间接")
    if "Netrin" in c or "Semaphorin" in c:
        return ("轴突导向受体", "细胞骨架重排", "轴突导向/再生", "间接")
    # 其余神经肽 GPCR
    return ("GPCR(神经肽)", "IP3/DAG 或 cAMP", "兴奋性调节/敏化", "弱-中")

sig = rec["classification"].apply(map_signal)
rec[["signaling_mechanism", "proximal_effector",
     "functional_interface", "response_strength_prior"]] = pd.DataFrame(
    sig.tolist(), index=rec.index)

# 敏化/再生标记
def role(f):
    roles = []
    if "敏化" in f or "兴奋性" in f:
        roles.append("外周敏化")
    if "再生" in f or "导向" in f or "发育" in f:
        roles.append("再生/轴突")
    if "炎症" in f or "趋化" in f:
        roles.append("神经炎症")
    return ";".join(roles) if roles else "其他"
rec["response_role"] = rec["functional_interface"].apply(role)

# ============ response_interface.csv ============
cols = ["receptor_partner", "classification", "receptor_is_complex",
        "signaling_mechanism", "proximal_effector", "functional_interface",
        "response_role", "response_strength_prior"]
ri = rec[cols].copy()
ri.to_csv(OUT + r"\response_interface.csv", index=False, encoding="utf-8-sig")
print("response_interface.csv 受体数:", len(ri))
print("\n信号机制分布:")
print(ri.signaling_mechanism.value_counts())
print("\n功能角色分布:")
print(ri.response_role.value_counts())
