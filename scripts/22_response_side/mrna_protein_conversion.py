import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261130)
OUT = os.path.join(str(PATHS["work"]), "wp22_response")
ab = pd.read_csv(OUT + r"\receptor_cluster_mrna.csv")

# ============ mRNA -> 相对蛋白丰度（蒙特卡洛，不臆造绝对浓度）============
# 不确定性来源：mRNA-蛋白相关性有限，对数尺度噪声 SD 取 0.5-1.0（宽先验）
N = 4000
mrna = ab["receptor_mrna"].values
# 零/近零 mRNA 加基础平滑，避免 log(0)
m_safe = np.maximum(mrna, 1e-3)

# 每个受体×cluster 抽样：log 蛋白 = log(mrna) + 噪声
noise_sd = rng.uniform(0.5, 1.0, N)
# 向量化：对每条记录用一组随机噪声（这里用解析近似，逐记录抽 N 太重，采用分位数映射）
z = rng.standard_normal((len(ab), 200))
sd = rng.uniform(0.5, 1.0, (len(ab), 1))
log_p = np.log(m_safe)[:, None] + z * sd
p = np.exp(log_p)
# 零 mRNA 记录：蛋白限制在基础水平（低）
zero_mask = (mrna < 1e-3)
p[zero_mask] = np.minimum(p[zero_mask], 1e-3)

ab["protein_rel_median"] = np.median(p, axis=1)
ab["protein_rel_q25"] = np.percentile(p, 2.5, axis=1)
ab["protein_rel_q975"] = np.percentile(p, 97.5, axis=1)
ab["zero_mrna_flag"] = zero_mask

# 不确定性宽度（log 尺度 CrI 宽度）
ab["uncertainty_log_width"] = np.log(ab["protein_rel_q975"] /
                                     np.maximum(ab["protein_rel_q25"], 1e-12))

# ============ receptor_abundance.csv（最终受体丰度）============
out_cols = ["receptor_partner", "is_complex", "cluster", "receptor_mrna",
            "pct_expressing", "protein_rel_median", "protein_rel_q25",
            "protein_rel_q975", "uncertainty_log_width", "zero_mrna_flag"]
final = ab[out_cols].copy()
final.to_csv(OUT + r"\receptor_abundance.csv", index=False,
             encoding="utf-8-sig")
print("receptor_abundance.csv 行:", len(final))
print("零mRNA受体×cluster 数:", int(zero_mask.sum()),
      f"({zero_mask.mean():.1%})")
print("\n示例（EDNRA 相关）:")
edn = final[final.receptor_partner.isin(["P25101", "P24530"])]
print(edn[edn.cluster.isin(["H13", "H1"])][["receptor_partner",
      "cluster", "receptor_mrna", "protein_rel_median",
      "zero_mrna_flag"]].to_string(index=False))
