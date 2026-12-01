import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261130)
N = 30000
OUT = os.path.join(str(PATHS["work"]), "wp21_physical")

# ============ 1. 带先验的参数（全部有来源，见 G3/锚定报告）============
# 成熟 ET-1/EDNRA Kd：0.03-0.85 nM
Kd_nM = 10 ** rng.uniform(np.log10(0.03), np.log10(0.85), N)
Kd = Kd_nM * 1e-9  # M

# big ET-1 血浆：1-10 pg/mL，MW 4283 Da -> 0.23-2.3 pM
cb_pM = 10 ** rng.uniform(np.log10(0.23), np.log10(2.3), N)
cb = cb_pM * 1e-12  # M

# ECE 催化效率 kcat/Km：7.14e3 M^-1 s^-1（实验 2.2uM/0.0157s），±50%
kcatKm = 7.14e3 * 10 ** rng.uniform(np.log10(0.5), np.log10(2.0), N)

# 成熟 ET-1 扩散（血浆）与降解
D = 1.953e-9
# lambda 0.41-1.3 mm -> k_deg = D/lambda^2
lam_m = 10 ** rng.uniform(np.log10(4.1e-4), np.log10(1.3e-3), N)
k_deg = D / lam_m ** 2
# 局部区室尺度 a：10-100 um，扩散流失 D/a^2
a_m = 10 ** rng.uniform(np.log10(1e-5), np.log10(1e-4), N)
k_diff = D / a_m ** 2
k_clear = k_deg + k_diff

# ============ 2. 局部酶浓度 E（核心不确定项，做敏感性）============
# 不臆造单点：扫描 E，看在合理酶量下能否自然产生目标占据
# 先看"典型 E"下的占据后验。E 取 1-100 nM（膜表面酶的常见局部浓度范围，宽先验）
E_nM = 10 ** rng.uniform(np.log10(1.0), np.log10(100.0), N)
E = E_nM * 1e-9  # M

# ============ 3. 前体-酶-局部区室稳态 ============
# 生成速率 S = (kcat/Km) * cb * E  (M/s)
S = kcatKm * cb * E
# 局部成熟 ET-1 稳态 L = S / k_clear
L = S / k_clear
L_nM = L / 1e-9

# ============ 4. Langmuir 占据 ============
theta = L / (L + Kd)
print("===== 典型酶量(1-100 nM)下局部成熟 ET-1 与占据 =====")
qL = np.percentile(L_nM, [2.5, 50, 97.5])
qT = np.percentile(theta, [2.5, 50, 97.5])
print(f"局部成熟 ET-1 (nM) 中位 {qL[1]:.3f} CrI [{qL[0]:.3f},{qL[2]:.3f}]")
print(f"占据 theta 中位 {qT[1]:.3f} CrI [{qT[0]:.3f},{qT[2]:.3f}]")

# ============ 5. 反推：达到目标占据所需局部酶浓度 ============
print("\n===== 达到目标占据所需局部酶浓度 E =====")
# theta = L/(L+Kd), L=S/k_clear=(kcatKm cb E)/k_clear
# 解 E：theta*Kd/(1-theta) = (kcatKm cb/k_clear) E
E_need_rows = []
for target in [0.05, 0.20, 0.50]:
    L_need = target * Kd / (1 - target)
    E_need = L_need * k_clear / (kcatKm * cb)
    E_need_nM = E_need / 1e-9
    q = np.percentile(E_need_nM, [2.5, 50, 97.5])
    print(f"  目标 {target:.0%}: E 中位 {q[1]:.2f} nM CrI [{q[0]:.2f},{q[2]:.2f}]")
    E_need_rows.append({"target_occupancy": target,
                        "E_median_nM": q[1], "E_q25_nM": q[0],
                        "E_q975_nM": q[2]})

# ============ 6. 酶浓度-占据曲线（中位参数）============
E_grid = np.logspace(-1, 3, 100)  # 0.1-1000 nM
med = {"Kd": np.median(Kd), "cb": np.median(cb), "kcatKm": np.median(kcatKm),
       "k_clear": np.median(k_clear)}
L_curve = (med["kcatKm"] * med["cb"] * (E_grid * 1e-9)) / med["k_clear"]
theta_curve = L_curve / (L_curve + med["Kd"])
pd.DataFrame({"E_nM": E_grid, "local_ET1_nM": L_curve / 1e-9,
              "occupancy": theta_curve}).to_csv(
    OUT + r"\enzyme_occupancy_curve.csv", index=False, encoding="utf-8-sig")

# ============ 7. 可识别性（Fisher 信息，对 ln E）============
# theta 对 ln E 的敏感度：在 L<<Kd 线性区 theta∝E，饱和后敏感度下降
sens_E = np.abs(theta * (1 - theta))  # dtheta/d ln E（链式近似）
for sigma in [0.05]:
    se = sigma / np.maximum(sens_E, 1e-12)
    print("\n===== ln E 可识别性（测量噪声 0.05）=====")
    print(f"  SE 中位 {np.median(se):.3f}，SE<1（可识别）比例 "
          f"{np.mean(se < 1):.3f}")

# ============ 保存后验 ============
post = pd.DataFrame({"Kd_nM": Kd_nM, "bigET1_pM": cb_pM,
                     "E_nM": E_nM, "local_ET1_nM": L_nM,
                     "occupancy": theta})
post.describe(percentiles=[.025, .5, .975]).to_csv(
    OUT + r"\precursor_enzyme_posterior_summary.csv", encoding="utf-8-sig")
pd.DataFrame(E_need_rows).to_csv(
    OUT + r"\enzyme_needed_for_occupancy.csv", index=False,
    encoding="utf-8-sig")
print("\n已保存 WP15 前体-酶模型产物至:", OUT)
