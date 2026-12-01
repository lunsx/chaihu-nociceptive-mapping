import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261130)
N = 40000
OUT = os.path.join(str(PATHS["work"]), "wp21_physical")

# ============ 带先验参数（均有文献来源）============
Kd = (10 ** rng.uniform(np.log10(0.03), np.log10(0.85), N)) * 1e-9      # M
# big ET-1 血浆 ~1 pM（Davenport），范围 0.5-3 pM
cb = (10 ** rng.uniform(np.log10(0.5), np.log10(3.0), N)) * 1e-12       # M
# 肝病循环升高（NEJM1992 约8x，宽先验 1-10x）
dis_mult = 10 ** rng.uniform(0, np.log10(10), N)
cb_d = cb * dis_mult
# ECE 催化效率
kcatKm = 7.14e3 * 10 ** rng.uniform(np.log10(0.5), np.log10(2.0), N)
# 局部酶浓度 1-100 nM
E = (10 ** rng.uniform(np.log10(1.0), np.log10(100.0), N)) * 1e-9       # M
# 清除：降解(由lambda反推 0.001-0.012) + 对流(0.001-0.01)，不再用 D/a^2
lam = 10 ** rng.uniform(np.log10(4.1e-4), np.log10(1.3e-3), N)
k_deg = 1.953e-9 / lam ** 2
k_adv = 10 ** rng.uniform(-3, -2, N)
k_clear = k_deg + k_adv

def occupancy(phi):
    """phi: 膜表面分配系数；返回局部成熟ET-1(nM)与占据"""
    q = kcatKm * (phi * cb_d) * E          # M/s
    L = q / k_clear                         # M
    return L / 1e-9, L / (L + Kd)

# ============ 三情景 MC ============
scenarios = {
    "A_纯循环(无膜浓缩)": 1.0,
    "B_膜表面浓缩": 10 ** rng.uniform(0, np.log10(600), N),
}
rows = []
for name, phi in scenarios.items():
    L_nM, th = occupancy(phi)
    qL = np.percentile(L_nM, [2.5, 50, 97.5])
    qT = np.percentile(th, [2.5, 50, 97.5])
    rows.append({"scenario": name,
                 "L_median_nM": qL[1], "L_q25": qL[0], "L_q975": qL[2],
                 "theta_median": qT[1], "theta_q25": qT[0],
                 "theta_q975": qT[2],
                 "P_theta_gt_5pct": np.mean(th > 0.05),
                 "P_theta_gt_20pct": np.mean(th > 0.20)})
    print(f"【{name}】占据中位 {qT[1]:.4f} CrI[{qT[0]:.4f},{qT[2]:.4f}] "
          f"P(>5%)={np.mean(th>0.05):.3f} P(>20%)={np.mean(th>0.20):.3f}")

# 情景 C：局部内皮旁分泌（成熟ET-1直接局部释放，basolateral 100x）
# 局部成熟 ET-1 = 血浆ET × 100，血浆ET取0.5-5pM
plasma_ET = (10 ** rng.uniform(np.log10(0.5), np.log10(5.0), N)) * 1e-12
L_C = plasma_ET * dis_mult * 100
th_C = L_C / (L_C + Kd)
qT = np.percentile(th_C, [2.5, 50, 97.5])
rows.append({"scenario": "C_局部内皮旁分泌(100x)",
             "L_median_nM": np.median(L_C)/1e-9, "L_q25": np.percentile(L_C,2.5)/1e-9,
             "L_q975": np.percentile(L_C,97.5)/1e-9,
             "theta_median": qT[1], "theta_q25": qT[0], "theta_q975": qT[2],
             "P_theta_gt_5pct": np.mean(th_C>0.05),
             "P_theta_gt_20pct": np.mean(th_C>0.20)})
print(f"【C_局部内皮旁分泌】占据中位 {qT[1]:.4f} CrI[{qT[0]:.4f},{qT[2]:.4f}] "
      f"P(>5%)={np.mean(th_C>0.05):.3f} P(>20%)={np.mean(th_C>0.20):.3f}")

# ============ 反推：20%占据所需 (phi × E) 组合 ============
# L = kcatKm*phi*cb*E/k_clear = 0.25 Kd  -> phi*E = 0.25 Kd k_clear/(kcatKm cb)
target_L = 0.25 * Kd
phiE = target_L * k_clear / (kcatKm * cb_d)
print("\n20%占据所需 phi×E 中位 =", f"{np.median(phiE):.2e}", "M")
print("  若 E=10nM 需 phi 中位 =", f"{np.median(phiE/1e-8):.0f}",
      " | E=100nM 需 phi =", f"{np.median(phiE/1e-7):.0f}")

pd.DataFrame(rows).to_csv(OUT + r"\three_scenario_occupancy.csv",
                          index=False, encoding="utf-8-sig")
print("\n已保存三情景对比:", OUT + r"\three_scenario_occupancy.csv")
