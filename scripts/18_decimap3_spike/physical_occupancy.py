import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261130)
OUT = str(PATHS["work"])

# ---------- 物理常数 ----------
K_B = 1.380649e-23      # Boltzmann, J/K
T_BODY = 310.15         # K
ETA_PLASMA = 1.3e-3     # Pa·s, 血浆黏度（37C）
ETA_WATER = 0.691e-3    # Pa·s, 水（37C）
NA = 6.02214076e23

# 成熟 ET-1：21 肽，约 2.49 kDa
M_DA = 2491.9
M_kg = M_DA * 1.66054e-27
# 球状蛋白经验半径 r(nm) ≈ 0.066 * M(kDa)^(1/3)
r_nm = 0.066 * (M_DA / 1000.0) ** (1 / 3)
r_m = r_nm * 1e-9
D_water = K_B * T_BODY / (6 * np.pi * ETA_WATER * r_m)
D_plasma = K_B * T_BODY / (6 * np.pi * ETA_PLASMA * r_m)
print(f"ET-1 估算半径 r={r_nm:.3f} nm")
print(f"扩散系数 D(水)={D_water:.3e} m2/s, D(血浆)={D_plasma:.3e} m2/s")

# ---------- 反应-扩散衰减长度 ----------
# lambda = sqrt(D / k_deg)；给清除半衰期范围，k_deg = ln2/t_half
t_half_s = np.array([60, 120, 300, 600])  # 1–10 分钟（血浆短肽）
k_deg = np.log(2) / t_half_s
lam = np.sqrt(D_plasma / k_deg)
print("\n清除半衰期(分):", t_half_s / 60)
print("衰减长度 lambda(mm):", np.round(lam * 1e3, 2))

# ---------- 室模型：稳态血浆浓度 ----------
# c_ss = Q / CL；以 normal 基线浓度为锚，PSC 源强升高
# 血浆 ET-1 生理基线先验（pM）：文献量级，标注为待校准先验
n_mc = 20000
c_normal_pM = rng.lognormal(mean=np.log(1.2), sigma=0.35, size=n_mc)
# 源强升高倍数先验：数据中静脉内皮 EDN1 约 13.7x，保守取 2–8x 净入血
fold = rng.uniform(2.0, 8.0, size=n_mc)
# 清除非线性饱和：用幂律折减，疾病升高不会完全等于表达倍数
c_psc_pM = c_normal_pM * fold ** 0.85

# Kd 先验（ET-1/EDNRA 高亲和，pM–nM 级，待 ChEMBL 校准）
Kd_pM = 10 ** rng.uniform(np.log10(100), np.log10(10000), size=n_mc)


def langmuir(c, kd):
    return c / (c + kd)


theta_n = langmuir(c_normal_pM, Kd_pM)
theta_p = langmuir(c_psc_pM, Kd_pM)

print("\n========== 受体占据后验（蒙特卡洛）==========")
for name, th in [("normal", theta_n), ("PSC", theta_p)]:
    q = np.percentile(th, [2.5, 50, 97.5])
    print(f"{name:7s} theta: 中位 {q[1]:.4f} | 95% CrI "
          f"[{q[0]:.4f}, {q[2]:.4f}]")
diff = theta_p - theta_n
ratio = theta_p / np.maximum(theta_n, 1e-9)
print(f"占据差 Δtheta 中位 {np.median(diff):.4f}, "
      f"95% CrI [{np.percentile(diff,2.5):.4f},"
      f" {np.percentile(diff,97.5):.4f}]")
print(f"P(theta_PSC > theta_normal) = {(theta_p > theta_n).mean():.4f}")

# ---------- 确定性网格：Kd x 浓度倍数 稳健性 ----------
kd_grid = np.logspace(2, 4, 60)         # 100 pM – 10 nM
fold_grid = np.linspace(1.5, 9, 60)
base = 1.2
Z = np.zeros((len(kd_grid), len(fold_grid)))
for i, kd in enumerate(kd_grid):
    for j, f in enumerate(fold_grid):
        cp = base * f ** 0.85
        Z[i, j] = langmuir(cp, kd) - langmuir(base, kd)
grid = pd.DataFrame(Z, index=np.round(kd_grid, 1),
                    columns=np.round(fold_grid, 2))
grid.to_csv(OUT + r"\occupancy_sensitivity_grid.csv", encoding="utf-8-sig")
print("\n全参数空间 Δtheta 最小值:", round(Z.min(), 4),
      "（>0 表示结论在整个先验空间稳健）")

# ---------- Fisher 信息：Kd 可识别性 ----------
# Langmuir theta(c;Kd)=c/(c+Kd)；对 ln Kd 的灵敏度
def dtheta_dlnKd(c, kd):
    return -c * kd / (c + kd) ** 2

c_fixed = np.median(c_psc_pM)
kd_fixed = np.median(Kd_pM)
sens = abs(dtheta_dlnKd(c_fixed, kd_fixed))
# 假设占据测量噪声 sigma_theta，Fisher 信息 = sens^2/sigma^2
for sigma in [0.02, 0.05, 0.10]:
    FI = sens ** 2 / sigma ** 2
    se_lnKd = 1 / np.sqrt(FI)
    print(f"测量噪声 sigma={sigma:.2f}: 对 lnKd 的 SE={se_lnKd:.3f}"
          f"（约 {np.exp(se_lnKd):.2f} 倍 Kd 不确定度）")

# 保存占据后验样本摘要
post = pd.DataFrame({
    "c_normal_pM": c_normal_pM, "c_psc_pM": c_psc_pM,
    "Kd_pM": Kd_pM, "theta_normal": theta_n, "theta_psc": theta_p})
post.describe(percentiles=[.025, .5, .975]).to_csv(
    OUT + r"\occupancy_posterior_summary.csv", encoding="utf-8-sig")
print("\nsaved physical outputs.")
