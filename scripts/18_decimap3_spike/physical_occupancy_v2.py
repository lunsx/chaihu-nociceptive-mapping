import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261130)
OUT = str(PATHS["work"])
N = 30000

# ===== 真实参数（IUPHAR / 血管结合 / Physiol Rev）=====
# Kd：pKd 9.1-10.5 与血管 Kd 0.14-0.85 nM -> 30 pM - 1 nM
Kd_pM = 10 ** rng.uniform(np.log10(30), np.log10(1000), N)
# 血浆 ET-1：0.1-0.4 pM
c_plasma_n = 10 ** rng.uniform(np.log10(0.10), np.log10(0.40), N)
# PSC 源强升高（保守 2-8x），但基线极低
fold = rng.uniform(2.0, 8.0, N)
c_plasma_p = c_plasma_n * fold ** 0.85


def langmuir(c, kd):
    return c / (c + kd)


# ===== 情景 A：纯循环（无局部富集）=====
thA_n = langmuir(c_plasma_n, Kd_pM)
thA_p = langmuir(c_plasma_p, Kd_pM)
print("===== 情景 A：纯循环血浆浓度 =====")
for nm, th in [("normal", thA_n), ("PSC", thA_p)]:
    q = np.percentile(th, [2.5, 50, 97.5])
    print(f"  {nm:7s} theta 中位 {q[1]:.2e} CrI [{q[0]:.2e},{q[2]:.2e}]")
print("  即稳态占据约 0.01%-0.1%，循环层面无法驱动显著响应")

# ===== 情景 B：局部富集（神经末梢旁分泌）=====
# 求达到目标占据所需的富集因子
print("\n===== 情景 B：所需局部富集因子 =====")
for target in [0.05, 0.2, 0.5]:
    # theta = c*E / (c*E + Kd) -> E = theta*Kd / (c*(1-theta))
    E_n = target * Kd_pM / (c_plasma_p * (1 - target))
    q = np.percentile(E_n, [50, 2.5, 97.5])
    print(f"  目标占据 {target:.0%}: 需富集中位 {q[0]:.0f}x "
          f"(范围 {q[1]:.0f}-{q[2]:.0f}x)")

# 扫描富集因子，PSC 占据曲线
enr_grid = np.logspace(0, 4.5, 80)
med_kd = np.median(Kd_pM)
med_cp = np.median(c_plasma_p)
med_cn = np.median(c_plasma_n)
curve = pd.DataFrame({
    "enrichment": enr_grid,
    "theta_PSC": langmuir(med_cp * enr_grid, med_kd),
    "theta_normal": langmuir(med_cn * enr_grid, med_kd),
})
curve.to_csv(OUT + r"\enrichment_occupancy_curve.csv", index=False,
             encoding="utf-8-sig")

# ===== 可识别性（真实 Kd 下）=====
print("\n===== 可识别性 =====")
# 在情景 A 线性区，只能识别 c/Kd；情景 B 当 c_local~Kd 时 Kd 可识别
for E in [1, 100, 1000, 5000]:
    c = med_cp * E
    sens = abs(-c * med_kd / (c + med_kd) ** 2)  # dtheta/d lnKd
    for sigma in [0.05]:
        se = sigma / sens
        print(f"  富集 {E:5d}x: 局部 c/Kd={c/med_kd:.3f}, "
              f"lnKd 的 SE={se:.2f} ({np.exp(se):.1f}x)")

# ===== 阴性对照：CCL2 -> CCR2（受体不表达）=====
print("\n===== 阴性对照 CCL2/CCR2 =====")
print("  CCR2 最大 cluster 表达 0.013（EDNRA 0.933 的 1.4%），")
print("  功能受体缺失，无论浓度如何，有效占据趋近 0 -> 路径证伪")

# 保存情景 A 后验
post = pd.DataFrame({"Kd_pM": Kd_pM, "c_plasma_normal": c_plasma_n,
                     "c_plasma_PSC": c_plasma_p,
                     "theta_A_normal": thA_n, "theta_A_PSC": thA_p})
post.describe(percentiles=[.025, .5, .975]).to_csv(
    OUT + r"\physical_v2_posterior_summary.csv", encoding="utf-8-sig")
print("\nsaved physical v2 outputs.")
