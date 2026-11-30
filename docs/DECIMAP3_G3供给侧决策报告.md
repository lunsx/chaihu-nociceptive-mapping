# 关卡 G3 供给侧后验决策报告（WP14）

日期：2026-11-30
对象：DECIMAP 3.0 全量供给侧，358 候选配体、肝 27 细胞类型、16 donor（normal 6 / PSC 8 / PBC 2）
结论：**G3 有条件通过**。锚定路径 EDN1 落在严格稳健集合；同时如实暴露低表达组合的方向脆弱性。

## 一、方法（相对 spike 的升级）

- 以 **donor 为独立单位**，先在每个 donor × cell_type 内算配体均值，再按 cell_type × disease 跨 donor 汇总均值、donor 间 SD、n_donor，避免把细胞当独立重复（伪重复）。
- 用 **leave-one-donor-out（LODO）** 检验疾病对比方向：逐次剔除一个 donor 重算 logFC，全部同号才判方向稳定。
- 疾病对比为跨不同 donor（每个 donor 仅属单一疾病），故只报告效应量与方向，不夸大个体级因果。

## 二、关键结果

1. 宽表 9,666 个配体-细胞组合，其中 9,308 个含 PSC 对比。
2. **方向稳定率随表达强度上升**：

| PSC 表达区间 | 组合数 | LODO 方向稳定率 |
|---|---|---|
| 0–0.05 | 8,137 | 0.224 |
| 0.05–0.2 | 483 | 0.567 |
| 0.2–0.5 | 188 | 0.590 |
| >0.5 | 142 | 0.514 |

3. **严格稳健组合 264 个、涉及 63 个独立配体**（同时满足 LODO 方向稳定、PSC≥0.1、normal≥0.01）。
4. 高 logFC 但 normal=0 的组合（logFC 7–9）属稀疏零值经 1e-3 平滑产生的"伪高 logFC"，LODO 不稳定，不纳入强证据。

## 三、EDN1 锚定路径

- **vein endothelial cell（静脉内皮）**：normal 0.056 → PSC 0.692，logFC 3.60（约 12.3 倍），LODO 方向稳定 = True。
- 该信号有实质表达、normal 非零、方向稳健，属严格稳健集合，与 spike 早期结论（0.507 vs 0.037）一致并经 donor 层验证。
- 严格稳健集合中的同类高分信号：CCL5、CCL21、CCL4、ANXA1、MDK、IL18、TGFB1、IL1B、CCL2、LGALS3、FASLG、CD40LG 等。

## 四、G3 判定与边界

- **通过**：供给后验可计算、donor 方差有限、存在 264 个可复现稳健组合，EDN1 主线成立。
- **边界**：约 75% 的低表达组合方向不稳定，仅可作 Tier 3 间接证据，不进入主结论；PBC 仅 2 donor，其方差估计不稳定，相关结论降级处理。
- 后续 WP15 物理模块以严格稳健集合为主要输入。

## 产物

- ligand_supply_posterior.csv（宽表）、ligand_supply_long.csv（长表）
- lodo_direction_stability.csv、g3_evaluation.py（本评估）
