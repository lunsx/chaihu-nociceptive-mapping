# 20_supply_posterior — 供给侧丰度后验（DECIMAP 3.0 全量）

对应全量方案 WP14，关卡 G3。

## 方法

- 以 donor 为独立单位：先算每个 donor × cell_type 的配体均值，再按 cell_type × disease
  跨 donor 汇总均值、donor 间 SD、n_donor，避免伪重复。
- leave-one-donor-out（LODO）检验 PSC vs normal 方向，全部同号才判方向稳定。
- 严格稳健集合：LODO 稳定 + PSC≥0.1 + normal≥0.01，共 264 组合、63 配体。

## 结论

G3 有条件通过。EDN1 在静脉内皮（normal 0.056→PSC 0.692，logFC 3.6）方向稳定，属严格稳健集合。
约 75% 低表达组合方向不稳定，仅作 Tier 3；PBC 仅 2 donor，相关结论降级。

## 产物（data/processed_small/decimap3_full）

- ligand_supply_posterior.csv（宽表）、ligand_supply_long.csv（长表）
- lodo_direction_stability.csv
