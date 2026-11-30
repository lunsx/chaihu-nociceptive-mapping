# 19_candidate_registry — 候选路径与先验登记（DECIMAP 3.0 全量）

对应全量方案 WP13。目标：建立唯一候选主表与参数先验台账，作为后续模块的唯一输入。

## 关键设计

1. **方向校正**：原 `lr_reference.csv`（2210 对）在小分子神经递质/核受体通路上方向错误——
   谷氨酸、GABA、5-羟色胺、类固醇、前列腺素、去甲肾上腺素等真正配体是小分子、不在蛋白表，
   兜底逻辑把受体（GRIA/GABBR/HTR/NR3C/PTGER/ADR）误填为"配体"。
2. **可信配体判据**：仅采用 CellPhoneDB `protein_input` 中 `secreted=True 且 receptor=False` 的
   477 个真分泌蛋白，自动排除方向错误路径。该判据经逐条验证，误判受体全排除、真分泌蛋白全保留。
3. **两端可测**：配体在肝 h5ad 可测、受体全部亚基在 DRG h5ad 可测；剔除 Adhesion 接触依赖类。
4. **膜相关不硬删**：`transmembrane=True` 仅写入 `membrane_associated` 标签（82 路径），
   可溶/膜锚定的区分交给 WP15 物理占据后验裁决，不手工一刀切。

## 产物

- `candidate_registry.csv`：856 路径、358 独立配体、339 受体；含 path_id、复合物亚基、分类、膜标签。
- `prior_provenance.csv`：参数先验台账框架；EDN1 路径（P0193/P0194）已填入 17 条锚点，
  其余 854 路径标 unanchored，后续批量补。

## 脚本顺序

explore_*.py / verify_secreted_direction.py 为诊断；正式产物由
build_candidate_registry.py → build_prior_provenance.py 生成。
