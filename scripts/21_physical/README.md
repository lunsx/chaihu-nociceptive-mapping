# 21_physical — 物理剂量与占据（DECIMAP 3.0 全量）

对应全量方案 WP15，关卡 G4。

## 方法

- 受体平衡亲和力：BindingDB REST（getLigandsByUniprots），逐受体缓存，优先 Kd 其次 Ki。
- 配体血浆浓度：Human Protein Atlas blood（IM 免疫 / MS 质谱），逐基因缓存。
- 配体物理特征：UniProt 分子量、亚细胞定位、分泌方式。
- 前体-酶模型：big ET-1（pM）经 ECE（Michaelis-Menten，kcat/Km 7.14×10³）→ 成熟 ET-1
  → 局部区室清除 → Langmuir 占据，蒙特卡洛传播不确定性。
- 三情景对比：纯循环 / 膜表面浓缩（1–600×）/ 局部内皮旁分泌（基底外侧 100×）。
- 循环可及性判据：c_plasma/Kd 与达到 20% 占据所需富集倍数。

## 结论

G4 结论：ET-1 经循环做"肝→DRG 长途"物理不成立（三方法一致），真正成立的是局部内皮-神经旁分泌。
856 路径分层：12 条直接循环可达（Tier1）、16 条需局部富集（Tier2）、22 条前体需加工、
9 条误关联剔除、139 条仅局部旁分泌、18 条膜锚定；400 复合物无单一 Kd、240 数据不足。

## 运行顺序

1. fetch_all_receptor_affinity.py（受体 Kd）
2. fetch_ligand_uniprot_clean.py（配体 UniProt）
3. fetch_hpa_blood.py（HPA 血浆浓度）
4. fetch_receptor_names.py（受体基因名）
5. explore_physical_features.py（物理特征）
6. precursor_enzyme_model.py、physical_model_v2.py（前体-酶与三情景）
7. build_circulation_score.py、refine_score.py（评分与精炼）
8. cross_analysis.py（供给侧 × 循环可达交叉）

## 产物（data/processed_small/decimap3_full）

- receptor_affinity_summary.csv、ligand_uniprot_info.csv、ligand_blood_concentration.csv
- ligand_physical_features.csv、receptor_gene_map.csv、precursor_processing_registry.csv
- three_scenario_occupancy.csv、circulation_accessibility_scoring.csv、circulation_score_refined.csv
- enzyme_needed_for_occupancy.csv、enzyme_occupancy_curve.csv、precursor_enzyme_posterior_summary.csv
- invalid_uniprot_ids.csv（IFNA1 为基因名，非 accession）

## 口径与局限

- 前体肽用 UniProt 前体 Mass 转换会保守低估浓度（见 G4 报告第七节），不影响 Tier1 完整分泌蛋白结论。
- 受体亲和力为受体中位 Kd，非配对特异性 Kd，Tier1 需配对复核。
- 复合物受体（400）无单一 Kd，处理方式待定。
