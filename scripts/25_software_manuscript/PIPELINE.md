# DECIMAP 3.0 运行顺序与复现说明

本文件定义 DECIMAP 3.0（物理约束下跨器官通讯的可证伪计算筛选框架）从原始数据到证据图谱的完整运行顺序。逻辑工作包 WP13–WP19 对应仓库 scripts/19–25。

## 环境

- Python 3.13：见仓库根目录 requirements.txt / environment.yml，`pip install -r requirements.txt`。
- R 4.6.2 + Bioconductor 3.24：仅外部 rds 读取需要，安装 `Seurat`（含 SeuratObject，v6.0）。
- 网络：外部数据库抓取需可访问 BindingDB / HPA / UniProt / GEO；如经代理，设置 http_proxy。
- 硬件：全流程 CPU 可跑，无需 GPU；大矩阵步骤建议 16GB 以上内存。

## 输入数据（大文件，不入仓）

| 数据 | 路径/来源 | 说明 |
|---|---|---|
| 人肝 PSC | psc_canonical.h5ad | 89,637 细胞 × 32,596 基因 |
| 人 DRG | human_drg.h5ad | 1,837 细胞 × 15 cluster |
| 外部五数据集 | GEO，见 data_manifest.md | 下载方式与校验见 manifest |

## 运行顺序

### WP13 候选路径与先验登记 — scripts/19_candidate_registry
1. explore_class_identity.py / explore_measurability.py / explore_transmembrane.py（探索）
2. build_candidate_registry.py → candidate_registry.csv（856 路径）
3. build_prior_provenance.py → prior_provenance.csv
4. verify_secreted_direction.py（分泌方向核验）

### WP14 供给侧丰度后验（关卡 G3）— scripts/20_supply_posterior
1. explore_donor_structure.py（donor 结构）
2. build_supply_posterior.py → ligand_supply_posterior.csv、lodo_direction_stability.csv
3. g3_evaluation.py（G3 判定）

### WP15 物理剂量与占据（关卡 G4）— scripts/21_physical
1. fetch_ligand_uniprot_clean.py / fetch_receptor_names.py（标识）
2. fetch_hpa_blood.py（血浆浓度）、fetch_all_receptor_affinity.py（亲和力）
3. explore_physical_features.py（物理特征）
4. precursor_enzyme_model.py（前体-酶模型，负面结果）
5. physical_model_v2.py（三情景蒙特卡洛）
6. build_circulation_score.py → circulation_accessibility_scoring.csv
7. refine_score.py → circulation_score_refined.csv（最终分层）
8. cross_analysis.py（交叉分析）

### WP16 DRG 响应侧 — scripts/22_response_side
1. build_receptor_abundance.py → receptor_abundance.csv、receptor_cluster_mrna.csv
2. mrna_protein_conversion.py（mRNA→蛋白不确定性）
3. build_response_interface.py → response_interface.csv

### WP17 证伪与 Tier 分层（关卡 G5）— scripts/23_falsifier
1. build_falsifier.py → falsifier_results.csv（856 → 113 存活）
2. build_evidence_map.py → tier_evidence_map.csv（G5 验收）

### WP18 外部独立验证（关卡 G6）— scripts/24_external_validation
1. export_pbmc.R（GSE239592 PBMC 导出）
2. validate_external.py + sensitivity.py（GSE291435 小鼠坐骨神经）
3. human_drg_replicate.py（GSE296776 人 DRG）
4. read_139103.py + complete_drg.py（GSE139103 完整 DRG）
5. hpsc_sensory.py（GSE307973 hPSC 神经元）
6. analyze_pbmc.py（PBMC 疾病-治疗闭环）

### WP19 软件封装与新稿（关卡 G7）— scripts/25_software_manuscript
- checksum 生成、manifest、新稿与投稿包，见本目录其余文件。

## 口径约定

- 全程使用"未被现有证据证伪"表述，不写"因果已证实"。
- "无证据"标 unanchored/none，与"反证"严格区分，不相互替代。
- 所有阈值在敏感性分析中复算，结论需跨阈值稳健方可采纳。
