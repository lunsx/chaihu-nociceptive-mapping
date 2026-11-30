# 22_response_side — DRG 响应侧（DECIMAP 3.0 全量）

对应全量方案 WP16。

## 方法

- 按 cluster 计算受体表达：复合物取最弱亚基（min across subunits），单蛋白直接取，共 339 受体 × 15 cluster。
- mRNA→蛋白转换：不臆造绝对蛋白浓度，用对数尺度宽先验（噪声 SD 0.5–1.0）蒙特卡洛输出
  带 CrI 的相对受体丰度，保留零 mRNA→低蛋白约束。
- 下游通路接口：按受体家族映射信号机制（GPCR/RTK/细胞因子/SMAD/Wnt/轴突导向）、近端效应
  与功能角色（外周敏化、再生/轴突、神经炎症），只做"占据→响应"接口登记，不主张未观测因果强度。

## 产物（data/processed_small/decimap3_full）

- receptor_abundance.csv（受体丰度，含蛋白相对中位数与 CrI、不确定性宽度、零 mRNA 标记）
- response_interface.csv（信号机制、近端效应、功能接口、响应角色）
- receptor_cluster_mrna.csv（受体 × cluster mRNA 中间表）

## 边界

- 39.5% 受体×cluster 为零 mRNA，蛋白限制在基础水平，不纳入强响应证据。
- 相对丰度为无量纲量，不能解读为绝对蛋白浓度；绝对浓度需配对蛋白数据校准。
