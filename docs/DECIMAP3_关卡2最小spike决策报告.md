# DECIMAP 3.0 关卡 2：最小可行 spike 结果与 go/no-go 决策

日期：2026-11-30　状态：**有条件 go（进入全量前需补两类锚定数据）**

---

## 一、一句话结论

「OT 概率耦合 → 物理反应-扩散与 Langmuir 占据 → 外部响应对照」全链路在 EDN1→EDNRA 路径上跑通，占据后验在 PSC 与正常、阳性与阴性之间均有强区分度（Cohen's d 1.12 与 2.22）。但 spike 同时暴露一个不能回避的硬约束：**纯循环血浆浓度下受体占据不足 0.5%、Kd 结构不可识别**；只有在生物学合理的局部富集（约 100×）区间，参数才转为可识别。这一结果本身就是框架可证伪性的证据，而不是失败。

---

## 二、候选路径如何确定，以及为什么剔除大量"看似显著"的配体

从 CellPhoneDB 37 参考数据构建 LR 表（2210 对、696 个分泌配体），与肝 PSC 疾病差异、DRG 受体表达交叉，初筛得到 44 个配体。导师视角逐项剔除：

- **核受体/转录因子**（RORA、PPARA、NR1H3）：不是分泌蛋白，来自 CellPhoneDB 的代谢通路关联，不能入血，剔除。
- **膜结合、接触依赖配体**（JAG1/JAG2/DLL4-Notch、EFNB1/EFNA1-EPH、SDC1/SDC2、ADGRE2/ADGRE5）：需要直接细胞接触，不支持远距离循环通讯，剔除。
- **跨膜接头蛋白**（TYROBP/DAP12）：不是可溶配体，剔除。
- **存疑受体映射**（NTN4→NTRK2：Netrin 经典受体是 UNC5/DCC，TrkB 配体是 BDNF/NTF4），降级。

**最终选定：**

- 正向主路径：**EDN1（PSC 肝静脉内皮，logFC 3.73，mean 0.507）→ EDNRA（DRG H13 cluster，表达 0.933）**。EDNRB 仅 0.128，亚型选择性明确。
- 阴性对照：**CCL2→CCR2**。CCL2 在肝内皮上调（logFC 4.40），但 CCR2 在这份人类 DRG 核测序中最大表达仅 0.013（EDNRA 的 1.4%）。

---

## 三、三段式管道结果

### 1. 非配对 OT 概率耦合

肝 27 个细胞类型与 DRG 15 个 cluster 非配对，以细胞丰度为边缘、以配体-受体协同为成本，自实现熵正则 Sinkhorn，并用 scipy 线性规划精确 OT 对照。关键高受体 cluster 正确耦合：H13（EDNRA 0.933）→ 静脉内皮（EDN1 0.507），H10（0.765）→ 门周肝窦内皮。低表达 cluster 被丰度主导耦合到单核细胞，属边缘约束下的合理行为，有效通讯在物理层进一步筛选。

### 2. 物理反应-扩散与 Langmuir 占据

- 成熟 ET-1（21 肽，2.49 kDa）Stokes-Einstein 估算半径 0.089 nm，血浆扩散系数 D ≈ 1.95×10⁻⁹ m²/s。
- 反应-扩散衰减长度 λ = √(D/k_deg)，按 1–10 分钟清除半衰期约 0.4–1.3 mm。
- Langmuir 占据 θ = c/(c+Kd)，参数用真实区间（见下）。

### 3. 外部响应对照

GSE71021（纯化大鼠神经节细胞，ET-1/ET-2/ET-3 各 3 重复）经 RMA 与基因级 t 检验：14961 个基因中 719 个 logFC>0.3、199 个 nominal p<0.05，但**无基因通过 BH 校正**；Edn1 自身上调（logFC 0.645，p=0.0068）提示正反馈。结论：ET-1 引起神经元转录响应是真实的，但效应温和、小样本下不能夸大单基因效应。

---

## 四、关键发现：循环层面被证伪，局部富集区间才可识别

**真实参数锚定（非假设）：**

- IUPHAR/BPS 指南：[¹²⁵I]ET-1 对人 ETA 的 pKd 9.1–10.5，对应 Kd 约 32 pM–0.79 nM。
- 人体血管平滑肌直接结合 Kd：冠状动脉 0.14、主动脉 0.51、肺动脉 0.85、大隐静脉 0.28 nM。
- Physiological Reviews：血浆 ET-1 仅 0.1–0.4 pM，**低于多数生物学作用的 EC50**；结合近不可逆、解离极慢，ETB 负责循环清除。

**两个情景的对比：**

| 情景 | 局部 c/Kd | 占据中位 | lnKd 可识别性 |
|---|---|---|---|
| A 纯循环（1×） | 0.004 | 0.12%–0.43% | SE=11.6，不可识别 |
| B 局部富集 100× | 0.43 | PSC 30% / normal 10% | SE=0.24，可识别 |

达到 5%、20%、50% 占据所需富集因子中位分别为 12×、58×、232×，在神经末梢旁分泌/慢解离累积的微环境中物理上合理，并非天文数字。

**这给出明确的可证伪命题：** 若后续实验证明 DRG 神经末梢不存在约 100× 量级的局部 ET-1 富集（或等效的慢解离动力学累积、GPCR spare-receptor 放大），则 EDN1→EDNRA 路径在循环层面不成立，应被剔除。框架不会因为 ET-1 是教科书疼痛通路就强行报阳性。

---

## 五、阴性对照与区分度

- CCL2→CCR2 因功能受体缺失，有效占据（按受体密度折减 1.4%）中位仅 0.004，与阳性路径分离度 d=2.22，P(EDN1 占据 > CCL2 占据)=1.000。
- 阳性路径 PSC vs normal 区分度 d=1.12，P=1.000。
- 说明框架能区分"配体上调但受体不表达"的伪路径，直接回应审稿人"共表达≠因果、统计富集脆弱"的批判。

---

## 六、局限（诚实披露）

1. DRG 为正常供体核测序，对低丰度 GPCR 灵敏度有限；CCR2/EGFR/IL1R1 的"不表达"结论受平台与状态限制，不能外推到炎症状态。
2. GSE71021 是大鼠视网膜神经节细胞，非人类 DRG，仅作机制存在性证据。
3. 局部富集因子目前是待校准假设，尚无直接测量。
4. 平衡 Langmuir 未完全刻画 ET-1 近不可逆结合的动力学，全量阶段需补动力学模型。

---

## 七、进入全量 WP13–WP19 的前置条件

1. **锚定 Kd**：ChEMBL activity 端点当前服务端故障（500），恢复后拉取 CHEMBL252 全量活性，核对 ET-1 肽直接 Kd；BindingDB 1889 条已落地可作交叉。
2. **锚定局部浓度/动力学**：优先 GSE298413（ET-B 受体抑制 scRNA，2026）、GSE239592（macitentan 人体用药），并检索 ET-1 剂量-反应原始数据。
3. 满足后再按相同三段式扩展到全部 WP13–WP19 路径，阴性对照机制保留为固定审计项。

---

## 引用

- IUPHAR/BPS Guide to PHARMACOLOGY, ETA receptor: https://www.guidetopharmacology.org/GRAC/ObjectDisplayForward?objectId=219
- Physiological Reviews, Regulation of BP and Salt Homeostasis by Endothelin: https://journals.physiology.org/doi/full/10.1152/physrev.00060.2009
- 人体血管 ETA/ETB 受体（Br J Clin Pharmacol）: https://pmc.ncbi.nlm.nih.gov/articles/instance/1510347/pdf/brjpharm00166-0018.pdf
- 克隆人内皮素受体（Williams 1993）: https://zero.sci-hub.st/1876/145d7be01cf106446707c1cbe72a/williams1993.pdf
- GSE71021: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71021
- ChEMBL target CHEMBL252: https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL252.json
