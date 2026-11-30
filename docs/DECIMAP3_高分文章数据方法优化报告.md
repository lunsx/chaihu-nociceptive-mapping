# 高分文章新鲜数据与方法优化报告（替代 UKB 个体级）

日期：2026-11-30
触发：用户决策——UKB-PPP 只走公开数据、放弃个体级；GB 级数据集全下载；遇到问题优先查高分工作用的数据库与方法。
原则：只记录实际检索到的来源；区分"可直接借用"与"仅提供方法学/锚点"；不把推断写成事实。

---

## 1. 公开疼痛蛋白基因组：替代个体级的人群锚点

放弃个体级 NPX 后，人群因果环节改用已发表的公开统计量（MR 效应方向、共定位、多队列复制），不依赖任何受控访问。

| 研究 | 年份/出处 | 规模与方法 | 我们怎么用 |
|---|---|---|---|
| CWP 大型蛋白基因组 | Adv Sci 2025，DOI 10.1002/advs.202507691，PubMed 41025730 | 29,254 人、2,920 蛋白；256 截面相关；434 候选中 18 个 MR 因果，4 个新药靶 CA14/DPEP1/LGALS3/TNF；欧洲 meta 为主结局、两个 UKB 队列独立复制 | 循环蛋白-疼痛的因果方向锚点；多队列复制范式 |
| 多部位慢性疼痛全蛋白组 MR | Medicine 2026，DOI 10.1097/MD.0000000000048579，PubMed 42116291 | UKB-PPP 54,219 发现 + Finngen 复制；11 蛋白，ECM1/C8B/LRP11/BCHE 证据最强；含 druggability 与 phenome-wide MR | 跨数据集复制与可成药分级口径 |
| CWP 早期预印本 | medRxiv 2024 | CA14、leptin 经 MR+coloc 三角验证；sultiame 为 CA14 已上市配体 | 共定位与老药新用参考 |

**方法学要点（可借用）**：观察关联 → MR（多结局、多队列）→ 共定位 → druggability/phenome-wide MR 的固定顺序，以及"发现+独立复制"的双轨设计。我们的遗传证伪模块直接对齐这套口径。

---

## 2. 非配对跨组织对齐方法

| 方法 | 出处 | 特点 | 适配判断 |
|---|---|---|---|
| SCOT+ | Bioinformatics Advances 2026，DOI 10.1093/bioadv/vbaf314，GitHub scotplus/scotplus | PyTorch，无需任何对应；统一 SCOT/AGW，新增非平衡 UAGW | 非配对概率耦合主力，可 pip 安装 |
| GENOT | NeurIPS 2024 | 神经 OT + flow matching，支持非平衡、out-of-sample、任意代价 | 大规模可扩展对齐备选 |
| Labeled Gromov–Wasserstein | Ryu et al., AISTATS 2025 | 把扰动标签纳入 GW，跨模态预测扰动响应 | 与"占据→响应"预测最契合，值得评估 |

边界：这些方法给出概率耦合，不产生因果结论；不可对齐部分以质量损失显式表达。

---

## 3. 内皮素机制：新增支持与诚实边界

### 3.1 新增的分子可行性证据

- **ECE-2 是神经组织特异亚型**：De Gruyter 2013 综述明确 ECE-1 广泛表达，而 ECE-2 表达局限于神经组织。我们人 DRG 数据 ECE2 32% 核可测、H13 为 0.354，与此独立吻合，强化"神经本地具备 big ET-1 转化能力"。
- **ECE 双重定位**：同时存在于细胞膜与核周/内体，不同亚型（ECE-1a/b、ECE-2）靶向不同。
- **高分内皮-神经轴实证**：Adv Sci 2025 血管痛研究（DOI 10.1002/advs.202512375，PMC12622552）用内皮特异光遗传/化学遗传、ET-1 内皮条件敲除、BQ-123 阻断、钙成像与口服 bosentan 临床，证实内皮 ET-1→神经 ETAR 介导疼痛。
  - 实验锚点：40 nM ET-1 钙成像，血管痛神经元响应率 22.6%→42.3%；说明局部有效浓度在 nM 级，与"血浆 pM 经局部富集到 nM"一致。
  - **该研究 Data Availability 明确"Research data are not shared"，数据集借不到，只能作方法学与实验锚点引用。**

### 3.2 必须区分的两个 ECE 功能（避免论证混淆）

1. 细胞膜外 ECE：把循环 big ET-1 在 Trp21-Val22 切为成熟 ET-1（我们机制所需）；
2. 内体 ECE-1（pH 5.5）：JCI 2014 报道其调节 ETAR 内吞回收、延长 ERK1/2，是受体再循环的负调控。
两者不是同一场景，论文中分开表述，不互相替代证据。

### 3.3 诚实边界（仍缺的证据）

- 没有直接示踪证明"循环 big ET-1 到达 DRG 后被就地转化"。Johnström 2010 的 PET 直接实证转化器官是肺/肝，DRG 仍属"酶+受体共定位 + 高分文献"的强推断。
- 存在非 ECE 替代途径：肥大细胞 chymase（切 Tyr31-Gly32 成 ET-1(1-31)）+ neprilysin（切 Trp21-Val22）；ECE-1/ECE-2 双敲除胚胎 ET-1 仅降 33%，说明 ECE 非唯一来源。
- 最强高分证据（血管痛）是**局部**内皮-神经机制；big ET-1 由全身内皮产生，不能说肝特有，也不能把局部机制直接等同于跨器官长途。

---

## 4. 物理建模与可证伪框架

### 4.1 空间受体动力学（防止 well-mixed 高估）

- Cengiz & Lawley 2025（arXiv 2501.13837）：均质化膜受体，PDE+ODE 推导 Michaelis-Menten、竞争/非竞争抑制等四场景的稳态流入解析解，指出 naive well-mixed 在部分参数区间显著高估反应速率。
- 启示：我们的 Langmuir 占据应加空间校正，避免把均匀混合浓度直接当膜面有效浓度。

### 4.2 PBPK/QSP + 反应扩散范式

- PLOS Comp Biol 2025（DOI 10.1371/journal.pcbi.1013247）：19 室 PBPK 耦合对流-扩散-反应（CDR），显式处理组织间液压。
- CPT:PSP 2025（DOI 10.1002/psp4.70035）：突触间隙空间 QSP，受体密度、单/双分子反应、内吞一体化。
- 为我们"前体循环→局部转化→反应扩散→占据"的物理模块提供成熟方法学背书。

### 4.3 可证伪优先的决策架构（与 WP17 直接对应）

- IJPPR 2025"Counter-Screens Before Rankings: A Falsification-First Strategy"：先问候选能否存活于结构化证伪，而非先排名；counter-screen 作为顺序挑战；失败不必然拒绝，可能指向杂质/替代靶点/情境机制。
- F.O.R.W.A.R.D（CIRM）：以临床试验结果训练"virtual phase-zero"，210 试验/52 靶点验证。
- G2DR（arXiv 2603.20346）：genotype-first，明确"假设生成而非临床建议，所有输出需独立验证"，口径与我们一致。

---

## 5. 对全量方案的具体优化（映射到工作包）

| 工作包 | 优化动作 | 依据 |
|---|---|---|
| WP15 物理占据 | 增加膜受体空间校正，区分 well-mixed 与膜面浓度；把 ECE-2 神经特异、chymase/neprilysin 替代途径纳入参数与敏感性 | arXiv 2501.13837；De Gruyter 2013 |
| WP15 前体链 | big ET-1 转化保留为可证伪推断，ECE 与非 ECE 途径分别建模并给先验 | Frontiers 2026 综述 |
| WP17 证伪 | 采用 falsification-first 顺序挑战架构，失败区分"硬否决"与"待解释" | IJPPR 2025 |
| WP18 外部验证 | 对齐"发现+独立复制"双轨，引入 Finngen 式复制与方向一致率 | Adv Sci 2025、Medicine 2026 |
| 全局口径 | 坚持"假设生成、未被证伪"，不把局部机制等同跨器官长途，不声称肝特有 | G2DR、血管痛研究 |

---

## 6. 引用链接（均为实际检索）

- https://pmc.ncbi.nlm.nih.gov/articles/PMC12713070/pdf/ADVS-12-e07691.pdf
- https://pubmed.ncbi.nlm.nih.gov/42116291/
- https://www.medrxiv.org/content/medrxiv/early/2024/10/30/2024.10.29.24316353.full.pdf
- https://www.broadinstitute.org/publications/broad1377546
- https://papers.nips.cc/paper_files/paper/2024/file/bc46e29f91e676747c584ca181cb0ea1-Paper-Conference.pdf
- https://biologicalml.org/publication/ryu-2025-crossmodality/
- https://pmc.ncbi.nlm.nih.gov/articles/PMC12622552/
- https://www.degruyterbrill.com/document/doi/10.1515/bmc-2013-0004/html
- https://pmc.ncbi.nlm.nih.gov/articles/PMC6348026/
- https://www.frontiersin.org/journals/cellular-neuroscience/articles/10.3389/fncel.2026.1805529/full
- https://pmc.ncbi.nlm.nih.gov/articles/PMC4038561/
- https://pubmed.ncbi.nlm.nih.gov/40924015/
- https://arxiv.org/pdf/2501.13837
- https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013247
- https://www.ovid.com/journals/cpsp/fulltext/10.1002/psp4.70035
- https://eijppr.com/storage/files/article/dbb77217-3919-445d-9fa0-4dc7f7dde3bf-Ne0cqECi9PnBJRSk/yKvpQI1SVgBvWwA.pdf
- https://www.cirm.ca.gov/about-cirm/publications/f-o-r-w-r-d-data-driven-framework-network-based-target-prioritization-drug-discovery/
- https://arxiv.org/abs/2603.20346
