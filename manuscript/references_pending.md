# WP27 待核实文献清单（未写入 references.bib）

下列条目来自前期方案调研。按"杜绝幽灵文献"原则，在核实前不进入正式文献库。
- 已逐条联网核实的条目：见 `docs/DECIMAP3_pending文献核验台账_轮10_20261202.md`（含完整著录、PMID/DOI/PMCID 与更正点）。轮13 已将主稿有对应主张的 A 组 12 条补锚点并转入 `references.bib`；主稿暂无主张的 B 组 6 条（RO、器官芯片）保留在本清单，待下一篇功能验证路线成文后再入库。
- 仍待核项见文末。

## 本轮已核实并转入 references.bib（2026-12-01）
- Cabello-Aguilar S, et al. SingleCellSignalR. Nucleic Acids Res. 2020;48(10):e55. DOI 10.1093/nar/gkaa183; PMID 32196115.
- Chen M, Dahl A. CTMM. Nat Commun. 2024;15(1):5229. DOI 10.1038/s41467-024-49242-9; PMID 38898015.
- Junttila S, Smolander J, Elo LL. Benchmarking multi-subject scRNA-seq DS methods. Brief Bioinform. 2022;23(5):bbac286. DOI 10.1093/bib/bbac286; PMID 35880426.
- Renooij S. Same-Decision Probability. PGM 2018, PMLR 72:368–379.

## 已核实、已补锚点并转入 references.bib（2026-12-02 轮13，A 组）

下列 12 条已在主稿对应主张处补锚点、经 PubMed 复核 DOI/PMID/PMCID 可解析，并已转入 `references.bib`；正文锚点 ↔ bib 条目 35↔35 双向闭合。

### CCC 工具/综述
- Cesaro G, Nagai JS, Gnoato N, et al. Advances and challenges in cell-cell communication inference: a comprehensive review of tools, resources, and future directions. Brief Bioinform. 2025;26(3):bbaf280. PMID 40536815; DOI 10.1093/bib/bbaf280; PMCID PMC12204611.（锚点 `cesaro2025review`，引言）

### 游离/活性浓度与结合平衡
- Bowers WF, Fulton S, Thompson J. Ultrafiltration vs equilibrium dialysis for determination of free fraction. Clin Pharmacokinet. 1984;9 Suppl 1:49–60. PMID 6705427; DOI 10.2165/00003088-198400091-00007.（锚点 `bowers1984free`，2.4 游离/活性浓度）
- Davda JP, Hansen RJ. Properties of a general PK/PD model of antibody-ligand interactions for therapeutic antibodies that bind to soluble endogenous targets. mAbs. 2010;2(5):576–88. PMID 20676036; DOI 10.4161/mabs.2.5.12833; PMCID PMC2958579.（锚点 `davda2010pkmr`）
- Veldhuis JD, Faunt LM, Johnson ML. Analysis of nonequilibrium dynamics of bound, free, and total plasma ligand concentrations over time following nonlinear secretory inputs. Methods Enzymol. 1994;240:349–77. PMID 7823838; DOI 10.1016/s0076-6879(94)40055-5.（锚点 `veldhuis1994noneq`）

### 活性 TGF-β 与生物测定
- Khan SA, Joyce J, Tsuda T. Quantification of active and total transforming growth factor-β levels in serum and solid organ tissues by bioassay. BMC Res Notes. 2012;5:636. PMID 23151377; DOI 10.1186/1756-0500-5-636; PMCID PMC3556312.（锚点 `khan2012tgfbioassay`，2.4 latent TGF-β 活性带）
- Mancini D, Monteagudo J, Suárez-Fariñas M, et al. New methodologies to accurately assess circulating active transforming growth factor-β1 levels. Transl Res. 2018;192:15–29. PMID 29175264; DOI 10.1016/j.trsl.2017.10.006; PMCID PMC5811316.（锚点 `mancini2018activetgfb`）
- Grainger DJ, Kemp PR, Metcalfe JC, et al. The serum concentration of active transforming growth factor-beta is severely depressed in advanced atherosclerosis. Nat Med. 1995;1(1):74–9. PMID 7584958; DOI 10.1038/nm0195-74.（锚点 `grainger1995activetgfb`；关联 CommentIn PMID 7584946，不影响主条目）

### 因果锚定（MR 与共定位；方法学背景，本研究未执行 MR/共定位估计）
- Zheng J, Haberland V, Baird D, et al. Phenome-wide Mendelian randomization mapping the influence of the plasma proteome on complex diseases. Nat Genet. 2020;52(10):1122–1131. PMID 32895551; DOI 10.1038/s41588-020-0682-6; PMCID PMC7610464.（锚点 `zheng2020phenome`，2.1 遗传锚定段）
- Schmidt AF, Finan C, Gordillo-Marañón M, et al. Genetic drug target validation using Mendelian randomisation. Nat Commun. 2020;11(1):3255. PMID 32591531; DOI 10.1038/s41467-020-16969-0; PMCID PMC7320010.（锚点 `schmidt2020mr`）
- Storm CS, Kia DA, Almramhi MM, et al. Finding genetically-supported drug targets for Parkinson's disease using Mendelian randomization of the druggable genome. Nat Commun. 2021;12(1):7342. PMID 34930919; DOI 10.1038/s41467-021-26280-1; PMCID PMC8688480.（锚点 `storm2021druggable`）
- Yang C, Fagan AM, Perrin RJ, et al. Mendelian randomization and genetic colocalization infer the effects of the multi-tissue proteome on 211 complex disease-related phenotypes. Genome Med. 2022;14(1):140. PMID 36510323; DOI 10.1186/s13073-022-01140-9; PMCID PMC9746220.（锚点 `yang2022coloc`）
- Zhao JH, Stacey D, Eriksson N, et al. Genetics of circulating inflammatory proteins identifies drivers of immune-mediated disease risk and therapeutic targets. Nat Immunol. 2023;24(9):1540–1551. PMID 37563310; DOI 10.1038/s41590-023-01588-w; PMCID PMC10457199.（锚点 `zhao2023inflammatory`；关联 Erratum PMID 37679551）

## 已核实、主稿暂无对应主张，保留 pending（B 组，归属下一篇 C 类规划）

主稿为纯计算框架，未做流式受体占据实验，也未搭建器官芯片；下列条目在本篇不设锚点、不转入 bib，留待下一篇功能验证路线成文时按台账著录入库。

### 受体占据湿实验（归属 C1：流式 RO）
- Hilt E, Sun YS, McCloskey TW, et al. Best practices for optimization and validation of flow cytometry-based receptor occupancy assays. Cytometry B Clin Cytom. 2021;100(1):63–71. PMID 33259706; DOI 10.1002/cyto.b.21970.
- Moulard M, Ozoux ML. How validated receptor occupancy flow cytometry assays can impact decisions and support drug development. Cytometry B Clin Cytom. 2016;90(2):150–8. PMID 26332593; DOI 10.1002/cyto.b.21320.
- Audia A, Bannish G, Bunting R, Riveley C. Flow cytometry and receptor occupancy in immune-oncology. Expert Opin Biol Ther. 2022;22(1):87–94. PMID 34139906; DOI 10.1080/14712598.2021.1944098.

### 器官芯片 / 类器官（归属 C3：血管化芯片体系）
- Skardal A, Murphy SV, Devarasetty M, et al. Multi-tissue interactions in an integrated three-tissue organ-on-a-chip platform. Sci Rep. 2017;7(1):8837. PMID 28821762; DOI 10.1038/s41598-017-08879-x; PMCID PMC5562747.
- Quintard C, Tubbs E, Jonsson G, et al. A microfluidic platform integrating functional vascularized organoids-on-chip. Nat Commun. 2024;15(1):1452. PMID 38365780; DOI 10.1038/s41467-024-45710-4; PMCID PMC10873332.（文章号 1452，原记 1451）
- Ingber DE. Reverse Engineering Human Pathophysiology with Organs-on-Chips. Cell. 2016;164(6):1105–1109. PMID 26967278; DOI 10.1016/j.cell.2016.02.049.

## 数据库/工具资源版本核对状态（2026-12-02）
- IUPHAR/BPS Guide to Pharmacology：已核，data file 版本 2026.3.1（published 2026-10-12），见补充材料 S1a 表。
- PPB-Affinity：已核，GitHub `Huatsing-Lau/PPB-Affinity-DataPrepWorkflow` main @ commit f1a1698ba8（2024-08-22），本地 12,062 条 KD，缓存于 2026-11 分析期。
- Human Protein Atlas (HPA) Blood Atlas：访问/缓存于 2026-11 分析期；本地缓存未单独记录 release 版本，定稿前如需精确归档版本需回查 HPA 发布记录（正文已引 Uhlén 2015 / 2019 综述性条目）。

## 待作者本人核实
- ~~主稿引言 "NicheVar"~~ **已闭环（2026-12-02，作者确认）**：该工具即为 NicheNet；引言已改挂现有锚点 `browaeys2020nichenet`。检索备查：未发现名为 NicheVar 的 CCC 工具，`nichevar` 仅为 R 包 indicspecies 的生态位宽度方差函数。
- 通讯作者邮箱 gaotianhui@qlmu.edu.cn、高天慧 ORCID：需向本人核实，正式投稿前不留占位。Fengkai Liu ORCID 0009-0008-8294-6292 已登记于稿。
- 基金号 82505032（国自然青年）已回填主稿 Funding 段；其与本研究的资助归属需通讯作者投稿前最终确认。
- 3.0 冻结快照的 Zenodo DOI 尚未发布，稿中未预分配；旧 badge（10.5281/zenodo.24283745）对应 v2.1.1 方剂版本，仅作历史归档标识。
