# 数据 Manifest（大文件，不入 Git）

大文件按 .gitignore 排除（*.h5ad *.tar *.gz *.rds *.h5）。本文件登记来源、下载方式与校验，保证可独立重新获取。

## 本地核心数据

| 文件 | 说明 | 来源 |
|---|---|---|
| psc_canonical.h5ad | 人肝 PSC，89,637×32,596，27 cell_type，16 donor | 前置项目数据，原始来源见前置数据可得性台账 |
| human_drg.h5ad | 人 DRG，1,837×31,654，15 cluster，6 donor | 前置项目数据 |

## 外部独立数据集（GEO，公开可下载）

GEO FTP 基址：`https://ftp.ncbi.nlm.nih.gov/geo/series/<GSEnnn>/<GSE>/suppl/`

| GSE | 目录 | 文件 | 大小 |
|---|---|---|---|
| GSE291435 | GSE291nnn | GSE291435_TH_WT_2-3mo_sc_sn_sciatic_processed.rds | 5.40 GB |
| GSE291435 | GSE291nnn | GSE291435_TH_WT_2-3mo_sc_CD45+_sciatic_processed.rds | 686 MB |
| GSE239592 | GSE239nnn | GSE239592_UPMC_scRNA_integrated_combined_reSCT.rds.gz | 2.19 GB |
| GSE221834 | GSE221nnn | GSE221834_RAW.tar | 0.3 MB |
| GSE139103 | GSE139nnn | GSE139103_RAW.tar | 37.5 MB |
| GSE242488 | GSE242nnn | GSE242488_gene_count.txt.gz | 2.6 MB |
| GSE242488 | GSE242nnn | GSE242488_gene_fpkm.txt.gz | 4.9 MB |
| GSE296776 | GSE296nnn | GSE296776_Human_drg_Normalized_count.txt.gz | 1.4 MB |
| GSE307973 | GSE307nnn | GSE307973_Processed_count_data.txt.gz | 1.3 MB |

## WP26 配对亲和力原始数据（策展结果入 Git，原始文件本地留存）

| 文件 | 说明 | 来源 |
|---|---|---|
| interactions.csv | IUPHAR/GtoPdb 相互作用（约 7.4 MB，读取须 skiprows=1） | https://www.guidetopharmacology.org/DATA/interactions.csv |
| GtP_to_UniProt_mapping.csv | IUPHAR 到 UniProt 映射 | https://www.guidetopharmacology.org/DATA/GtP_to_UniProt_mapping.csv |
| endogenous_ligand_pairings_all.csv | 内源配体配对 | https://www.guidetopharmacology.org/DATA/endogenous_ligand_pairings_all.csv |
| PPB-Affinity.xlsx | 整合 PPI 亲和力（12062 条带 KD，1.38 MB） | GitHub `main` @ commit f1a1698ba8（2024-08-22）：https://raw.githubusercontent.com/Huatsing-Lau/PPB-Affinity-DataPrepWorkflow/main/processed_data/PPB-Affinity.xlsx ；本地缓存于 2026-11 分析期 |

IUPHAR 下载页 https://www.guidetopharmacology.org/download.jsp（文件版本 2026.3.1，published 2026-10-12）。复合物最小映射原则见 https://www.guidetopharmacology.org/faq.jsp。MPAD 完整数据需填表单、download.jsp 链接已死，本轮未取得。

### WP26 round2 定向文献 Kd（无新增大文件）

`pair_affinity_round2.csv` 的 17 条 Kd 来自逐篇公开文献（JBC 2015、Atagi 2013、BLI 2021、Goto 2026、Nat Commun、PMC3431715、Hafizi 2006、PNAS 2017、MDPI 2020 等），具体出处、assay 与 Kd 区间逐行登记在该 CSV 的 sources/assay/caveat 列。ANXA1-FPR3 无 FPR3 特异 Kd、CCL28-CCR10 仅有功能实验无绝对 Kd，均不填值。

## 下载方式

- 小文件可直接 curl（经代理加 `--proxy`，Windows 证书问题加 `--ssl-no-revoke`）。
- GB 级文件用仓库根目录 chunk_download.ps1：显式 Range 逐片 8MB、独立重试、断点续传、合并后清理分片。
- 合并后必须核对字节数与服务器期望一致（见各下载日志 "匹配=True"）。
- rds.gz 解压后用 R + Seurat 读取；10x tar 解压后用 scipy.io.mmread。

## 已验证不可用路径（避免重复尝试）

- S3 匿名访问 AccessDenied；Synapse 直连 403 须代理；OpenGWAS 免认证 401。
- curl `-C -` 经代理会截断死循环，改用 chunk_download。
