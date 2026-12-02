# Synapse 申请 UKB-PPP 血浆 pQTL 数据 · 零基础逐步指南（轮15）

- 日期：2026-12-02
- 适用：为 DECIMAP 3.0 P2-1 MR/共定位分析，申请 UK Biobank Pharma Proteomics Project（UKB-PPP）血浆蛋白 pQTL 摘要统计。
- 目标实体：Synapse `syn51364943`（UKB-PPP pQTL 摘要统计与蛋白/变异注释）。
- 数据用途：仅用于本研究的配体→受体→结局 MR 与共定位分析；受控数据不得外传、不得公开、不随投稿包入库。
- 依据：本指南步骤来自 Synapse 官方公开文档（账号注册、2FA、个人访问令牌、访问限制模型）。**`syn51364943` 项目页的具体审批材料、是否要求认证用户或机构/伦理承诺，未登录前无法确认；以项目页面实际显示的访问要求为准。**

## 0. 先搞清楚：这一步在解决什么问题

- MR（孟德尔随机化）需要三类摘要统计：配体侧血浆 pQTL（暴露）、受体侧 eQTL、结局侧 GWAS。
- 受体 eQTL（GTEx v10）已确认可免登录从 EBI Catalogue 取；结局 GWAS 另寻公开渠道。
- **配体血浆 pQTL 目前唯一靠谱的免费大库就是 UKB-PPP**，但托管在 Synapse 受控访问下：要先注册账号，再对该项目提交访问请求（或在线同意使用条款），获批后才能下载按蛋白分文件的摘要统计。
- 数据本身不收订阅费（CC BY）；门槛是注册 + 审批，不是付费墙。

## 1. 准备材料（动手前备齐）

| 材料 | 说明 | 备注 |
|---|---|---|
| 一个可收外部邮件的邮箱 | 建议机构/学校邮箱；个人邮箱也可注册 | 验证邮件可能进垃圾邮件，注意查收 |
| TOTP 两步验证器 | 手机：Google Authenticator / Microsoft Authenticator / Duo / Authy；无手机可用桌面端 Authenticator（浏览器扩展）或 Bitwarden/LastPass | Synapse **强制 2FA**，不支持短信验证码 |
| 个人信息 | 姓名、所属机构/单位（affiliation）、职称或身份（如学生/研究者）、城市/国家 | 进项目填申请表时要用 |
| ORCID（可选，推荐） | 若已有 ORCID，在账号里绑定；没有可先跳过 | 部分受控项目更认可有 ORCID 的研究者 |
| 机构背书（可能需要） | 若项目要求研究用途承诺/机构承诺，可能需导师或单位签字盖章 | 先看项目页要求，不预设一定需要 |

## 2. 第一步：注册 Synapse 账号

> 官方注册入口：`https://accounts.synapse.org/register1`

1. 浏览器打开上面的注册链接。
2. 按页面要求填写：邮箱、用户名（Synapse 内昵称）、密码。**密码不要复用其他网站的密码。**
3. 提交后 Synapse 向你填的邮箱发一封验证邮件；打开邮箱，点邮件里的确认链接完成验证。
   - 没收到：先查垃圾邮件/广告文件夹；确认邮箱能收外部邮件；回到注册页重发验证。
4. 邮箱验证通过后，**设置两步验证（2FA）**：
   1. 页面显示一个二维码；用 TOTP 验证器扫码。
   2. 验证器生成 6 位动态码，填回页面确认。
   3. 页面会生成一组**一次性备份码（backup codes）**，立刻复制保存到安全的地方（和验证器分开存）。备份码用于手机/验证器丢失后恢复账号。
5. 注册完成，登录 Synapse。

### 2.1 补全个人资料（建议在申请前完成）

1. 登录后，点左下角头像/字母图标 → **View Profile**（查看个人主页）→ **Edit Profile**（编辑资料）。
2. 补填：名、姓、所属机构、职称/身份、城市/国家；可写一句简短研究方向。
3. 若有 ORCID：进入 **Account Settings**（账号设置）→ **Trust & Credentials**（信任与凭证），按提示绑定 ORCID。

## 3. 第二步：进入 UKB-PPP 项目并发起访问请求

> 项目直达链接：`https://www.synapse.org/#!Synapse:syn51364943`

1. 在已登录的浏览器打开上面链接。
2. 页面打开后，先找以下任一类入口（**按钮文字以页面实际显示为准**）：
   - `Request Access` / `Request Approval` / `Request download access`（请求访问/下载权限）；
   - 或项目内的 **Files / Files in Project**（文件目录），点击文件时若弹出权限提示，按提示发起请求。
3. 进入访问要求页面后，先判断该项目属于哪一类（Synapse 官方访问限制模型）：

   **A. 条款同意型（Click-Wrap，自助）**
   - 页面要求在线阅读并勾选同意数据使用条款/承诺；
   - 勾选同意后通常**自动通过**，即可下载文件。

   **B. 受控审批型（Managed，待审批）**
   - 页面要求提交一份访问申请，填写研究用途、所属机构、数据使用承诺等；
   - 提交后进入待审批状态，须由 Synapse 访问合规团队（ACT）或数据管理员**批准后**才能下载；
   - 审批结果通过邮件通知，等待期间不要重复提交。

4. 如果项目页额外要求账号达到更高等级，按对应路径补做（见第 4 节）。

## 4. 可能被要求补做的账号等级

> 是否要求取决于项目访问配置；先注册普通账号，进项目页看到要求再补，不必提前做。

### 4.1 认证用户（Certified User）
- 部分受控项目要求下载者通过 Synapse **认证测验（certification quiz）**，题目内容来自 Synapse 官方文档，考察数据伦理、法律与技术使用规范。
- 路径：登录后在账号设置/个人资料相关入口找到认证测验入口，按指引答题；通过后账号标记为 certified。

### 4.2 验证用户（Validated User）
- 更严格的身份核验，通常包括：
  1. 账号资料完整（姓名、机构、城市/国家）；
  2. 绑定公开 ORCID（若要求）；
  3. 提交 **Synapse Pledge**（使用承诺）；
  4. 提交一份近一个月内的身份证明文件：签字负责人出具的身份证明信（抬头纸、不可自签）、或公证信、或专业执照复印件；**学生证/工作证照片一般不被接受**。
- 若项目要求这一级，按页面上传入口提交材料；需要机构/导师背书的部分，提前找导师或单位办理。

## 5. 第三步：等待审批期间

- 留意注册邮箱（含垃圾邮件），审批通过/被要求补材料都会发通知。
- 若被驳回或要求补充：按邮件里的具体要求逐项补齐后再提交；不要同一信息反复提交。
- 这一步的等待时长不由本地管线控制，可能是几天到数周；期间本地准备工作（受体 eQTL 备料、管线骨架）可照常推进。

## 6. 第四步：获批后把数据接到本地管线

### 6.1 数据落地位置（本机）

- 本地输入目录：`C:\dockwork\decimap\mr_inputs\pqtl\`
- 按配体基因符号命名文件（与候选映射表一致），例如 `CCL5.tsv.gz`、`APOE.tsv.gz`、`PDGFB.tsv.gz` 等。
- 候选配体清单（来自 `mr_coloc_candidate_plan.csv`）：CCL5、APOE、GDF2、TGFB1、PDGFB、TNFSF13B、TNFSF13、GAS6、PSAP、CXCL12、CXCL2。

### 6.2 方式 A：浏览器直接下载（文件少时简单）

1. 获批后进入项目 **Files** 目录，按蛋白测量（protein measurement）找到对应摘要统计文件。
2. 下载到 `C:\dockwork\decimap\mr_inputs\pqtl\`，按配体重命名。
3. 下载后把**文件列名（表头）**告诉我，我来对齐本地管线的输入 schema。

### 6.3 方式 B：程序化下载（文件多时推荐）

1. 安装 Synapse Python 客户端（本机 Python 3.13，经代理 + pypi 源）：
   ```powershell
   $env:HTTPS_PROXY='http://127.0.0.1:8902'
   python -m pip install -i https://pypi.org/simple/ synapseclient
   ```
2. 生成个人访问令牌（PAT，免每次输 2FA）：
   - **Account Settings** → **Personal Access Tokens** → **Manage Personal Access Tokens** → **Create New Token**。
   - 把生成的令牌存到环境变量或安全保管，**不要写进代码、不要提交进仓库**。
3. Python 登录与下载（示意，具体实体/文件路径以项目目录为准）：
   ```python
   import os, synapseclient
   syn = synapseclient.Synapse()
   syn.login(authToken=os.environ["SYNAPSE_PAT"])
   # 下载项目/目录到本地
   syn.get("syn51364943", downloadLocation=r"C:\dockwork\decimap\mr_inputs\pqtl")
   ```
4. 文件落位后通知我：目录、文件名、表头列名；我对接 `pipeline_local.py` 完成 IV 提取、harmonize、MR 估计与共定位。

## 7. 数据使用纪律

- 受控 pQTL 摘要统计**不得外传、不得公开到公开仓库或公开网盘**；大文件不纳入本 git 仓库，仓库只登记小表与元数据。
- 仅用于本研究 MR/coloc 分析；遵守 UKB-PPP 数据使用条款。
- 成文引用：Sun BB, Chiou J, Traylor M, et al. Plasma proteomic associations with genetics and health in the UK Biobank. *Nature* 622:329–338 (2023). DOI: 10.1038/s41586-023-06592-6；PMID 37794186。

## 8. 常见卡点速查

| 现象 | 处理 |
|---|---|
| 注册邮件收不到 | 查垃圾邮件；确认邮箱未拒收外部邮件；回注册页重发 |
| 验证器/手机丢了 | 用备份码登录；备份码也丢了，在 `https://accounts.synapse.org` 登录页选 `Lost access to your codes?` 走邮件重置 |
| 登录后项目页仍提示无权限/403 | 说明审批尚未通过或仍在 pending，等邮件通知；不要反复点请求 |
| 申请表要机构/伦理承诺 | 找导师或单位出具签字/盖章承诺；这部分无法用个人材料替代 |
| 要求身份证明文件 | 准备近一个月内的负责人签字证明信/公证信/专业执照；学生证工作证照片一般不接受 |
| 客户端登录报 2FA/token 错误 | 优先用 PAT 登录；检查令牌是否过期、是否复制完整 |

## 9. 待核与边界

- `syn51364943` 的访问类型（Click-Wrap 还是 Managed）、账号等级要求、是否需要 IRB/伦理材料：**以登录后项目页实际显示为准**；本指南未对这些做假设。
- 若 UKB-PPP 申请未获批准，备选配体 pQTL 渠道：deCODE 血浆 pQTL 表单（`https://download.decode.com/form/largescaleplasma-2023`）；Yang 2022 Genome Med 多组织 pQTL 数据位置待核（PMID 36510323）。
- 在取得获批数据并实际计算前，主表不回填任何"有遗传支持"的标注。

## 附：官方参考链接

- 注册账号：`https://accounts.synapse.org/register1`
- 账号管理（2FA、PAT、资料）：`https://docs.synapse.org/synapse-docs/managing-your-account`
- 账号等级（Registered / Certified / Validated）：`https://docs.synapse.org/synapse-docs/synapse-user-account-types.md`
- 程序化下载：`https://docs.synapse.org/synapse-docs/downloading-data-programmatically-from-a-portal`
- 项目实体：`https://www.synapse.org/#!Synapse:syn51364943`
