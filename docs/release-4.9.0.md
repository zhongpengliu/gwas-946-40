# v4.9.0 发布说明 — 全水稻多参考基因组与多群体通用版

`v4.9.0` 在 `v4.8.1` 基础上彻底移除残余的“打补丁式”兜底与单一参考基因组硬编码，面向**任意水稻参考基因组组装（日本晴 `MSU7` / `IRGSP-1.0 RAP-DB`、`MH63`、`ZS97`、`T2T-NIP` 等）**与**任意水稻自然群体/育种群体**提供原生通用支持，同时 100% 向后兼容 `v4.4.0–v4.8.1` 历史批次读取。

## 核心架构升级

### 1. 动态水稻参考基因组坐标、跨注释基因 ID 桥接与三维/四维证据模式
- **动态染色体几何坐标（`workflow/genome_meta.py`、`stage15/genome.py`）**：自动从 `input.ref_fasta`（优先读取 `.fai` 索引，无索引时流式扫描 FASTA）解析 `Chr1..Chr12` 真实长度并同步至全部绘图、峰值定位、自定义 `--loci` 与已知基因坐标校验模块，不再硬编码 `MSU7` 长度（彻底消除非 `MSU7` 水稻组装报 `Outside MSU7 coordinates` 的限制）。
- **跨注释基因 ID 统一与自动桥接**：`Stage 07 (MAGMA)`、`Stage 10/11 (SnpEff / 三角互证)`、`Stage 15` 及下游已知基因整合全面支持 `LOC_OsXXgYYYYY`（MSU7）、`OsXXgYYYYYYY`（RAP-DB）、`gene:...` 前缀及自定义组装基因 ID（如 `OsMH63_...`）；当启用 `RicePilaf` 时，自动加载 `RicePilaf` 内置 `msu_to_iric.pickle` 双向桥接 `MSU7 ↔ RAP-DB` 基因 ID；已知基因参考库同时支持 `MSUID` / `Gene_ID` 主键与 `RAPID` 别名互查。
- **`RicePilaf` 坐标系科学校验与原生三维通用模式（`--no-ricepilaf`）**：
  - 默认保持 `RicePilaf` 开启（**四维证据：`SuSiE + MAGMA + SnpEff + RicePilaf`，0–4 分**），适用于所有日本晴坐标系（`MSU7` 或 `IRGSP-1.0 / RAP-DB`）。
  - 在 `gwas.py init` 与 `Stage 00` 自动校验 `ref_fasta` 染色体长度是否匹配日本晴坐标系；当传入 `MH63`、`ZS97`、`T2T` 等非日本晴水稻参考基因组时，自动拒绝默认 `ricepilaf: true`（防止错位物理坐标误查日本晴功能基因组库）并提示使用 `--no-ricepilaf` 切换至**原生三维通用模式（`SuSiE + MAGMA + SnpEff`，0–3 分）**，全链路（Stage 00–15 及中英文 Methods）自动适配。

### 2. Stage 11 跨窗口几何主窗口归属（无 PIP 挑选偏倚）与全链路溯源
- 取代“跨重叠窗口按最高 PIP 择优”的启发式做法，改用**与 PIP 无关的纯几何内部分割边界净距规则（`primary_converged_window`）**：对跨越同一 QTL 多个精细定位子窗口的基因，确定性归属至距人工内部分割切口净距最大的单一收敛主窗口，从根源消除窗口边界截断主峰产生的假可信集干扰（如 `ZG_BLUP` `QTL_Chr1_38.11Mb` `w2/w3` 边界伪影）。
- 新增 `Cross_Window_PIP_Note`（`SINGLE_WINDOW` / `CONSISTENT` / `DISCORDANT_DIM1(...)`），并将 `Covering_Windows`、`Evidence_Window`、`SuSiE_Window_Status`、`Cross_Window_PIP_Note` 四列完整传递至 `Stage 13 Candidates.tsv` 与 `Stage 15 Table_S3_Candidates`。

### 3. 真正的育种方向安全（零“免责声明列”补丁）与 `--trait-meta` 拼写防呆
- `gwas.py init --trait-meta` 在初始化时严格核对本批所选性状是否全部存在于 `trait_meta.tsv` 中（立即拦截列名拼写错误，同时允许使用总表元数据初始化子集批次）。
- `Stage 15` 对未明确声明 `higher` 或 `lower` 育种方向（默认 `Direction=increasing`）的性状，仅在 `Allele_Scores_All.tsv` 与 `Pyramiding_5Fold_CV_Audit.tsv` 中保留数值升高方向的描述性计分，**不再向 `Top20_Accessions.tsv` 或 Excel `Table_S6_Top20` 输出任何未声明方向的“伪优异材料榜单”**，亦不计入 `Composite_Score`。

### 4. 通用样本元数据与多亚种/自定义亚群支持
- `samples.tsv` 同时兼容英文表头（`Taxa`, `Subspecies`, `Name`, `Code`）与中文表头（`Taxa`, `亚种`, `品种名`, `Z编号`），自动归一常见水稻亚种简写（`XI`/`Ind`/`籼`/`籼稻` → `Indica`，`GJ`/`Jap`/`粳`/`粳稻` → `Japonica`，`Aus`，`Aromatic` 等）。
- 表型分组检验、位点纯合子分层对比及亚群等位基因频率分化模块支持任意 2 组或多组自定义亚群标签（3 组及以上自动切换 Kruskal–Wallis 检验；非籼粳双亚群自动输出自描述 `Group_A` / `Group_B` 分化表），无亚种注释时平滑回退至 `ADMIXTURE` 群体结构分组。

### 5. 集群调度环境与断点续跑防篡改加固
- `gwas.py` 与 `slurm/stage.sbatch` 自动将站点 `runtime.host_python` 所在目录前置注入 `PATH` 并导出 `GWAS_PYTHON`，确保 `Snakemake` 调用 `profiles/cluster_generic/submit.py` 时绝不会落回缺少 `PyYAML` 的裸系统 `/usr/bin/python3`。
- 一旦 `Stage 12` 已生成封存 `env_versions` 的 `run_manifest.json`，禁止执行 `step <batch> 00 --resume` 覆盖 `Stage 00` 快照；对只读独立阶段 `Stage 15` 显式拒绝 `--resume` 并给出清晰提示。
