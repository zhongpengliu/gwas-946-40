# v4.8.1 通用稳定性与审计修复说明

本版在 v4.8.0（提交 `3264fca`）基础上独立开发，保持全部核心 GWAS 模型、Stage08 局部信号拆分与 Tier 1 分级公式、以及 Stage09 配套 SuSiE-inf 求解算法不变，重点修复全量 40 性状复核中发现的下游逻辑缺陷、统计口径呈现问题及跨站点通用部署障碍。

## 核心改动

### 1. Stage11 跨窗口证据归属一致化（`workflow/scripts/stage11/gene_triangulation.py`）
- 同一 QTL 内落入多个重叠精细定位窗口的基因不再被后一个窗口静默覆盖 `Window`。
- 保持 `(QTL_ID, Gene_ID)` 唯一一行（避免重复计入 Stage11/13 单倍型检验分母），新增三列：`Covering_Windows`（全部覆盖窗口）、`Evidence_Window`（实际贡献最大收敛 `Max_PIP`/`In_CS` 的单一窗口）、`SuSiE_Window_Status`（`ALL_CONVERGED` / `PARTIAL_UNCONVERGED` / `NOT_CONVERGED` / `NO_SNPS`）。
- `Window` 始终与 `Evidence_Window` 一致，不再出现“显示未收敛窗口却标 `SuSiE_Converged=Yes`”的误导。

### 2. REMMAX 互作口径严格化与 Hub 膨胀自动诊断（Stage 06 / 08 / 12 / 15）
- `remmax_audit.json` 分开记录 `n_approx_screened_pairs`（原始 `raw/epiAA` 近似初筛对数）与 `n_exact_lt_pcut_pairs`（精确检验过线对数，保留 `n_prefiltered_pairs` 兼容字段），Stage12 报告不再把精确检验后行数误称为“原始筛选”。
- `Stage08` 中 `REMMAX_Epi_Hit` 改为**仅由全集 Bonferroni 显著（`SIG_BONF == "Yes"`）触发**；`SIG_BH_FDR` 单独拆出探索列 `REMMAX_BH_Exploratory`，`REMMAX_QTL_Epistasis_Pairs.tsv` 仅保留严格 Bonferroni 互作对。
- 自动计算 BH 命中对中的单 SNP 最大占比（`top_hub_snp_share`），在 `n_sig_bh_fdr >= 20` 且单 SNP 占比 `>= 20%` 时触发 `hub_inflation_warning`（`WARN_HUB_INFLATION`），自动识别主效位点泄漏与极强非独立性导致的 BH 膨胀。

### 3. 同染色体长距离高 LD 自动分簇（Stage 08 / 12）
- 保留原有物理区间不强行合并，在 `Master_QTL_Consensus.tsv` 新增 `SameChr_LD_Cluster` 与 `SameChr_LD_Cluster_Size`（同染色体两两代表位点 $r^2 \ge 0.60$ 的连通分量编号与簇大小）。
- `AllTraits_Pipeline_Summary` 新增 `Unique_LD_Clusters` 与 `Tier12_LD_Clusters`，方便区分“物理区间总数”与“去重后 LD 独立簇数”。

### 4. Stage15 方向安全机制与 `init --trait-meta`
- `gwas.py init` 支持可选 `--trait-meta trait_meta.tsv`（初始化时校验并冻结到 `runs/<batch>/input/trait_meta.tsv`，Stage15 自动读取）。
- 未声明方向（`higher`/`lower`）的性状保留单性状描述性评分与 `Direction_Declared=No` 标识，但**自动从跨性状 `Composite_Score` 综合排名中排除**，防止病斑长度等“越低越好”的性状在未声明方向时误导综合优异材料排序。
- `panel_defaults()` 支持 `panel` 及 `panel_*` 命名目录自动挂载同级 `annotation/samples.tsv` 与 `annotation/known_genes.tsv`。
- Stage15 新增只读共享锁（`LOCK_SH`）与 `--site` 参数，读取 `--source-run` 历史批次（兼容 v4.4.0–v4.8.0）时可显式通过本地可信站点配置指定 `plot_python`，绝不执行外部归档声明的解释器。

### 5. 跨站点通用性、可恢复续跑与诊断透明化
- **去硬编码**：`config/config.yaml` 移除旧站点私有路径，统一通过 `--site` 或环境变量 `GWAS_SITE` 传入站点配置；`.gitignore` 忽略 `/config/site.*.yaml`。
- **Slurm 入口自举**：`slurm/stage.sbatch` 按 `GWAS_PYTHON` → `runs/<batch>/config/config.yaml` 中冻结的 `runtime.host_python` → `PATH python3` 顺序解析解释器；`gwas.py` 在导入注解模块前即校验 Python `>= 3.10`。
- **安全 `--dry-run` 与 `--resume`**：`--dry-run` 不再被部分残留目录阻断；新增显式 `--resume` 开关支持对中断阶段执行 Snakemake `--rerun-incomplete`（或重跑 Stage00），默认不传 `--resume` 仍严格保护已完成输出。
- **Stage00 真检**：校验 `host_python >= 3.10` 及核心科学计算包；在集群模式下探测 `sbatch --version`（`--local` 模式下跳过）。
- **SuSiE 诊断字段**：`susie_summary.json` 将 `maxiter_used` 修正为真实迭代轮数（原上限保留为 `maxiter_limit`），并新增 `tausq_at_lower_bound`（$\tau^2 \le 10^{-11}$）标记。
- **Stage04 告警传播**：`AllTraits_Pipeline_Summary` 与 Stage15 manifest 明确展示 `WARN_COUNT(invalid=...)` 与 `WARN_LAMBDA(lambda=...)`。

## 验收与测试

使用完整站点 Python 环境（含 `openpyxl` 与 `pysam`）并将 `plink`、`snakemake`、`Rscript` 加入 `PATH` 后执行：

```bash
/path/to/plot-env/bin/python3 -m unittest discover -s tests -v
```

新增 `tests/test_v481_fixes.py`，覆盖上述全部修复逻辑，并在检测到本机 `GAPIT 4.1.0` 与 `plink` 时执行真实的 `run_blink.R` + `run_mlmm.R` 集成测试。
