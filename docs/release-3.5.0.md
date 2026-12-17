# 水稻 GWAS v3.5.0 升级与验收

本版重点修复 Stage 00–06 的输入、统计量和文件选择问题，并在 Stage 08 重新核验每条候选证据。表型、基因型和第三方程序均由运行环境提供。本版没有附带 40 性状重算结果。v3.4.0 的 QTL 数量和候选排名不能直接作为本版结果引用。

## 分级变化与输出含义

- 全群体的 N_Hom_Minor 和 Lead_F_MISS 继续保留。每个性状均按 FAM 顺序匹配表型，从最终 BED 读取未插补的基因型。N_Pheno 表示具有有效表型的样本数，N_Called_Pheno 表示同时具备有效分型的样本数，N_Hom_Minor_Pheno 表示两类纯合子人数中的较小值。MAF_Pheno 以有表型且有实际分型的二倍体为分母。软件内部插补或协变量筛选可能改变模型实际使用的样本数。
- 新增 `output/traits/<trait>/<tag>/Stage08_Consensus/Candidate_Hit_QC.tsv`。逐模型记录 P、统计量、信号判定、表型有效样本中的各基因型计数和分型缺失率。先查 Signal_QC，再查 GT_QC。它只覆盖送入 Stage 08 的记录，Stage 05 预先排除的低 LOD 条数另见模型审计文件。
- 两类纯合子均须达到 `consensus.qc_min_hom_minor`，默认各 3 份。低于门槛的位点不能支持其他主峰或扩大合格区间。孤立且原本达到 Bonferroni 或多位点条件的失败记录以单点 Tier 3 留档，嵌在合格区间内的失败记录见候选质控表。门槛是最小筛查条件，疑似个体驱动的峰仍应复核亚群分布和极端值。
- Fast3 与 BLUPmrMLM 要求有限 LOD，分别使用 `fast3.svmlod` 和 `blupmrllm.cri_lod`，本版均为 3，边界包含 3。仅报告 LOD 的合格结果可作为多位点证据。BLINK 使用实际降维面板标记数，FarmCPU 使用全面板阈值。Stage 08 再次验证坐标和统计条件。Tier 1 沿用 v3.4.0 的直接 LD 规则。多模型来自同一群体，不能作为独立验证。QEI 和 REMMAX 仅提供注释。
- 上述检验只用于筛查和排序。H²、P、PIP、单倍型对比、候选注释各自回答不同问题。Tier、命中已知基因和统计关联都不能单独确立因果关系。

## 上游与下游对照清单

| 阶段 | 变化和应检查的证据 |
|---|---|
| 00 | 每次控制任务保存独立环境快照。软件异常退出和正常帮助文本分开处理。核对执行程序版本、配置哈希、标签与 BPEA 模式。集群 profile 追踪日期、依赖、参数、代码及软件环境。 |
| 01 | VCF 仅保留 FILTER 为 PASS 或点号的记录。点号表示过滤状态未评估。查看 01.raw_subset/vcf_filter_counts.tsv。先过滤再生成分型统计，逐位点核对缺失和计数，检查 PASS 集合与最终 BIM。一律记录 MAX_PIHAT，默认 1.01 仍保留通过其他质控的种质。 |
| 02 | 对齐外部表型和遗传力表。拒绝重复 ID、空或恒定性状及越界 H²，保留数值精度。未重新检验原始环境的恒定偏移。检查 phenotype_audit.json 的 H2_status。 |
| 03 | PCA 图按完整特征值谱计算比例，模型仍默认使用 4 个 PC。PCA 与 ADMIXTURE 用 ld_core。只读取本轮列明的 K，LD 衰减每 kb 按位点对数加权。 |
| 04 | 兼容 EMMAX 三列和四列输出，缺 SE 时保留 NA。检查唯一 ID、坐标、等位基因及模型输出行数。GEMMA 以本轮日志核验实际检验数与表型人数。核对 Expected_M、Expected_Tested_M 和 N_Invalid。总览分列去重 SNP 数与模型命中次数，从完整扫描记录最小 P。 |
| 05 | 使用本轮专属原始结果目录，检查表名、字段、BIM 和样本对应关系。BLINK 和 BLUPmrMLM 用降维面板，FarmCPU 和 Fast3 用全面板。结果格式无法识别时检查本轮日志与软件版本。 |
| 06 | REMMAX 按有效表型裁剪，随机配对按首次抽取顺序保留。检验使用原始降维面板配对总数，未报告的 P 按 1 处理，BH 值按此假设解释。BPEA 失败会中止任务，零区间须有可解析的空结果。先合并有交集的 BPEA 区间再扩展种子。 |
| 09、11 | 单样本测序深度只认 FORMAT/DP。缺字段时保留可用的 GT 结果并标明深度不可用。默认启用深度筛查，已分型位置深度不全的样本归入 Depth_Missing，不能参与正式单倍型对比。完整纯合序列决定分组。 |
| 12–14 | 汇总表保留逐性状计数。论文表 S1 采用 Stage 02 留存值，外部元数据单列并标记差异。整合核对运行清单，生成补充表前用汇总和模型质控重验 Stage 14，避免读取条数相同的旧表。 |

## BLUP 适用范围

主流程 Stage 02 只导入外部整理结果。旧表缺少完整诊断时会标记 LEGACY_UNVERIFIED，已有拟合或重复观测问题标记 EXTERNAL_REVIEW。BLUP 遗传力缺失标记 MISSING_BLUP_H2。上述标签要求回查来源，不能当作稳定性检查通过。单环境性状使用 SINGLE_ENV_NA。外部遗传力可以来自样本过滤前的群体。

另行使用 `workflow/scripts/phenotype_curation/` 重新整理表型时，先把 `PHENOTYPE_CURATION_DIR` 设置到单独的整理目录，包含 raw/ 和 output/。多环境脚本默认要求至少 50% 的有观测材料跨环境重复，环境之间由至少 30 份共同材料且相关系数有限的有效连接构成连通网络。可通过 `BLUP_MIN_REPEAT_FRACTION` 和 `BLUP_MIN_PAIR_N` 调整。这是针对此项目选取的筛查默认值，应按试验设计事先确定。拟合失败、未收敛或奇异拟合需复核。检查 trait_environment_overlap.csv、trait_family_heritability.csv 及推荐清单。重新筛选后核心性状数量可能改变，需同步核验表型主表和配置中的目标性状。

QEI 默认关闭。启用时应在外部主表中提供同一性状的各环境列，在 `traits.qei_traits` 指定至少两个不同列，在 `traits.qei_target_trait` 指定唯一目标 GWAS 性状。脚本能检查列和目标，生物学上的对应关系需要试验记录支持。

## 离线检查

从项目根目录运行。完整测试使用 Python 3.10+、NumPy、SciPy、PyYAML、pandas、Matplotlib、openpyxl、Snakemake 8.18.2、PLINK 1.9、GEMMA 0.98.5、bcftools、R 及 lme4、data.table、ggplot2、gridExtra 等依赖。核对 skipped 计数，部分测试缺少外部工具时会跳过。

```bash
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

测试使用临时数据和隔离目录。包含两种 BPEA 模式的 40 性状 DAG 干跑和单性状规则执行。部分外部程序使用模拟结果或替代命令。测试不能替代崖州湾实际容器和生产文件的验证。

## 崖州湾升级顺序

1. 保留原项目、输出、原始数据及运行日志。将新版本解压到独立项目目录，配置 project_dir、output_dir、log_dir、benchmark_dir、tmpdir 及工具路径。Stage 13 使用项目根目录下的 output/。新标签只从 Stage 08 开始隔离，单改标签仍会共用 Stage 01–07。Stage 13 还需原有的已知基因工作簿和性状元数据，发布包不含这些数据。
2. 在新项目根目录检查配置并按实际 profile 干跑。查看上游任务清单，勿强制切换为仅按 mtime 重跑。先在隔离的小规模测试项目核对实际 Fast3、BLUPmrMLM、GAPIT、rMVP、GMAT 和可选 BPEA 文件格式。不要将单性状试运行结果与正式 40 性状运行混合。

```bash
mkdir -p log
bash env/check_env.sh config/config.yaml --use-bpea false
snakemake --profile profiles/cluster_generic -n --config use_bpea=false downstream_tag=v350_no_bpea -- all
```

3. 下面是无 BPEA 分支的提交示例。仅在核准干跑范围和空间后执行主流程，成功后再提交对应的 Stage 13。

```bash
sbatch slurm/submit_pipeline.sbatch all --config use_bpea=false downstream_tag=v350_no_bpea
```

```bash
sbatch slurm/submit_stage13.sbatch v350_no_bpea
```

4. 可选分支用 `--use-bpea true` 自检，干跑参数改为 `use_bpea=true downstream_tag=v350_with_bpea`，使用 `slurm/submit_pipeline_bpea.sbatch`。两种模式共用上游，避免同时启动控制任务。
5. 对照旧版时按性状、染色体、代表 SNP 与区间重叠核对，避免只按舍入后的 QTL_ID 匹配。优先检查出现或消失的 Tier 1、少数携带者驱动的信号、缺失深度和表型来源警告。若原始面板或表型变动，重建依赖它们的模型。仅调整报表时可以保留经核验的原始扫描。旧版模型摘要和交付清单不能冒充 v3.5.0 输出。
