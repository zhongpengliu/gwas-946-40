# v4.8.0 高密度多位点分析

本版以 v4.7.0 的 `b242581` 为起点，独立开发。分析对象为水稻单环境或已汇总的定量性状，各列独立扫描。多环境 QEI 仍关闭。默认设置适用于已部署的崖州湾站点。相同面板更换表型，按 [README](../README.md) 提供新的 TSV 和批次名，逐阶段运行。新面板需单独质控并重建协变量和亲缘矩阵。

## 默认组合

| 分析 | 标记和证据 |
|---|---|
| GEMMA、EMMAX、EMMAX 加协变量、rMVP MLM | 全密度单标记，延用各模型原有质控与显著性标准 |
| rMVP FarmCPU | 全密度，多位点 |
| GAPIT BLINK | 高密度，使用 Kansas 主扫描的 P 值 |
| GAPIT MLMM | 高密度，最小 extBIC 模型中的标记还须通过面板 Bonferroni 门槛 |
| BLUPmrMLM | 原稀疏面板，原有拟合检查和 LOD 标准 |
| Fast3 | 默认关闭。另建批次加 `--fast3-qtn` 可额外启用，仍检查收敛、校准和回退状态 |

保留 Stage08 区间构建和分级、Stage09 配套统计量和 LD、Stage11 单倍型检验、Stage13 计划范围校正、Stage14 固定区间逐模型移除和现有并行方式。进入共识的模型与位点已经变化，区间、代表、等级、精细定位窗口、候选和校正分母都可能随之改变。跨版本核对时匹配性状、染色体、区间重叠和代表位点。旧版批次保持独立。

## 面板与分析

- 原始 VCF 建批时在 Stage01 从全密度 PLINK 文件生成高密度面板。复用固定面板时，Stage05 在本批 `output/Stage05_GAPIT_Panel/` 新建一次，公用参考面板保持只读。两条路径都以全密度基因型为源，未使用表型或显著位点筛选。关闭 BLINK 和 MLMM 时可跳过。
- 主机 PLINK 1.9 默认使用 `--indep-pairwise 100 50 0.3`、`--keep-allele-order` 和种子 2026，保留全部剪枝入选标记。核对 FAM 顺序、BIM 坐标与等位基因、BED 分型和实际计数。这里的 100 是标记个数。剪枝限制局部冗余，不能保证每个原始位点都有高 LD 代理。
- 两个 GAPIT 模型共享面板，按 FAM 对齐表型、协变量。以全体面板在各标记上的平均剂量填补缺失基因型，保留表型缺失位置，分析使用有观测材料。BLINK 采用外部主成分和 `PCA.total=0`。MLMM 使用相同主成分和按有测值材料同时截取行列的 Stage03 亲缘矩阵。
- 使用安装的 GAPIT 4.1.0。直接调用包内 `mlmm_cof` 传入上述矩阵，避免高层入口内部重算亲缘矩阵。Stage00 检查版本和函数签名。保留 `nbchunks=2`、`maxsteps=10`、`thresh=NULL`。从空模型开始，最多前向加入 9 个标记，随后反向剔除，按包内最小 extBIC 选模型。用逐步增删记录核对最终集合。最优空模型可产生零命中。
- 对每个模型使用本次实际标记数 M，默认门槛 `P < 0.05 / M`。MLMM 要求同时满足逐步模型入选和 P 值过线。这个筛选口径用于候选排序，未给出选择后推断的错误率保证。两个模型共享样本与面板，其一致性也不构成独立重复。
- 本版没有替换或修补 Fast3 的算法。启用时保留原有诊断和隔离。崖州湾的 BLUPmrMLM 借用名为 `Fast3VmrMLM` 的 Conda 环境。可通过批次配置、Stage05 日志和 Stage12 的 `Fast3_Evidence` 判断实际运行了哪些模型。

## 核对输出

1. 在 `qc_metrics.json` 中检查 `panel_hd_snps`、窗口、步长、r² 和种子。Stage05 每个性状的 `blink_audit.json` 与 `mlmm_audit.json` 写出实际分母、结果行数和命中列表。MLMM 的 `raw.*/steps.tsv`、`selected.tsv`、`mlmm.tsv` 分别保留搜索记录、最优模型入选和全板扫描。进入下游的是 `mlmm.sig.tsv`。
2. Stage12 汇总与 Stage15 表 S1 保留 `HD_SNPs`、`HD_Bonferroni`、`BLINK_N_Sig`、`MLMM_Best_Step`、`MLMM_Max_Forward` 和 `MLMM_Optimum_At_Limit`。前向搜索到第 9 步不说明数值迭代失败。若最优模型也含 9 个标记，应复核搜索范围限制。核对 `MLMM_N_Selected`、`MLMM_N_Passing_P` 和二者交集 `MLMM_N_Sig`。
3. 在 Stage14 的 `Omission_Tiers` 中查看逐一移除证据的影响。该列固定原区间和代表位点。默认 Fast3 已关闭，`Rebuilt_Status=NOT_INFORMATIVE` 不表示得到一次独立验证。
4. Stage15 支持只读导入完整 v4.7.0 批次，旧 BLINK 仍按旧稀疏分母解释，不推算旧批次没有的 MLMM 记录。

## 验收范围

在已准备的计算环境运行 `python3 -m unittest discover -s tests -v`。确认 Snakemake、R 和 PLINK 项没有因缺工具跳过。真实数据对照应保留各个批次，先核对样本和面板，再比较原始单位、标准差 1 和 10 下的完整标记列表、零 P 值、显著集合、效应换算、MLMM 入选与空模型遗传方差占比。报告最大数值差异。少量打乱对照仅用于发现明显异常。

不能把单次选型的标记数、运行资源、历史检出数当作新表型必然达到的结果。未部署 BLINK-C，未证明剪枝扫描与全密度多位点扫描等价。选型数据与实测范围单独记录在验收目录。
