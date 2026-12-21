# Fast3 日志怎么读

本页对应 v4.7.0 默认的定量性状流程和 Fast3VmrMLM 3.0。运行入口见 [README](README.md)。同一面板换表型时，每列都要重新判断是否发生回退。

**先看这列性状的 `Fast3_Evidence`。** 在 Stage12 的 `AllTraits_Pipeline_Summary.*.tsv` 或 Stage15 补充表 S1 中找到它。

| 字段值 | 结果去向 |
|---|---|
| `ELIGIBLE` | 允许把达到 LOD 阈值的命中送入 Stage08 位点质控。是否组成区间、获得哪一级证据，还取决于质控和其他模型。 |
| `DIAGNOSTIC_ONLY` | 保留原始扫描和诊断命中。该列的 Fast3 正式命中数必须为 0，区间由其他模型决定。 |
| `DISABLED` | 该批关闭了这个模型。 |
| `NOT_RECORDED` | 旧记录没有这个字段。需要查看原批次日志，无法据此推断拟合状态。 |

## 改变计算单位会怎样

默认 full 模式在正式扫描后生成 `fast3_qtn/null_fit_scale_probe.tsv`。同一组材料的自动变换与中心化结果保持不变，固定亲缘矩阵和随机种子，比较原尺度、SD=10 和 SD=1 的 AI 空模型。这样可以区分单位变化与秩变换改变。原生对照写 `NOT_RUN_ORIGINAL`。

- `Decision` 取自正式空模型。`Original_Status` 是配对重算，单独报告，不覆盖原始判定。
- `Status` 只比较原尺度与 SD=10。`Path_Change` 检查三次求解状态是否一致。状态相同也要比较数值，不能据此保证单位不敏感。
- `Fraction_Delta` 是 SD=10 减原尺度的 G/(E+G)，两者都收敛时才报告。没有对照方差时保留 NA。两次返回零不能证明真实遗传方差为零。
- SCALE_SENSITIVE 不触发自动换尺度。HE 回退的命中继续隔离。诊断只能描述当前性状和测试的三个尺度。

## 日志中有三处容易混淆的上限

打开 `runs/<批次>/log/stage05/s05_fast3_qtn_<性状>.log`，按下列标记定位上下文。

| 出现位置 | 实际含义 | 如何判断 |
|---|---|---|
| `FAST3_PILOT_BEGIN` 与 `FAST3_PILOT_END` 之间 | 软件用一小批标记预估方差比，可能达到抽样上限，或遇到无法估计的分量。 | `Fast3_Pilot_Notes` 记录预估提示。默认 `full` 另行计算正式方差比。单凭预估提示不能判断正式初筛失败。 |
| `FAST3_FIXED_BLOCKS_BEGIN` 与 `FAST3_FULL_CALIBRATION` 之间 | 每个块按固定数量处理可估计标记，原生函数也会打印 `Iterations finished` 和变异系数。 | 这里的终止条件是处理完该块。程序检查返回长度、有限性与各块计数，再分组汇总。用 `calibration.tsv` 检查各类实际使用量。 |
| `FAST3_SCREEN` 之后的 `limit[1] in peak_value` | 原生选点函数触及第一个限制参数，影响哪些候选标记进入联合估计。 | 保留原生 `limit_Q = c(20000, 50)`。这里的 20,000 不等于最终选入数，也与方差比抽样上限无关。该消息保留在原始日志中。 |

原生选点参数、以碱基对为单位的筛选半径和联合估计的迭代参数是不同设置。固定初筛统计量，单独改变选点上限也可能改变联合估计和最终 LOD 名单。放宽上限有时增加命中，有时减少命中。不要根据期望的命中数调参。

## 空模型与 HE 回退

每列的 Fast3 目录在 `runs/<批次>/output/traits/<性状>/Stage05_MultiLocus_GWAS/fast3_qtn/`。

1. 查看 `fast3_qtn_audit.json` 的 `null_fit`、`fit_notes` 和 `pilot_notes`。在 `raw.*/null_fit.tsv` 逐轮比较更新前后方差、变化量和实际采用的方差。
2. `AI_CHECKED` 表示逐轮复核后满足原收敛判据。原生更新对数值尺度及内部容差敏感。第一轮遗传方差返回 0 时，不能据此推断性状没有遗传变异。
3. `HE_NATIVE` 或 `HE_AFTER_AI` 表示转用 HE 回归。软件用独立的 `HEseed` 有放回抽取 1,000 对材料。改变这批材料对可能改变遗传方差估计。全量标记校准处理的是另一处抽样，不能消除这种影响。
4. `HE_FALLBACK`、`H2_DEFAULTED` 或 `GAMMA_NONFINITE` 会把该列的 Fast3 命中隔离。检查 `fast3_qtn.sig.tsv` 只有表头，`fast3_qtn.withheld.tsv` 中的记录数等于 `Fast3_Withheld_LOD`，`Reason` 列说明原因。若没有命中，两表都可只有表头。

## 怎样复核一个区间

- 核对 `Fast3_Screen_Total = Fast3_Screen_Tested + Fast3_Screen_Filtered`。原始中间表保留全部面板行。默认扫描按原生规则过滤高缺失等无效记录，作图使用有效 P 值。第一个阈值用于初筛，最终命中按 LOD 判定。
- `GAMMA_CHR_SENSITIVE` 提醒某类方差比在去掉单条染色体的汇总贡献后变化超过设定范围。默认提示线是 5%，交叉项按分量尺度归一化。低于提示线仍可能改变临界标记及联合估计。这个检查只复算汇总量，不替换正式方案，也不在生产中额外扫描十二次。
- 对照 Stage08 的 `Master_QTL_Consensus.tsv` 与 `Fast3_Sensitivity.tsv`。先看同一染色体上的区间重叠，再比较代表标记、分级和质控。区间可能拆分或合并，直接按 QTL 名称匹配容易误判。若这列已是 `DIAGNOSTIC_ONLY`，移除 Fast3 前后输入相同，无法用结果一致证明模型稳定。
- 单一模型的 LOD 命中不能证明因果关系。优先复核移除该模型后仍受其他模型支持的区间，并结合 Stage09 可信集、Stage11 分型覆盖和 Stage13 的研究范围校正。入选名单、模型内部阈值与候选检验的多重校正应分别解读。

## 相关实现

[逐轮复核](workflow/scripts/stage05/fast3_null.R) · [全量校准](workflow/scripts/stage05/fast3_calibration.R) · [并行初筛与统一选点](workflow/scripts/stage05/fast3_scan.R) · [资格与审计](workflow/fast3.py) · [区间对照](workflow/scripts/stage08/sensitivity.py)

使用 `--fast3-calibration original` 的独立对照批次沿用原生预估和扫描路径。此时原生抽样直接参与计算，不能套用默认 `full` 对预估提示的解释。
