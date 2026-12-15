#!/usr/bin/env python3
"""Stage 12: Render 4-section Final_Integrated_GWAS_Report.md (Problem -> Method -> Boundaries -> Limitations)."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--manifest", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--top-genes", required=True)
    p.add_argument("--depth-audit", required=True)
    p.add_argument("--cond-lmm", required=True)
    p.add_argument("--hap-contrasts", required=True)
    p.add_argument("--trait", default="")
    p.add_argument("--out-md", required=True)
    args = p.parse_args()

    mf = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    qc = mf["qc_metrics"]
    ph = mf["phenotype_audit"]
    tiers = mf["qtl_tier_counts"]
    qtl_rows = list(csv.DictReader(open(args.master_qtl, newline="", encoding="utf-8"), delimiter="\t"))
    t12 = [r for r in qtl_rows if r.get("Evidence_Tier") in ("Tier 1", "Tier 2")]
    top_rows = list(csv.DictReader(open(args.top_genes, newline="", encoding="utf-8"), delimiter="\t"))

    md = []
    tr_lbl = args.trait or "Multi-Trait"
    md.append(f"# 水稻 946 份群体 GWAS 与多维候选基因整合报告 — {tr_lbl}（v3.3 SOP）\n\n")
    md.append("## 一、要解决的实际问题\n\n")
    md.append(f"- 本群体包含 `{qc['n_samples']}` 份锁定样本、`M = {qc['n_snps_M']:,}` 个 SNP（`--geno {qc['variant_max_missing_geno']}`、`MAF >= 0.05`、`O(HET) <= 0.20`、`N_Hom_Minor >= 3`、`F >= 0.20`；严格 Bonferroni `P < {qc['bonf_p']:.4e}`，有效独立标记参考 `M_eff = {qc['m_eff']:,}`、`P_eff < {qc['p_eff']:.4e}`）。\n")
    md.append("- 全量发现软件（`rMVP MLM/FarmCPU`, `GEMMA`, `EMMAX`, `Fast3VmrMLM`, `BPEA`）与共享 30k 位点软件（`BLINK`, `BLUPmrMLM`, `REMMAX`）因密度不同不可按单 SNP 坐标机械交集，且高连锁着丝粒区段与自交群体旁系同源假杂合峰极易误报独立信号。\n\n")

    md.append("## 二、预先规定的核心做法\n\n")
    md.append("1. **严格单向 DAG（Stage 00 → 12）**：先锁定 `Tier 1/2` 防伪共识区间，再针对达标区间精确开展 `SuSiE-inf`（严格半正定 Gram LD + 有界 MLE 均匀先验）、`SnpEff` 100% 注释、`LDBlockShow` 与防 OOM `RicePilaf`。\n")
    md.append("2. **三步共识归并与防伪审计**：主效种子 `±100 kb` → 重叠时与 `BPEA` 并集 → `≤ 200 kb` 合并；强连锁特例按配置归并；执行 `N_Hom_Minor < 3` 与全基因组锚点跨染色体 `r² >= 0.25` 防伪审计（预警留档 `Tier 3` 不删行）；对 `--geno 0.25` 下 `F_MISS > 0.10` 的主峰追加 `NOTE_MISS_10_25` 并执行非缺失样本完整病例复核。\n")
    md.append("3. **候选基因不加权四维点星 + 单倍型亚群验证**：按基因正负链取 `[上游 2 kb, 下游 1 kb]` 整合 `SuSiE-inf`、`MAGMA`、`SnpEff + Q+K MLM P < 0.01`、`RicePilaf`（`0–4 ★`），并在 `ADMIXTURE` 亚群内与 `Q+K` 模型下验证编码单倍型与原始未填补 VCF `Untyped` 状态的净效应。\n\n")

    md.append("## 三、核心结果与严格声称边界\n\n")
    md.append(f"- 表型混合模型广义遗传力 $H^2 = {(ph.get('heritability_by_trait', {}).get(args.trait) if args.trait else ph.get('heritability_H2', 'NA'))}$（已核查并预先处理恒定平移重复：`{ph.get('collapsed_shift_locs', [])}`）。\n")
    md.append(f"- 共识区间统计：**Tier 1 = `{tiers.get('Tier 1', 0)}`**、**Tier 2 = `{tiers.get('Tier 2', 0)}`**、**Tier 3（附表留档）= `{tiers.get('Tier 3', 0)}`**。\n")
    md.append("- **声称边界**：Stage 08 仅界定哪些共识区间进入正文汇报（不直接等同于独立因果基因个数）；Stage 09 条件 LMM 仅作遗传敏感性诊断；Stage 11 仅给出区间内候选基因跟进优先级（`0–4 ★`）与分层效应参考，不替代基因功能敲除/转基因因果证明；原始测序低覆盖/无分型样品一律表述为 `Untyped`，不武断定性为基因缺失突变。\n\n")

    if t12:
        md.append("### 正文 `Tier 1 / Tier 2` 共识区间摘要\n\n| QTL_ID | CHR | Start-End | Rep_SNP | Min_P | Miss_Note | CampA/B | Tier | Top Genes |\n|---|---:|---|---|---:|---|---|---|---|")
        for r in t12:
            md.append(f"\n| {r['QTL_ID']} | {r['CHR']} | {r['Start']}-{r['End']} | {r['Rep_SNP']} | {r['Min_P']} | {r['Miss_Audit_Note']} | {r['N_CampA']}/{r['N_CampB']} | {r['Evidence_Tier']} | {r.get('Top_Prioritized_Genes', '')} |")
        md.append("\n\n")
    else:
        md.append("_注：当前共有 `0` 个 `Tier 1 / Tier 2` 共识区间达标，详见 `Master_QTL_Consensus_with_Genes.tsv` 中保留的全部 `Tier 3` 探索区间。_\n\n")

    md.append("## 四、方法学局限与软件版本溯源\n\n")
    md.append("1. **统计模型局限**：`阵营 A` 4 款单点 LMM 数学原理相近，代表同一思路交叉稳健性而非 4 次独立实验；`BPEA` 基于单点 `P` 值划界，非独立发现；两海拔 `QEI` 受限于环境自由度、以及 `REMMAX` 30k `AA` 互作均仅作探索注释，不用于提升 `Tier`。\n")
    md.append("2. **基因/变异层面局限**：`Dim3` 依赖过滤后高频双等位 SNP（`MAF >= 0.05`），不覆盖罕见功能变异与结构/缺失变异（需结合 Stage 09 原始深度审计）；`SuSiE-inf` 使用基因型内部 LD（非外部参考面板）作用于中等样本量群体，宽着丝粒框内物理区间可能包含多个紧密连锁位点；`RicePilaf` 共表达与文献分数受研究热度先验偏倚影响。\n")
    md.append(f"3. **配置与版本溯源**：`config.yaml` SHA256 = `{mf['config_sha256'][:16]}...`，随机种子 = `{qc['random_seed']}`。\n")

    tmp = Path(args.out_md + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(md), encoding="utf-8")
    tmp.replace(args.out_md)
    print(f"[Stage12 report] wrote {args.out_md} (Tier1+2={len(t12)})")


if __name__ == "__main__":
    main()
