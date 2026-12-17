#!/usr/bin/env python3
"""Stage 12: Render 4-section Final_Integrated_GWAS_Report.md (Problem -> Method -> Boundaries -> Limitations)."""
from __future__ import annotations

from collections import Counter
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
    p.add_argument("--complete-case", required=True)
    p.add_argument("--cond-lmm", required=True)
    p.add_argument("--hap-contrasts", required=True)
    p.add_argument("--trait", default="")
    p.add_argument("--out-md", required=True)
    args = p.parse_args()

    mf = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    qc = mf["qc_metrics"]
    ph = mf["phenotype_audit"]
    tiers = mf["qtl_tier_counts"]
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        qtl_rows = list(csv.DictReader(fh, delimiter="\t"))
    t12 = [r for r in qtl_rows if r.get("Evidence_Tier") in ("Tier 1", "Tier 2")]
    changed = sum(r["Regional_Tier"] != r["Evidence_Tier"] for r in qtl_rows)

    def counts(path, column):
        with open(path, newline="", encoding="utf-8") as fh:
            statuses = Counter(r[column] for r in csv.DictReader(fh, delimiter="\t"))
        return ", ".join(f"{status}={n}" for status, n in sorted(statuses.items())) or "无记录"

    md = []
    tr_lbl = args.trait or "Multi-Trait"
    md.append(f"# 水稻 946 份群体 GWAS 与多维候选基因整合报告 — {tr_lbl}（v3.5.0）\n\n")
    md.append("## 一、要解决的实际问题\n\n")
    md.append(f"- 本群体包含 `{qc['n_samples']}` 份锁定样本、`M = {qc['n_snps_M']:,}` 个 SNP（`--geno {qc['variant_max_missing_geno']}`、`MAF >= 0.05`、`O(HET) <= 0.20`、`N_Hom_Minor >= 3`、`F >= 0.20`；严格 Bonferroni `P < {qc['bonf_p']:.4e}`，有效独立标记参考 `M_eff = {qc['m_eff']:,}`、`P_eff < {qc['p_eff']:.4e}`）。\n")
    md.append("- 全量发现软件（`rMVP MLM/FarmCPU`, `GEMMA`, `EMMAX`, `Fast3VmrMLM`, `BPEA`）与共享 30k 位点软件（`BLINK`, `BLUPmrMLM`, `REMMAX`）因密度不同不可按单 SNP 坐标机械交集，且高连锁着丝粒区段与自交群体旁系同源假杂合峰极易误报独立信号。\n\n")

    md.append("## 二、预先规定的核心做法\n\n")
    md.append("1. 先按物理距离合并区间。区域模型数用于描述，Tier 1 只计入与代表 SNP 相同或达到配置中直接 LD 阈值的模型主峰。各模型共享样本，不能视作独立重复。\n")
    md.append("2. 对 Tier 1/2 区间开展局部条件分析和精细定位，高缺失主峰用 GEMMA 在完整病例中复核。计分仅纳入明确收敛窗口的 PIP。\n")
    md.append("3. 结合 SuSiE、MAGMA、snpEff 和 RicePilaf 排序。完整常见纯合单倍型在检查可估计性后进行 Q+K 近似 F 检验，另列缺失敏感性分析。\n\n")

    md.append("## 三、核心结果与严格声称边界\n\n")
    info = ph.get("phenotype_qc_by_trait", {}).get(args.trait, {})
    status = info.get("H2_status", "LEGACY_UNVERIFIED")
    h2 = ph.get("heritability_by_trait", {}).get(args.trait)
    h2_str = str(h2) if isinstance(h2, (float, int)) and 0 <= h2 <= 1 else "NA"
    md.append(f"- 质控后有效表型样本数为 {info.get('n_valid', 'NA')}。上游提供的广义遗传力 H² 为 {h2_str}，"
              f"状态为 `{status}`。Stage 02 只对齐预处理表型，未重新估计遗传力或核查原始环境间恒定平移。\n")
    if status in ("LEGACY_UNVERIFIED", "EXTERNAL_REVIEW", "MISSING_BLUP_H2"):
        md.append("- 请核对上游环境重叠、拟合收敛及奇异性记录。现有信息不足以确认跨环境稳定性。\n")
    md.append(f"- 共识区间统计：**Tier 1 = `{tiers.get('Tier 1', 0)}`**、**Tier 2 = `{tiers.get('Tier 2', 0)}`**、**Tier 3（附表留档）= `{tiers.get('Tier 3', 0)}`**。\n")
    md.append(f"- 相对区域规则变级 {changed} 个。完整病例复核状态为 {counts(args.complete_case, 'CompleteCase_Status')}。\n")
    md.append(f"- 条件模型状态为 {counts(args.cond_lmm, 'Status')}。单倍型检验状态为 {counts(args.hap_contrasts, 'Hap_Test_Status')}。失败或不可估计的检验不可用作阴性证据。\n")
    md.append("- **声称边界**：Stage 08 仅界定哪些共识区间进入正文汇报（不直接等同于独立因果基因个数）；Stage 09 条件 LMM 仅作遗传敏感性诊断；Stage 11 仅给出区间内候选基因跟进优先级（`0–4 ★`）与分层效应参考，不替代基因功能敲除/转基因因果证明；低覆盖或过量缺失归为 `Untyped`。启用深度阈值时，已分型位置深度不完整归为 `Depth_Missing`。两者均不能证明基因缺失。\n\n")

    if t12:
        md.append("### 正文 `Tier 1 / Tier 2` 共识区间摘要\n\n| QTL_ID | CHR | Start-End | Rep_SNP | Min_P | 有表型人数 | 有表型且分型人数 | 较少纯合子人数 | Miss_Note | Regional CampA/B | Tier | Top Genes |\n|---|---:|---|---|---:|---:|---:|---:|---|---|---|---|")
        for r in t12:
            md.append(f"\n| {r['QTL_ID']} | {r['CHR']} | {r['Start']}-{r['End']} | {r['Rep_SNP']} | {r['Min_P']} | {r['N_Pheno']} | {r['N_Called_Pheno']} | {r['N_Hom_Minor_Pheno']} | {r['Miss_Audit_Note']} | {r['N_CampA']}/{r['N_CampB']} | {r['Evidence_Tier']} | {r.get('Top_Prioritized_Genes', '')} |")
        md.append("\n\n")
    else:
        md.append("_注：当前共有 `0` 个 `Tier 1 / Tier 2` 共识区间达标，详见 `Master_QTL_Consensus_with_Genes.tsv` 中保留的全部 `Tier 3` 探索区间。_\n\n")

    md.append("## 四、方法学局限与软件版本溯源\n\n")
    md.append("1. **统计模型局限**：`阵营 A` 4 款单点 LMM 数学原理相近，代表同一思路交叉稳健性而非 4 次独立实验；`BPEA` 基于单点 `P` 值划界，非独立发现；可选 QEI 和 REMMAX 互作仅作探索注释，不参与分级。\n")
    md.append("2. **基因/变异层面局限**：`Dim3` 依赖过滤后高频双等位 SNP（`MAF >= 0.05`），不覆盖罕见功能变异与结构/缺失变异（需结合 Stage 09 原始深度审计）；`SuSiE-inf` 使用基因型内部 LD（非外部参考面板）作用于中等样本量群体，宽着丝粒框内物理区间可能包含多个紧密连锁位点；`RicePilaf` 共表达与文献分数受研究热度先验偏倚影响。\n")
    md.append(f"3. **配置与版本溯源**：`config.yaml` SHA256 = `{mf['config_sha256'][:16]}...`，随机种子 = `{qc['random_seed']}`。\n")

    tmp = Path(args.out_md + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(md), encoding="utf-8")
    tmp.replace(args.out_md)
    print(f"[Stage12 report] wrote {args.out_md} (Tier1+2={len(t12)})")


if __name__ == "__main__":
    main()
