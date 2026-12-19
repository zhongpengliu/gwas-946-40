#!/usr/bin/env python3
"""Stage 12: Render 4-section Final_Integrated_GWAS_Report.md (Problem -> Method -> Boundaries -> Limitations)."""
from __future__ import annotations

from collections import Counter
import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.fast3 import NOTICES


def fit_summary(manifest):
    """Report variance fit decisions even when the QTL table is empty."""
    messages = []
    labels = {"CONVERGED": "已收敛", "NOT_CONVERGED": "未收敛",
              "UNVERIFIED": "无法核实收敛", "DISABLED": "未启用"}
    for model, field in (("BLUPmrMLM", "blup_variance_fit"), ("REMMAX", "remmax_variance_fit")):
        status = manifest[field]
        message = f"- {model} 方差分量拟合{labels[status]}（{status}）。"
        if status in ("NOT_CONVERGED", "UNVERIFIED"):
            message += "本模型仅保留诊断结果，不能据此判断有无关联或互作。"
        if model == "REMMAX" and status != "DISABLED":
            message += f"原始筛选报告 {manifest['remmax_reported_pairs']} 对标记。"
        messages.append(message + "\n")
    if "DISABLED" not in manifest["fast3_fit_notes"]:
        messages.append("- Fast3 QTN 输入已减去该性状在有测值材料中的均值，保留原单位和缺失位置。\n")
        messages.append("- Fast3 的初筛 P 值用于筛选。最终 LOD 命中仍需独立证据，尤其要复核去掉该模型后等级下降的区间。\n")
    if manifest["fast3_result"] == "NO_QTN":
        messages.append("- Fast3 扫描完整，软件明确报告未检出 QTN（NO_QTN）。\n")
    for note in manifest["fast3_fit_notes"]:
        if note != "DISABLED":
            messages.append(f"- Fast3 提示（{note}）。{NOTICES[note]}\n")
    return messages


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--manifest", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--top-genes", required=True)
    p.add_argument("--depth-audit", required=True)
    p.add_argument("--complete-case", required=True)
    p.add_argument("--cond-lmm")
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
        if not path:
            return "未启用"
        with open(path, newline="", encoding="utf-8") as fh:
            statuses = Counter(r[column] for r in csv.DictReader(fh, delimiter="\t"))
        return ", ".join(f"{status}={n}" for status, n in sorted(statuses.items())) or "无记录"

    md = []
    tr_lbl = args.trait or "Multi-Trait"
    md.append(f"# 水稻群体 GWAS 与多维候选基因整合报告 — {tr_lbl}（v{mf['pipeline_version']}）\n\n")
    md.append("## 一、面板与检验范围\n\n")
    md.append(f"- 质控面板含 {qc['n_samples']} 份材料、{qc['n_snps_M']:,} 个 SNP，"
              f"位点缺失率上限为 {qc['variant_max_missing_geno']}。单性状 Bonferroni 阈值为 "
              f"`P < {qc['bonf_p']:.4e}`，有效独立标记数为 {qc['m_eff']:,}，参考阈值为 `P < {qc['p_eff']:.4e}`。\n")
    total = mf["study_wide_n_traits"]
    md.append(f"- 研究计划性状数为 {total}，主模型为 {mf['study_wide_primary_model']}，"
              f"研究范围 Bonferroni 阈值为 `P < {qc['bonf_p']/total:.4e}`。\n")
    md.append(f"- 本批启用的模型和分析包括 {', '.join(mf['enabled_models'])}。"
              f"SuSiE 使用 {mf['susie_source_model']}，可信集目标覆盖率为 {mf['susie_coverage']*100:g}%。"
              f"MAGMA 使用 {mf['magma_source_model']}。全量与稀疏面板的位点密度不同，应按区间和直接 LD 比较。\n\n")

    md.append("## 二、预先规定的核心做法\n\n")
    md.append(f"1. 先按物理距离合并区间。Tier 1 只计入与代表 SNP 相同或直接 LD 达到 r² ≥ {mf['tier1_min_lead_r2']} 的模型主峰。各模型共享样本，不能视作独立重复。\n")
    md.append("2. 对 Tier 1/2 区间开展精细定位，高缺失主峰用 GEMMA 在完整病例中复核。计分仅纳入明确收敛窗口的 PIP。\n")
    md.append("3. 结合 SuSiE、MAGMA、snpEff 和 RicePilaf 排序。完整常见纯合单倍型在检查可估计性后进行 Q+K 近似 F 检验，另列缺失敏感性分析。\n\n")

    md.append("## 三、主要结果和可检验性\n\n")
    info = ph.get("phenotype_qc_by_trait", {}).get(args.trait, {})
    status = info.get("H2_status", "LEGACY_UNVERIFIED")
    h2 = ph.get("heritability_by_trait", {}).get(args.trait)
    h2_str = str(h2) if isinstance(h2, (float, int)) and 0 <= h2 <= 1 else "NA"
    md.append(f"- 表型来源为 {info.get('source_type', 'NA')}，质控后有效样本数为 {info.get('n_valid', 'NA')}。上游提供的广义遗传力 H² 为 {h2_str}，"
              f"状态为 `{status}`。Stage 02 只对齐预处理表型，未重新估计遗传力或核查原始环境间恒定平移。\n")
    if "input_rows" in ph:
        md.append(f"- 输入 {ph['input_rows']} 行，面板外 {ph['excluded_rows']} 行，"
                  f"其中本性状有测值的为 {info['excluded_observed']} 行。\n")
    if status in ("LEGACY_UNVERIFIED", "EXTERNAL_UNVERIFIED", "EXTERNAL_REVIEW", "MISSING_BLUP_H2"):
        md.append("- 请核对上游环境重叠、拟合收敛及奇异性记录。现有信息不足以确认跨环境稳定性。\n")
    plan = mf["candidate_plan"]
    if plan:
        md.append(f"- Stage13 候选校正计划为 {plan['name']}，共 {len(plan['traits'])} 个性状。"
                  "仅在完整覆盖该计划后解释 BH_Planned。\n")
    elif len(mf["batch_traits"]) < total:
        md.append("- 未提供 Stage13 跨批次名单，只报告本批 BH_Batch。\n")
    md.extend(fit_summary(mf))
    md.append(f"- 一级区间 {tiers.get('Tier 1', 0)} 个，二级区间 {tiers.get('Tier 2', 0)} 个，"
              f"附表保留三级区间 {tiers.get('Tier 3', 0)} 个。\n")
    md.append(f"- 相对区域规则变级 {changed} 个。完整病例复核状态为 {counts(args.complete_case, 'CompleteCase_Status')}。\n")
    md.append(f"- 条件模型状态为 {counts(args.cond_lmm, 'Status')}。单倍型检验状态为 {counts(args.hap_contrasts, 'Hap_Test_Status')}。失败或不可估计的检验不可用作阴性证据。\n")
    md.append("- **声称边界**：Stage 08 仅界定哪些共识区间进入正文汇报（不直接等同于独立因果基因个数）；Stage 09 条件 LMM 仅作遗传敏感性诊断；Stage 11 仅给出区间内候选基因跟进优先级（`0–4 ★`）与分层效应参考，不替代基因功能敲除/转基因因果证明；低覆盖或过量缺失归为 `Untyped`。启用深度阈值时，已分型位置深度不完整归为 `Depth_Missing`。两者均不能证明基因缺失。\n\n")

    md.append("### 单位点模型质控\n\n| 模型 | 有效 SNP | 原始行数 | 无效行数 | 计数 | λGC | λ 检查 |\n"
              "|---|---:|---:|---:|---|---:|---|\n")
    for model, scan in mf["single_locus_qc"].items():
        md.append(f"| {model} | {scan['N_SNPs_Tested']} | {scan['N_Raw']} | {scan['N_Invalid']} | "
                  f"{scan['Count_Match']} | {scan['Lambda_GC']} | {scan['Lambda_Gate']} |\n")
    md.append("\nWARN_COUNT 表示有效行数与原始或预期行数不一致。WARN_LAMBDA 表示 λGC 超出 0.85 至 1.15。"
              "请核查模型与样本结构，流程保留这些模型的证据。\n\n")

    if mf["ricepilaf_boundary_ties"]:
        md.append("### RicePilaf 截断位置同分\n\n同分时按基因 ID 升序取固定名额。"
                  "该顺序仅用于复现，解读时请同时考虑落在名额外的同分基因。\n\n"
                  "| 区间 | 基因 | 总分 | 排名 | 截断名次 | 在该名额内 |\n|---|---|---:|---:|---:|---|\n")
        for row in mf["ricepilaf_boundary_ties"]:
            md.append(f"| {row['interval']} | {row['Gene']} | {row['combined_score']} | {row['rank']} | "
                      f"{row['Cutoff']} | {row['Selected']} |\n")
        md.append("\n")

    if t12:
        md.append("### 正文 `Tier 1 / Tier 2` 共识区间摘要\n\n| QTL_ID | CHR | Start-End | Rep_SNP | Min_P | 有表型人数 | 有表型且分型人数 | 较少纯合子人数 | Miss_Note | Regional CampA/B | Tier | Top Genes |\n|---|---:|---|---|---:|---:|---:|---:|---|---|---|---|")
        for r in t12:
            md.append(f"\n| {r['QTL_ID']} | {r['CHR']} | {r['Start']}-{r['End']} | {r['Rep_SNP']} | {r['Min_P']} | {r['N_Pheno']} | {r['N_Called_Pheno']} | {r['N_Hom_Minor_Pheno']} | {r['Miss_Audit_Note']} | {r['N_CampA']}/{r['N_CampB']} | {r['Evidence_Tier']} | {r.get('Top_Prioritized_Genes', '')} |")
        md.append("\n\n")
    else:
        md.append("_注：当前共有 `0` 个 `Tier 1 / Tier 2` 共识区间达标，详见 `Master_QTL_Consensus_with_Genes.tsv` 中保留的全部 `Tier 3` 探索区间。_\n\n")

    md.append("## 四、方法学局限与软件版本溯源\n\n")
    md.append("1. 多个单点模型使用相同材料，不能视作独立实验。分级使用全质控面板 LD，表型缺失集中于特定亚群时应复核有效样本内的 LD。\n")
    md.append("2. `Dim3` 只评估面板保留的双等位 SNP。没有功能变异或没有有效 P 值时请查看 `Func_Var_Status`。"
              "SuSiE-inf 使用本面板 LD，宽区间可能包含多个连锁位点。RicePilaf 分数可能受既有研究热度影响。\n")
    md.append(f"3. **配置与版本溯源**：`config.yaml` SHA256 = `{mf['config_sha256'][:16]}...`，批次随机种子为 `{mf['random_seed']}`，面板随机种子为 `{qc['random_seed']}`。\n")

    tmp = Path(args.out_md + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(md), encoding="utf-8")
    tmp.replace(args.out_md)
    print(f"[Stage12 report] wrote {args.out_md} (Tier1+2={len(t12)})")


if __name__ == "__main__":
    main()
