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
from workflow.fast3 import NOTICES, diagnostic_message, null_message
from workflow.models import hub_diagnostics


def finemapping_report(records):
    """List warnings before the candidate table, including windows excluded from scoring."""
    title = "### 精细定位输入和拟合检查\n\n"
    if not records:
        return title + "无待分析窗口，本性状未拟合 SuSiE-inf。\n\n"
    title += ("即使拟合收敛，数值精度和计算顺序也可能影响个别窗口的 PIP 或可信集边界。"
              "若入选只靠很小的 PIP 差异，请同时复核名额外的同分基因。\n\n")
    warned = [r for r in records if r["notes"]]
    if not warned:
        return title + f"{len(records)} 个窗口均未触发提示。这项检查不能证明 PIP 已校准。\n\n"
    lines = [title, f"**请先复核精细定位。{len(records)} 个窗口中有 {len(warned)} 个需要关注。** "
             "输入尺度、方差估计和收敛情况可能影响 PIP、可信集及候选排序。"
             "仅收敛窗口参与计分，提示本身不改变分值。\n\n",
             "| 窗口 | QTL | 拟合状态 | z 与 LD 尺度比 | 提示 |\n|---|---|---|---:|---|\n"]
    labels = {
        "Z_LD_MISMATCH": "尺度比大于 1 + 10⁻⁸。统计量与 LD 无法由同一套指定尺度的内积精确重建。"
                         "混合模型的逐位点统计量与原始分型 LD 配合使用时可能出现这一现象。",
        "SIGMA_FLOOR": "残差方差达到估计下限。",
        "SIGMA_CEILING": "残差方差达到估计上限。",
        "TAU_CEILING": "微效应方差达到估计上限。",
        "VARIANCE_UNAVAILABLE": "缺少有效的方差估计。",
        "CS_BOUNDARY_TIE": "可信集截点两侧存在并列概率。集合外并列标记也需要复核。",
        "SOLVER_WARNING": "求解器在迭代中给出警告。即使最终 PIP 收敛，也请查看 Stage09 的 susie_summary.json 中该窗口的 solver_warnings。",
        "NOT_CONVERGED": "迭代未收敛，正式评分不采用该窗口的 PIP。",
        "EMPTY_REGION": "窗口没有可提取的标记。",
        "TOO_FEW_SNPS": "可用标记不足两个，未拟合。",
    }
    for r in warned:
        ratio = "NA" if r["z_ld_ratio"] is None else format(r["z_ld_ratio"], ".10g")
        lines.append(f"| {r['window']} | {r['QTL_ID']} | {r['status']} | {ratio} | {', '.join(r['notes'])} |\n")
    lines.append("\n")
    for row in warned:
        for tie in row.get("boundary_ties", []):
            lines.append(f"- {row['window']} {tie['cs']} 集内并列 {', '.join(tie['inside'])}。"
                         f"集外并列 {', '.join(tie['outside'])}。\n")
    for flag in sorted({flag for r in warned for flag in r["notes"]}):
        lines.append(f"- {flag} 表示{labels[flag]}\n")
    lines.append("\n尺度比用于检查输入相容性，不是 P 值。比值不超过 1 也不能证明 PIP 已校准。\n\n")
    return "".join(lines)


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
            approx = manifest.get("remmax_approx_screened_pairs")
            exact = manifest["remmax_reported_pairs"]
            bonf = manifest.get("remmax_sig_bonf")
            bh = manifest.get("remmax_sig_bh_fdr")
            if approx is not None:
                message += f"近似初筛报告 {approx:,} 对，精确检验过线报告 {exact:,} 对"
            else:
                message += f"精确检验过线报告 {exact:,} 对"
            if bonf is not None and bh is not None:
                message += f"（全集 Bonferroni 显著 {bonf:,} 对；BH 显著 {bh:,} 对仅作探索性参考，不计入严格互作命中）。"
            else:
                message += "。"
            hub = hub_diagnostics(manifest)
            if hub["REMMAX_Hub_Warn"] == "Yes":
                message += (f" [WARN_HUB_INFLATION: 位点 {hub['REMMAX_Top_Hub']} 占全部 BH 命中 "
                            f"{hub['REMMAX_Top_Hub_Share']*100:.1f}%，提示主效泄漏/非独立膨胀。]")
            elif status == "CONVERGED" and hub["REMMAX_Hub_Warn"] == "NOT_RECORDED":
                message += "来源批次没有记录完整的互作集中度，无法判断是否触发警告。"
        messages.append(message + "\n")
    scans = manifest.get("gapit", {})
    for name, fit in scans.items():
        messages.append(f"- {name.upper()} 高密度面板有 {fit['n_panel']:,} 个标记，填补前排除 {fit['n_invariant']:,} 个无变异或无分型标记，"
                        f"得到 {fit['n_valid']:,} 个有效 P 值，阈值 {fit['bonf_hd']:.9g}，"
                        f"{fit['n_sig']} 个位点送入共识复核。\n")
    if "mlmm" in scans:
        fit = scans["mlmm"]
        messages.append(f"- MLMM 最小 extBIC 在 {fit['best_step']}，入选 {fit['n_selected']} 个，"
                        f"全表过线 {fit['n_passing_p']} 个。只计二者交集。\n")
        if fit["optimum_at_limit"]:
            messages.append("- MLMM 最优模型触及前向搜索上限，请核查模型选择稳定性。\n")
    if "DISABLED" not in manifest["fast3_fit_notes"]:
        messages.append("- 写入 Fast3 QTN 表型文件时已减去实测均值，保留缺失位置。\n")
        messages.append("- Fast3 的初筛 P 值用于筛选。LOD 命中未作全基因组多重检验校正，需要独立证据。去掉 Fast3 后重新合并的结果见 Stage08_Consensus/Fast3_Sensitivity.tsv。\n")
    if "fast3_null_fit" in manifest and manifest["fast3_null_fit"]["decision"] != "DISABLED":
        messages.append("- Fast3 " + null_message(manifest["fast3_null_fit"]) + "\n")
    if manifest.get("fast3_evidence") == "DIAGNOSTIC_ONLY":
        messages.append("- **Fast3 仅供诊断（DIAGNOSTIC_ONLY）** " +
                        diagnostic_message(manifest["fast3_n_withheld_lod"]) + "\n")
    elif manifest.get("fast3_evidence") == "ELIGIBLE":
        messages.append(f"- Fast3 有 {manifest['fast3_n_sig']} 条 LOD 命中送入 Stage08，仍需通过位点质控。\n")
    if manifest.get("fast3_calibration") == "full":
        messages.append("- Fast3 采用全量校准。校准的可估计性与初筛的位点质控分别判断。\n")
        scan = manifest.get("fast3_screen", {})
        if scan.get("screen_method") == "native_serial_blocks":
            messages.append(f"- 按 Fast3 原生串行函数分块扫描 {scan['n_midresult']} 行，合并后统一筛选。"
                            f"软件按缺失率上限 0.15 和最小等位基因计数 0.5 等规则过滤 {scan['n_screen_filtered']} 行，"
                            f"保留 {scan['n_manht']} 个有效 P 值。原始文件保留全部行。\n")
        for row in manifest["fast3_calibration_rows"]:
            messages.append(f"- 第 {row['Class']} 类纳入 {row['Used']}/{row['Eligible']} 个校准标记。"
                            f"加性 {row['A']}，显性 {row['D']}，交叉 {row['AD']}。\n")
        if manifest["fast3_pilot_notes"]:
            messages.append("- 原抽样预估有提示，预估方差比未用于扫描。"
                            + ", ".join(manifest["fast3_pilot_notes"]) + "\n")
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
              f"SuSiE 使用 {mf['susie_source_model']} 的标记，可信集目标覆盖率为 {mf['susie_coverage']*100:g}%。"
              f"MAGMA 使用 {mf['magma_source_model']}。全量与稀疏面板的位点密度不同，应按区间和直接 LD 比较。\n\n")

    solver = "一维剖面似然" if mf["susie_solver"] == "profile" else "SuSiE-inf 原求解器"
    md.append(f"方差分量求解采用{solver}。\n\n")
    if mf["susie_input"] == "matched":
        md.append("**精细定位采用配套计算（matched）。** 使用同一 GEMMA 零模型和协变量调整分型与表型，"
                  "在同一批实测材料上计算相关矩阵和输入统计量。逐位点 GWAS 的效应和标准误另行保留。"
                  "该方法固定零模型方差比，不传播方差比估计的不确定性。\n\n")
    else:
        md.append("**精细定位采用对照方法（wald）。** 逐位点效应除以标准误，再与原始分型 LD 配合使用。"
                  "两者的调整方式可能不同，请谨慎解读 PIP 和可信集。\n\n")
    md.append("## 二、预先规定的核心做法\n\n")
    md.append(f"1. 先保留物理合并区间，再按全体和有表型材料的直接 LD 区分局部信号。除固定代表外，各模型在每个信号内各提名一个主峰，优先选直接支持模型最多的代表。Tier 1 只计入与代表 SNP 相同或直接 LD 达到 r² ≥ {mf['tier1_min_lead_r2']} 的模型主峰。各模型共享样本，不能视作独立重复。\n")
    md.append("2. 对 Tier 1/2 区间开展精细定位，高缺失主峰用 GEMMA 在完整病例中复核。计分仅纳入明确收敛窗口的 PIP。\n")
    rp_on = "ricepilaf" in mf.get("enabled_models", [])
    dim_desc = "SuSiE、MAGMA、snpEff 和 RicePilaf（0–4 维）" if rp_on else "SuSiE、MAGMA 和 snpEff（0–3 维通用模式，未启用 RicePilaf）"
    md.append(f"3. 结合 {dim_desc} 排序（多窗口区间按距内部分割边界净距最大的单一收敛主窗口归属 PIP/可信集，并记录跨窗口一致性）。完整常见纯合单倍型在检查可估计性后进行 Q+K 近似 F 检验，另列缺失敏感性分析。\n\n")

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
    ld_clusters = {r.get("SameChr_LD_Cluster") for r in qtl_rows if r.get("SameChr_LD_Cluster") not in (None, "", "NA", "LD_CALC_FAILED")}
    t12_clusters = {r.get("SameChr_LD_Cluster") for r in t12 if r.get("SameChr_LD_Cluster") not in (None, "", "NA", "LD_CALC_FAILED")}
    cluster_note = (f"（按同染色体长距离高 LD 去重后共 {len(ld_clusters)} 个独立 LD 簇，其中一、二级涉及 {len(t12_clusters)} 簇）"
                    if ld_clusters else "")
    md.append(f"- 一级区间 {tiers.get('Tier 1', 0)} 个，二级区间 {tiers.get('Tier 2', 0)} 个，"
              f"附表保留三级区间 {tiers.get('Tier 3', 0)} 个{cluster_note}。\n")
    md.append(f"- 相对区域规则变级 {changed} 个。完整病例复核状态为 {counts(args.complete_case, 'CompleteCase_Status')}。\n")
    md.append(f"- 条件模型状态为 {counts(args.cond_lmm, 'Status')}。单倍型检验状态为 {counts(args.hap_contrasts, 'Hap_Test_Status')}。失败或不可估计的检验不可用作阴性证据。\n")
    md.append("- Stage 08 的共识区间数不等同于独立因果基因数。Stage 09 条件 LMM 用于遗传敏感性诊断。"
              "Stage 11 的多维证据排序和分层效应供筛选参考，因果关系仍需独立验证。低覆盖或过量缺失归为 Untyped。"
              "启用深度阈值时，已分型位置深度不完整归为 Depth_Missing。两者均不能证明基因缺失。\n\n")
    md.append(finemapping_report(mf["finemapping_qc"]))
    with open(args.top_genes, newline="", encoding="utf-8") as fh:
        tied = [r for r in csv.DictReader(fh, delimiter="\t") if r["Next_Same_Score_Gene"] != "NA"]
    if tied:
        md.append("### 候选名额边界的同分基因\n\n"
                  "每个区间列出末位入选基因和紧随其后的同分非转座基因。后者只供复核，"
                  "不新增 Stage13 检验。完整排序见 Stage11 的 `Master_Gene_Prioritization_All.tsv`。\n\n"
                  "| 区间 | 证据项数 | 末位入选 | 最大 PIP | 首位未入选 | 最大 PIP |\n|---|---:|---|---:|---|---:|\n")
        for r in tied:
            md.append(f"| {r['QTL_ID']} | {r['Evidence_Dimensions_Met']} | {r['Gene_ID']} | {r['Max_PIP']} | "
                      f"{r['Next_Same_Score_Gene']} | {r['Next_Same_Score_PIP']} |\n")
        md.append("\n")

    md.append("### 单位点模型质控\n\n| 模型 | 有效 SNP | 原始行数 | 无效行数 | 计数 | λGC | λ 检查 |\n"
              "|---|---:|---:|---:|---|---:|---|\n")
    for model, scan in mf["single_locus_qc"].items():
        md.append(f"| {model} | {scan['N_SNPs_Tested']} | {scan['N_Raw']} | {scan['N_Invalid']} | "
                  f"{scan['Count_Match']} | {scan['Lambda_GC']} | {scan['Lambda_Gate']} |\n")
    md.append("\nWARN_COUNT 表示有效行数与原始或预期行数不一致。WARN_LAMBDA 表示 λGC 超出 0.85 至 1.15。"
              "请核查模型与样本结构，流程保留这些模型的证据。\n\n")

    if mf.get("ricepilaf_boundary_ties"):
        md.append("### RicePilaf 截断位置同分\n\n同分时按基因 ID 升序取固定名额。"
                  "该顺序仅用于复现，解读时请同时考虑落在名额外的同分基因。\n\n"
                  "| 区间 | 基因 | 总分 | 排名 | 截断名次 | 在该名额内 |\n|---|---|---:|---:|---:|---|\n")
        for row in mf["ricepilaf_boundary_ties"]:
            md.append(f"| {row['interval']} | {row['Gene']} | {row['combined_score']} | {row['rank']} | "
                      f"{row['Cutoff']} | {row['Selected']} |\n")
        md.append("\n")

    md.append("代表位点的最小有效 P 值记为 Rep_P。区间最小值 Min_P 对应 Min_P_SNP，两者可能不同。"
              "只有 LOD 的位点保留 NA。拆分表示可分开报告的关联信号，不能据此认定存在独立因果变异。"
              "启用条件分析时，同一父区间的双向复核见 Stage09 的 split_signal_conditional.tsv。\n\n")
    if t12:
        md.append("### 正文 `Tier 1 / Tier 2` 共识区间摘要\n\n| QTL_ID | CHR | Start-End | Rep_SNP | Rep_P | Min_P_SNP | Min_P | 有表型人数 | 有表型且分型人数 | 较少纯合子人数 | Miss_Note | Regional CampA/B | Tier | Top Genes |\n|---|---:|---|---|---:|---|---:|---:|---:|---:|---|---|---|---|")
        for r in t12:
            md.append(f"\n| {r['QTL_ID']} | {r['CHR']} | {r['Start']}-{r['End']} | {r['Rep_SNP']} | {r['Rep_P']} | {r['Min_P_SNP']} | {r['Min_P']} | {r['N_Pheno']} | {r['N_Called_Pheno']} | {r['N_Hom_Minor_Pheno']} | {r['Miss_Audit_Note']} | {r['N_CampA']}/{r['N_CampB']} | {r['Evidence_Tier']} | {r.get('Top_Prioritized_Genes', '')} |")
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
