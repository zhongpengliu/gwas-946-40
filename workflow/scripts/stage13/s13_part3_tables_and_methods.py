#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stage 13 Part 3:
  - Module 5 (05_Integrated_Tables_and_Excel): Archive all integrated TSVs, Excel & summary report cleanly inside Stage13.
  - Module 6 (06_Paper_Ready_Delivery):
      1) Supplementary_Tables_S1_to_S6_PaperReady.xlsx (6 publication-ready tables)
      2) Methods_Draft_CN_and_EN.md (auto-populated from Stage00 env_versions.json & Stage01 qc_metrics.json)
      3) Stage13_Delivery_Index.md (complete absolute-path index of all Stage 13 deliverables)
"""

import argparse
import csv
import json
import os
import shutil
import sys
from pathlib import Path

import yaml
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stage14 import audit_robustness


def verify_sensitivity(out, tag, sensitivity):
    """Do not publish a same-length Stage 14 file left over from a different run."""
    gates = audit_robustness.read_qc(out / "Stage04_SingleLocus_LMM/gwas_lambda_qc.tsv")
    master = out / f"ALL40_Master_QTL_Summary.{tag}.tsv"
    current = {}
    for row in audit_robustness.read_table(master, audit_robustness.REQUIRED):
        key = row["Trait"], row["QTL_ID"]
        if key in current:
            raise ValueError(f"Duplicate master QTL: {key}")
        result = audit_robustness.audit(row, gates)
        current[key] = {k: str(result.get(k, "NA")) for k in audit_robustness.AUDIT_COLUMNS}
    for row in sensitivity:
        key = row["Trait"], row["QTL_ID"]
        if current.pop(key, None) != row:
            raise ValueError(f"Stale or duplicate Stage 14 record: {key}")
    if current:
        raise ValueError("Missing Stage 14 records")


def read_tsv(path):
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(p)
    with p.open("r", encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return list(r.fieldnames or []), list(r)


def build_styled_xlsx(xlsx_path, sheets):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    hfill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    hfont = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    bfont = Font(name="Calibri", size=10)

    for sname, cols, rows in sheets:
        ws = wb.create_sheet(title=sname[:31])
        ws.append(cols)
        for ci in range(1, len(cols) + 1):
            c = ws.cell(row=1, column=ci)
            c.fill = hfill
            c.font = hfont
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        widths = [len(str(c)) + 4 for c in cols]
        for ri, row in enumerate(rows, start=2):
            vals = [row.get(c, "") for c in cols]
            ws.append(vals)
            for ci, v in enumerate(vals, start=1):
                ws.cell(row=ri, column=ci).font = bfont
                s = str(v) if v is not None else ""
                if len(s) + 2 > widths[ci - 1]:
                    widths[ci - 1] = min(len(s) + 2, 46)
        ws.freeze_panes = "A2"
        if cols:
            ws.auto_filter.ref = "A1:{}{}".format(get_column_letter(len(cols)), max(1, len(rows) + 1))
        for ci, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(ci)].width = max(10, min(w, 46))
    wb.save(str(xlsx_path))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-dir", default="/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    ap.add_argument("--downstream-tag", default="no_bpea")
    args = ap.parse_args()

    pipe = Path(args.pipeline_dir)
    tag = args.downstream_tag
    integ_dir = pipe / "output" / "Downstream_Integration" / tag
    s13_dir = pipe / "output" / "Stage13_Publication_Synthesis" / tag
    out_m5 = s13_dir / "05_Integrated_Tables_and_Excel"
    out_m6 = s13_dir / "06_Paper_Ready_Delivery"
    out_m5.mkdir(parents=True, exist_ok=True)
    out_m6.mkdir(parents=True, exist_ok=True)

    # 1. Module 5: Archive integrated tables & Excel cleanly into Stage13
    if integ_dir.is_dir():
        for f in integ_dir.iterdir():
            if f.is_file():
                shutil.copy2(str(f), str(out_m5 / f.name))

    # 2. Module 6A: Publication-Ready Supplementary Tables S1-S6 Excel
    qc = json.loads((pipe / "output" / "Stage01_GenotypeQC" / "qc_metrics.json").read_text(encoding="utf-8"))
    cfg = yaml.safe_load((pipe / "config/config.yaml").read_text(encoding="utf-8"))
    consensus = cfg["consensus"]
    robust_file = pipe / "output" / f"ALL40_Tier_Robustness.{tag}.tsv"
    cols, sensitivity = read_tsv(robust_file)
    if cols != audit_robustness.AUDIT_COLUMNS:
        raise ValueError("Unexpected Stage 14 columns")
    verify_sensitivity(pipe / "output", tag, sensitivity)
    shutil.copy2(robust_file, out_m5 / robust_file.name)

    # Table S1: 40 Curated Traits, H2, Lambda QC & QTL Summary
    s1_cols, s1_rows = read_tsv(out_m5 / "00_All40_Traits_Overview.tsv")
    # Table S2: All Tier 1/2 QTLs & Known Rice Gene Positive Controls
    s2_cols, s2_rows = read_tsv(out_m5 / "01_Tier12_QTL_KnownGene_Hits.tsv")
    # Table S3: Novel Star Candidates (TierA & TierB) with Haplotype QK_P & snpEff Coding Mutations
    s3_cols, s3_rows = read_tsv(out_m5 / "03_Novel_Star_Candidates_Ranked.tsv")
    # Table S4: Cross-Trait Pleiotropic Hotspots & Synergy vs Trade-off Effect Direction
    s4_cols, s4_rows = read_tsv(s13_dir / "02_Phenome_Pleiotropy_Map" / "Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv")
    # Table S5: Indica vs Japonica Allele Differentiation (Fst)
    s5_cols, s5_rows = read_tsv(s13_dir / "04_Subpop_Evolution_and_Pyramiding" / "Subpop_Allele_Differentiation_Indica_vs_Japonica.tsv")
    # Table S6: Top 20 Elite Breeding Parents per Flagship Trait
    s6_cols, s6_rows = read_tsv(s13_dir / "04_Subpop_Evolution_and_Pyramiding" / "Top20_Elite_Breeding_Parents_Per_Trait.tsv")

    # 3. Module 6B: Auto-populated CN & EN Methods Draft
    n_samp = qc["n_samples"]
    n_snps = qc["n_snps_M"]
    bonf_p, sugg_p, p_eff = qc["bonf_p"], qc["sugg_p"], qc["p_eff"]
    m_eff, p30k = qc["m_eff"], qc["panel30k_snps"]
    study_bonf_p = bonf_p / consensus["study_wide_n_traits"]
    if sorted(r["Trait"] for r in s1_rows) != sorted(cfg["traits"]["gwas_traits"]):
        raise ValueError("Trait summary differs from config")
    if len(sensitivity) != sum(int(r["Total_QTLs"]) for r in s1_rows):
        raise ValueError("Stage 14 region count differs from the trait summary")

    n_tier1 = sum(int(r.get("Tier1_QTLs") or 0) for r in s1_rows)
    n_tier2 = sum(int(r.get("Tier2_QTLs") or 0) for r in s1_rows)
    n_t12 = n_tier1 + n_tier2
    n_fst = len(s5_rows)
    n_known_match = sum(1 for r in s2_rows if r.get("Trait_Category_Match") == "Yes")
    n_novel_a = sum(1 for r in s3_rows if r.get("Priority_Class") == "Novel_Star_TierA")
    n_novel_a_pure = sum(1 for r in s3_rows if r.get("Priority_Class") == "Novel_Star_TierA" and r.get("QTL_Has_Known_Gene") == "No")
    n_hotspots = len({r.get("Hotspot_ID") for r in s4_rows if r.get("Hotspot_ID")}) or len(s4_rows)
    _, panels = read_tsv(s13_dir / "03_Star_Locus_DeepDive_Panels/DeepDive_Panels_Manifest.tsv")
    m3_novel_cnt = sum(r["Type"] == "Pure_Novel_TierA" for r in panels)
    m3_known_cnt = sum(r["Type"] == "Known_Positive_Control" for r in panels)
    n_traits = len(s1_rows)
    n_blup = sum(r["Trait"].endswith("BLUP") for r in s1_rows)

    supp_xlsx = out_m6 / "Supplementary_Tables_S1_to_S6_PaperReady_{}.xlsx".format(tag)
    build_styled_xlsx(supp_xlsx, [
        ("Table_S1_40Traits_QC_Summary", s1_cols, s1_rows),
        ("Table_S2_KnownGene_Hits", s2_cols, s2_rows),
        ("Table_S3_Unmatched_Candidates", s3_cols, s3_rows),
        ("Table_S4_Anchor_Direction", s4_cols, s4_rows),
        ("Table_S5_Ind_Jap_Fst", s5_cols, s5_rows),
        ("Table_S6_Top20_Elite_Parents", s6_cols, s6_rows),
    ])

    n_review = sum(r["H2_status"] not in ("EXTERNAL_QC_REPORTED", "SINGLE_ENV_NA") for r in s1_rows)
    methods_md = """# Materials and Methods Draft (Auto-Populated from Provenance) — `{tag}`

> **Provenance**: Automatically populated from `config/config.yaml`, `Stage01_GenotypeQC/qc_metrics.json`, and `Stage13_Publication_Synthesis/{tag}` on `rice_gwas_946`.

---

## 一、中文材料与方法（按实际运行日志核对后使用）

### 1. 植物材料与多环境表型整理
将外部整理的水稻表型主表与通过基因型质控的材料逐一对齐，分析 **{n_traits} 个性状**，其中 {n_blup} 个带 BLUP 标签，另有 {n_other} 个其他性状。表 S1 使用表型整理阶段提供的广义遗传力，另列与元数据的核对结果。{n_review} 个性状的估计缺失、需要复核或缺少跨环境重复和拟合诊断。预计算的估计可来自基因型过滤前的材料。配套多环境脚本拟合 `Val ~ (1|Taxa) + (1|Env)`，单环境无重复时残差含部分基因型与环境互作方差。外部表的原始分析需结合来源记录核实。

### 2. 基因型质控与群体结构分析
全基因组重测序 SNP 变异集参考水稻 MSU7（Nipponbare）参考基因组。为完整保留全部核心种质资源，样本层面仅过滤超高缺失与杂合度异常样本（关闭基于 IBD PI_HAT 的重复剔除，`sample_ibd_pihat_min = 1.01`）；变异层面结合水稻自交特性执行缺失率（`<= 0.25`）、MAF（`>= 0.05`）、观测杂合度（`<= 0.20`）、最小纯合次等位样本数（`>= 3`）及近交系数（`F >= 0.20`）过滤，最终保留 **`{n_samp}` 份高质量材料** 与 **`{n_snps:,}` 个全基因组 SNP** 作为全密度关联面板；同时经 LD 剪枝构建包含 **`{p30k:,}` 个代表性 SNP** 的降维面板用于 BLINK、BLUPmrMLM 与 REMMAX。PCA 与 ADMIXTURE 使用单独剪枝的 ld_core 面板。保留 VCF 中 FILTER 为 PASS 或点号的记录。LD 衰减在每 kb 内按位点对数加权。显著性阈值区分三档用途：单性状严格 Bonferroni 阈值为 $P = 0.05 / {n_snps:,} = {bonf_p:.2e}$（{n_ref} 性状全研究参考 Bonferroni 为 $P = {study_bonf_p:.2e}$）；基于 LD 剪枝近似有效标记数（$M_{{\\text{{eff}}}} = {m_eff:,}$）计算的建议显著阈值为 $P_{{\\text{{eff}}}} = 0.05 / M_{{\\text{{eff}}}} = {p_eff:.2e}$（用于共识 QTL Tier 1 校准与Stage 13 曼哈顿图建议线）；Stage 04 候选种子提取采用 $1/M = {sugg_p:.2e}$。利用 PLINK v1.90 计算主成分协变量（$Q$）与 LD 剪枝，利用 GEMMA（`-gk 2`）计算标准化亲缘关系矩阵（$K$），并利用 ADMIXTURE v1.3.0 与 PopLDdecay 分别评估亚群归属及全基因组 LD 衰减距离。

### 3. 多模型全基因组关联分析与基因水平聚合
模型之间共享材料，跨模型一致性用于评估稳健性。
- 单点模型包含 EMMAX、EMMAX+Q、GEMMA LMM 及 rMVP MLM，记录 λGC 和实际检验数。
- 多位点模型包括 rMVP FarmCPU、GAPIT BLINK、Fast3VmrMLM 及 BLUPmrMLM。后两者分别要求 LOD ≥ {f3_lod} 和 ≥ {blup_lod}。BLINK 用降维面板的位点数确定 Bonferroni 阈值。
- REMMAX 在表型非缺失的材料中探索加性互作。对筛出的配对按原面板全部可能配对数校正，未报告的 P 值按 1 处理。REMMAX 与可选的 QEI 仅作注释。MAGMA 报告基因水平 P 值和 BH 校正值。

### 4. 共识 QTL 分级、统计精细定位与候选基因优先级排序
每个种子两侧各扩展 {pad} bp，按 {gap} bp 间隔合并，保留区域分级供对照。在有表型的材料中按原始分型复算基因型人数，两类纯合子均至少有 {min_hom} 份才能贡献模型支持。另检查跨染色体 LD。QC 警告或失败的区间归入 Tier 3，无可比较锚点时记录 LD_NOT_TESTED。Tier 1（{n_tier1} 个）只统计主峰与代表 SNP 相同或在质控群体中直接 r² ≥ {r2} 的模型。至少一个单点模型达到 Bonferroni 或至少两个达到 P_eff，且有多点模型支持或至少三个单点模型达到 Bonferroni。Tier 2（{n_tier2} 个）保留其余符合区域筛选规则的区间。全研究阈值 {study_bonf_p:.2e} 仅供 {primary} 参考。模型共享样本，Tier 是优先级。固定区间与代表 SNP 后另评估提高 LD 阈值、移除单个模型和排除单点模型 QC 异常的影响。

共 {n_t12} 个 Tier 1/2 区间进入后续分析。局部条件 GEMMA 在 ±1 Mb 扫描并在 ±500 kb 内比较。高缺失主峰使用完整病例、相同协变量及亲缘矩阵重新拟合，效应对齐原始 ALT。SuSiE-inf 核对样本及双等位基因，用性状非缺失样本的标准化剂量相关矩阵近似 LD。该矩阵未进行混合模型变换。仅明确收敛窗口的 PIP 和可信集进入正式汇总。结合 LDBlockShow、snpEff 及 RicePilaf 作注释。SuSiE、MAGMA、功能变异与 RicePilaf 四个维度用于排序，可能共享信息。

单样本深度仅取 FORMAT/DP。深度门槛为 {min_dp}，启用时深度未知的已分型材料不参加单倍型对比。每区间优先检验首个非转座子候选，另含配置的锚点。采用基因本体变异，无变异时按链向回退到扩展窗口。仅纳入有表型、完整纯合且达到频数门槛的单倍型。采用方差比网格估计和 Q+K 近似 F 检验，秩不足时不报告 P 值。对可估计检验分别进行性状内和跨性状 BH 校正。未分型状态另作敏感性检验。参考库未匹配的 A 级候选要求全局校正值 < 0.05、至少两个证据维度和 HIGH/MODERATE 变异。校正限于已选择的检验，仍需独立验证。

### 5. 参考库比对、共享区域和育种描述
性状类别匹配记录 {n_known_match} 条，参考库未匹配的 A 级候选 {n_novel_a} 条，其中所在区间也未匹配参考库的有 {n_novel_a_pure} 条。相邻 ≤100 kb 的跨性状区间合并得到 {n_hotspots} 个共享区域。以 BIM A1 对齐 rMVP MLM 效应，按全部计划锚点与性状组合做 Bonferroni 筛选。仅当所有标签均通过且涉及至少两个性状家族时描述符号，其余列为未定。连锁和共享原始观测均可能产生重叠。另报告 {n_fst} 条亚群分化记录。聚合分析要求至少 70% 位点有分型。因全群体参与选点，五折交叉验证仅评估方向和斜率稳定性。

---

## 二、English Methods Draft (verify against run logs)

### Plant Materials and Multi-Environment Phenotyping
We aligned an externally curated rice phenotype table to genotyped accessions and analyzed **{n_traits} traits** ({n_blup} BLUP labels and {n_other} other traits). Table S1 uses the supplied pre-QC heritability estimates and records discrepancies with the trait catalog. For {n_review} traits, estimates were missing, under review or lacked documented overlap and fit diagnostics. The companion multi-environment script fits `Val ~ (1|Taxa) + (1|Env)`. With one observation per genotype and environment, residual variation includes genotype-by-environment interactions. The original provenance of external estimates must be verified.

### Genotyping Quality Control and Population Structure
Whole-genome resequencing SNPs called against the rice MSU7 (Nipponbare) reference genome were filtered using selfing-crop-aware variant QC (variant missingness ≤ 0.25, MAF ≥ 0.05, observed heterozygosity ≤ 0.20, minor homozygote count ≥ 3, inbreeding coefficient $F \\ge 0.20$), while intentionally retaining all QC-passing germplasm accessions (`sample_ibd_pihat_min = 1.01`). This yielded **`{n_samp}` accessions** and **`{n_snps:,}` high-confidence SNPs** for full-density scans, alongside an LD-pruned **`{p30k:,}`-SNP panel** for BLINK, BLUPmrMLM and REMMAX. PCA and ADMIXTURE used the separately pruned ld_core panel. We retained VCF FILTER values PASS and dot. LD decay used pair-count weighting within each kb bin. Three explicit threshold tiers were distinguished: single-trait strict Bonferroni ($P = 0.05/{n_snps:,} = {bonf_p:.2e}$; {n_ref}-trait study-wide reference $P = {study_bonf_p:.2e}$), LD-pruned effective-marker suggestive significance ($M_{{\\text{{eff}}}} = {m_eff:,}$, $P_{{\\text{{eff}}}} = {p_eff:.2e}$, used for Tier 1 calibration and Stage 13 Manhattan suggestive lines), and Stage 04 seed extraction ($1/M = {sugg_p:.2e}$). Principal component covariates ($Q$) and LD pruning were computed with PLINK v1.90, standardized kinship ($K$) with GEMMA (`-gk 2`), ancestry strata with ADMIXTURE v1.3.0, and LD decay with PopLDdecay.

### Multi-Model GWAS, Epistasis, and Gene-Based Association
Single-locus scans used EMMAX, EMMAX+Q, GEMMA LMM and rMVP MLM with genomic inflation and marker counts recorded per scan. Multi-locus methods included FarmCPU, BLINK, Fast3VmrMLM and BLUPmrMLM. The two latter methods required LOD ≥ {f3_lod} and ≥ {blup_lod}, respectively. BLINK used the reduced panel size for Bonferroni correction. Exploratory REMMAX scans used phenotyped accessions, adjusting retained pairs against all possible pairs on the original reduced panel with unreported P values treated as 1. REMMAX and optional QEI were used only for annotation. MAGMA results include raw and BH-adjusted gene-level P values.

### Consensus QTL Delimitation, Fine-Mapping, and Candidate Prioritization
Seeds were padded by {pad} bp on either side and merged at a gap of {gap} bp. We retained regional tiers for comparison. We required at least {min_hom} observed genotypes in each homozygote class among phenotyped accessions for model support and audited interchromosomal LD to anchors. QC flags prevented promotion, and unavailable comparisons were labeled LD_NOT_TESTED. Tier 1 (n = {n_tier1}) counted only model leads identical to the representative or directly linked at r² ≥ {r2} in the QC panel. It required Bonferroni support in at least one LMM or P_eff support in at least two, plus a multi-locus hit or Bonferroni support in at least three LMMs. Tier 2 (n = {n_tier2}) retained remaining regions passing the regional screen. The study-wide reference was restricted to {primary}. Models used the same panel. Sensitivity checks fixed the interval and representative while tightening LD, dropping one model at a time or excluding single-locus models without passing QC.

The {n_t12} selected regions were targeted for local conditional GEMMA scans (±1 Mb, comparison within ±500 kb). High-missingness leads were refit on complete cases with the same Q and K and aligned to raw ALT. SuSiE-inf used sample and biallelic checks and a standardized dosage correlation matrix from phenotyped samples as an approximation to LD without mixed-model transformation. Only explicitly converged fits contributed formal PIPs and credible sets. Local annotation used LDBlockShow, snpEff and RicePilaf. Four potentially dependent dimensions (SuSiE, MAGMA, functional variants and RicePilaf) informed prioritization.

Only FORMAT/DP supplied sample depths. With the mean depth threshold enabled (setting {min_dp}), incomplete depths for called genotypes excluded accessions from haplotype contrasts. We targeted the first non-TE candidate per region and configured anchors. Gene-body variants were used with strand-aware extended flanks when empty. We restricted tests to common, fully typed homozygous haplotypes in phenotyped samples. Approximate Q+K F tests used a variance-component grid and rank checks. We reported within-trait and pooled BH adjustments across estimable contrasts and a separate untyped-status sensitivity test. Catalog-unmatched Tier A required pooled adjusted P < 0.05, at least two dimensions and a HIGH/MODERATE variant. Adjustments describe selected contrasts and cannot remove discovery selection bias.

### Catalog overlap, shared intervals and descriptive allele scores
We observed {n_known_match} trait-category matches and {n_novel_a} catalog-unmatched Tier A records, including {n_novel_a_pure} in regions without catalog matches. Clustering intervals within 100 kb gave {n_hotspots} shared regions. We aligned rMVP MLM effects to BIM A1 and screened all planned anchor–trait pairs using Bonferroni adjustment. Signs were summarized only if all listed traits were supported and at least two families were represented. Linkage and overlapping observations may explain sharing. We reported {n_fst} differentiation records. Allele scores required ≥70% called loci. Five-fold cross-validation evaluated direction and slope stability conditional on full-panel locus selection. Independent prediction accuracy remains untested.
""".format(
        min_hom=consensus["qc_min_hom_minor"], n_review=n_review,
        f3_lod=cfg["fast3"]["svmlod"], blup_lod=cfg["blupmrllm"]["cri_lod"],
        min_dp=cfg["gene_prioritization"]["untyped_dp_cut"],
        n_traits=n_traits, n_blup=n_blup, n_other=n_traits - n_blup, n_ref=consensus["study_wide_n_traits"],
        pad=consensus["seed_pad_bp"], gap=consensus["merge_gap_bp"],
        r2=consensus["tier1_min_lead_r2"], primary=consensus["study_wide_primary_model"],
        tag=tag, n_samp=n_samp, n_snps=n_snps, bonf_p=bonf_p, sugg_p=sugg_p, m_eff=m_eff, p_eff=p_eff,
        study_bonf_p=study_bonf_p, p30k=p30k, n_tier1=n_tier1, n_tier2=n_tier2, n_t12=n_t12, n_fst=n_fst,
        n_known_match=n_known_match, n_novel_a=n_novel_a, n_novel_a_pure=n_novel_a_pure, n_hotspots=n_hotspots,
    )
    (out_m6 / "Methods_Draft_CN_and_EN.md").write_text(methods_md, encoding="utf-8")

    # 4. Module 6C: Complete Stage 13 Delivery Index with absolute paths
    m1_cnt = sum((s13_dir / "01_Annotated_Manhattan" / f"{r['Trait']}_annotated_manhattan.png").is_file() for r in s1_rows)
    m3_cnt = len(panels)
    idx_md = """# Stage 13 Publication Synthesis Delivery Index (`{tag}`)

Base Directory: `{s13_dir}`

## 01_Annotated_Manhattan（模块一：40 性状已知基因+新基因双色标注曼哈顿图）
- 单性状标注曼哈顿图（共 **{m1_cnt}** 个性状，各含 300-DPI PNG + 可编辑矢量 PDF）：
  - `{s13_dir}/01_Annotated_Manhattan/<Trait>_annotated_manhattan.png`
  - `{s13_dir}/01_Annotated_Manhattan/<Trait>_annotated_manhattan.pdf`
- 12 大旗舰性状总览拼图（4×3）：
  - `{s13_dir}/01_Annotated_Manhattan/Summary_Top12_KeyTraits_Manhattan_Grid.png`
  - `{s13_dir}/01_Annotated_Manhattan/Summary_Top12_KeyTraits_Manhattan_Grid.pdf`

## 02_Phenome_Pleiotropy_Map（模块二 & 五：共享区间与锚点效应方向）
- 跨 40 性状全基因组 QTL 共享区间总图（论文 Fig. 1 级总图）：
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Phenome_Pleiotropy_Landscape.png`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Phenome_Pleiotropy_Landscape.pdf`
- Top 18 共享区间锚点效应方向热图与完整矩阵：
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Pleiotropy_Effect_Direction_Heatmap.png`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Pleiotropy_Effect_Direction_Heatmap.pdf`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv`
- 表型 Pearson 相关矩阵、配对样本量与热图
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Phenotype_40Traits_Pearson_N.tsv`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_40Traits_Pheno_Correlation_Heatmap.png`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Phenotype_40Traits_Pearson_Corr.tsv`

## 03_Star_Locus_DeepDive_Panels（模块三：明星基因三联精细定位图，共 {m3_cnt} 组）
- 包含 {m3_novel_cnt} 个参考库未匹配的候选记录（`02_Novel_*`）与 {m3_known_cnt} 个参考库匹配记录（`01_Known_*`）的“局部曼哈顿(SuSiE PIP) + GFF3 外显子/错义突变 + 籼粳亚群基因型箱线图”三联图：
  - 清单：`{s13_dir}/03_Star_Locus_DeepDive_Panels/DeepDive_Panels_Manifest.tsv`
  - 图片：`{s13_dir}/03_Star_Locus_DeepDive_Panels/*.png` 与 `*.pdf`

## 04_Subpop_Evolution_and_Pyramiding（模块四：籼粳分化与优异等位育种聚合）
- {n_fst} 个通过频率过滤的 Tier 1/2（共 {n_t12} 个）主峰位点籼稻 vs 粳稻等位频率与 Wright's $F_{{ST}}$ 分化表及散点图：
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Subpop_Allele_Differentiation_Indica_vs_Japonica.tsv`
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Fig_Indica_Japonica_Allele_Freq_Scatter.png`
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Fig_Indica_Japonica_Allele_Freq_Scatter.pdf`
- 6 大核心育种性状群体内描述性优异等位基因累加效应图、5 折方向/斜率 CV 审计表、926 份种质聚合评分表及 Top 20 骨干亲本榜：
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Fig_Elite_Allele_Pyramiding_Accumulation.png`
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Fig_Elite_Allele_Pyramiding_Accumulation.pdf`
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Pyramiding_5Fold_CV_Audit.tsv`
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Elite_Allele_Pyramiding_926Accessions.tsv`
  - `{s13_dir}/04_Subpop_Evolution_and_Pyramiding/Top20_Elite_Breeding_Parents_Per_Trait.tsv`

## 05_Integrated_Tables_and_Excel（模块五归档：已知基因回标与新基因筛选全表）
- `{s13_dir}/05_Integrated_Tables_and_Excel/Rice946_GWAS_40Traits_Integration_{tag}.xlsx`
- `{s13_dir}/05_Integrated_Tables_and_Excel/INTEGRATION_SUMMARY_REPORT.md`
- `{s13_dir}/05_Integrated_Tables_and_Excel/00_All40_Traits_Overview.tsv` ~ `04_Pleiotropic_QTL_Hotspots.tsv`

- `{s13_dir}/05_Integrated_Tables_and_Excel/ALL40_Tier_Robustness.{tag}.tsv`

## 06_Paper_Ready_Delivery（模块六：投稿级附表 S1–S6 + 中英文 Methods 初稿）
- 投稿级 6-Sheet 附表 Excel：`{supp_xlsx}`
- 自动填参中英文材料与方法初稿：`{s13_dir}/06_Paper_Ready_Delivery/Methods_Draft_CN_and_EN.md`
""".format(tag=tag, s13_dir=s13_dir, m1_cnt=m1_cnt, m3_cnt=m3_cnt, m3_novel_cnt=m3_novel_cnt, m3_known_cnt=m3_known_cnt, n_fst=n_fst, n_t12=n_t12, supp_xlsx=supp_xlsx)
    (out_m6 / "Stage13_Delivery_Index.md").write_text(idx_md, encoding="utf-8")
    print("[Stage13 Part3] Paper-ready Tables S1-S6, CN/EN Methods, and Delivery Index complete.")


if __name__ == "__main__":
    main()
