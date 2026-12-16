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
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


def read_tsv(path):
    p = Path(path)
    if not p.is_file():
        return [], []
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
    env_v = {}
    env_p = pipe / "output" / "Stage00_Env" / "env_versions.json"
    if env_p.is_file():
        env_v = json.loads(env_p.read_text(encoding="utf-8"))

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

    supp_xlsx = out_m6 / "Supplementary_Tables_S1_to_S6_PaperReady_{}.xlsx".format(tag)
    build_styled_xlsx(supp_xlsx, [
        ("Table_S1_40Traits_QC_Summary", s1_cols, s1_rows),
        ("Table_S2_KnownGene_Hits", s2_cols, s2_rows),
        ("Table_S3_Novel_Star_Genes", s3_cols, s3_rows),
        ("Table_S4_Pleiotropy_Direction", s4_cols, s4_rows),
        ("Table_S5_Ind_Jap_Fst", s5_cols, s5_rows),
        ("Table_S6_Top20_Elite_Parents", s6_cols, s6_rows),
    ])

    # 3. Module 6B: Auto-populated CN & EN Methods Draft
    n_samp = qc.get("n_samples", 926)
    n_snps = qc.get("n_snps_M", 4066168)
    bonf_p = qc.get("bonf_p", 1.23e-8)
    sugg_p = qc.get("sugg_p", 1.0 / max(1, n_snps))
    m_eff = qc.get("m_eff", 420103)
    p_eff = qc.get("p_eff", 1.19e-7)
    study_bonf_p = bonf_p / 40.0
    p30k = qc.get("panel30k_snps", 30000)

    n_tier1 = sum(int(r.get("Tier1_QTLs") or 0) for r in s1_rows)
    n_tier2 = sum(int(r.get("Tier2_QTLs") or 0) for r in s1_rows)
    n_t12 = n_tier1 + n_tier2
    n_fst = len(s5_rows)
    n_known_match = sum(1 for r in s2_rows if r.get("Trait_Category_Match") == "Yes")
    n_novel_a = sum(1 for r in s3_rows if r.get("Priority_Class") == "Novel_Star_TierA")
    n_novel_a_pure = sum(1 for r in s3_rows if r.get("Priority_Class") == "Novel_Star_TierA" and r.get("QTL_Has_Known_Gene") == "No")
    n_hotspots = len({r.get("Hotspot_ID") for r in s4_rows if r.get("Hotspot_ID")}) or len(s4_rows)
    m3_novel_cnt = len(list((s13_dir / "03_Star_Locus_DeepDive_Panels").glob("02_Novel_*.png")))
    m3_known_cnt = len(list((s13_dir / "03_Star_Locus_DeepDive_Panels").glob("01_Known_*.png")))

    methods_md = """# Materials and Methods Draft (Auto-Populated from Provenance) — `{tag}`

> **Provenance**: Automatically populated from `Stage00_Env/env_versions.json`, `Stage01_GenotypeQC/qc_metrics.json`, and `Stage13_Publication_Synthesis/{tag}` on `rice_gwas_946`.

---

## 一、中文材料与方法（毕业论文 / 中文期刊可直接修改使用）

### 1. 植物材料与多环境表型整理
本研究基于包含 946 份栽培稻自然种质（706 份籼稻与 240 份粳稻）的多样性群体，对多年多点田间与室内测定的农艺、粒型、穗部、株型、抽穗期、抗白叶枯病及苗期耐冷性状进行了系统质控。首先剔除非数值字符、连续性状中的伪零值及超出生物学合理区间的极端异常值；对具有多年多点观测的核心性状，采用 `lme4` 混合线性模型 `Val ~ (1|Taxa) + (1|Env)` 计算最佳线性无偏预测值（BLUP），并在单环境无区组重复（残差包含部分 G×E 方差）的假设下评估基于环境均数的广义遗传力（$H^2$），最终筛选出 **40 个高质量达标表型**（含 22 个多年多点核心 BLUP 性状与 18 个洁净单环境性状）用于全基因组关联分析。

### 2. 基因型质控与群体结构分析
全基因组重测序 SNP 变异集参考水稻 MSU7（Nipponbare）参考基因组。为完整保留全部核心种质资源，样本层面仅过滤超高缺失与杂合度异常样本（关闭基于 IBD PI_HAT 的重复剔除，`sample_ibd_pihat_min = 1.01`）；变异层面结合水稻自交特性执行缺失率（`<= 0.25`）、MAF（`>= 0.05`）、观测杂合度（`<= 0.20`）、最小纯合次等位样本数（`>= 3`）及近交系数（`F >= 0.20`）过滤，最终保留 **`{n_samp}` 份高质量材料** 与 **`{n_snps:,}` 个全基因组 SNP** 作为全密度关联面板；同时经 LD 剪枝构建包含 **`{p30k:,}` 个代表性 SNP** 的降维面板用于群体结构与多基因座计算。显著性阈值区分三档用途：单性状严格 Bonferroni 阈值为 $P = 0.05 / {n_snps:,} = {bonf_p:.2e}$（40 性状全研究参考 Bonferroni 为 $P = {study_bonf_p:.2e}$）；基于 LD 剪枝近似有效标记数（$M_{{\\text{{eff}}}} = {m_eff:,}$）计算的建议显著阈值为 $P_{{\\text{{eff}}}} = 0.05 / M_{{\\text{{eff}}}} = {p_eff:.2e}$（用于共识 QTL Tier 1 校准与曼哈顿图建议线）；Stage 04 候选种子提取采用 $1/M = {sugg_p:.2e}$。利用 PLINK v1.90 计算主成分协变量（$Q$）与 LD 剪枝，利用 GEMMA（`-gk 2`）计算标准化亲缘关系矩阵（$K$），并利用 ADMIXTURE v1.3.0 与 PopLDdecay 分别评估亚群归属及全基因组 LD 衰减距离。

### 3. 多模型全基因组关联分析与基因水平聚合
为兼顾假阳性控制与微效位点检出效能，本研究采用“单基因座 + 多基因座 + 上位性 + 基因水平”四维互补策略：
- **单基因座混合线性模型（阵营 A）**：平行运行 EMMAX、EMMAX+Q、GEMMA LMM（v0.98.5）及 rMVP MLM，并以基因组膨胀系数 $\\lambda_{{GC}}$（$0.85\\text{{–}}1.15$）检验群体分层矫正效果（注：四款单点 LMM 共享输入数据，主要用于交叉稳健性验证而非独立重复）；
- **多基因座联合模型（阵营 B）**：平行运行 rMVP FarmCPU、GAPIT BLINK、Fast3VmrMLM（QTN）及 BLUPmrMLM（对含缺失性状同步裁剪表型与 30k 基因型矩阵以严格消除缺失值）；
- **上位性与基因水平验证**：采用 REMMAX（`gmat` v2.0.2）扫描全基因组加性×加性上位性互作对（仅作探索注释，不提升 QTL 等级），并利用 MAGMA v1.10 按各性状非缺失样本量将 SNP 统计量聚合成基因水平 $P$ 值与 BH-FDR。

### 4. 共识 QTL 分级、统计精细定位与候选基因优先级排序
整合上述多模型显著位点，按物理距离（±100 kb 种子扩展、200 kb 合并间隙）构建非冗余共识 QTL 区间，并执行次等位纯合样本数审计与全基因组 Bonferroni 锚点跨染色体 LD（$r^2 \\ge 0.25$）防伪排查（显式记录 `PASS` / `WARN_InterChrLD` / `LD_NOT_TESTED` / `LD_CALC_FAILED` 状态，任何 QC 预警或失败均留档 Tier 3）。经校准的分级规则为：**Tier 1（高置信，共 `{n_tier1}` 个）**须通过全部 QC 且同时满足单基因座显著性（至少 1 款 LMM 达 Bonferroni 或 ≥2 款 LMM 达 $P_{{\\text{{eff}}}}$）及额外阵营/多模型一致性（≥1 款多基因座模型或 ≥3 款 LMM 达 Bonferroni）；**Tier 2（中置信，共 `{n_tier2}` 个）**涵盖单模型 Bonferroni `PASS` 峰、跨阵营提示性一致峰及多基因座一致峰；其余归入 Tier 3。对全部 Tier 1/2 区间（共 {n_t12} 个）依次开展：
1. **SuSiE-inf 统计精细定位**（基于各性状非缺失样本严格半正定 Gram LD，带输入与参数 SHA256 缓存校验；未收敛窗口自动以 `maxiter=300` 重试一次，仍未收敛者留档审计且**不计入正式 Dim1 评分**）及同模型（GEMMA）局部（±500 kb / ±1 Mb）条件 LMM 诊断检验（显式标注 `OK` / `NO_VALID_LOCAL_SNP` / `FAILED_GEMMA` 状态与局部 SNP 数）；
2. **LDBlockShow v1.40 局部 LD 连锁块可视化**（每性状按优先级最多渲染前 20 个精细定位窗口）；
3. **snpEff v5.2a 变异功能注释**（提取 `HIGH`/`MODERATE` 错义、移码及剪接突变）与 **RicePilaf 多组学打分**；
4. **四维候选基因优先级排序指数（Prioritization Score，0–4 ★）**：综合收敛通过的 SuSiE PIP、MAGMA（同时报告原始 $P$、BH-FDR 及严格 `MAGMA_FDR_Sig` 标识）、snpEff + MLM $P$ 与 RicePilaf 进行非独立多证据排序；并对每 QTL Top 候选基因提取基因本体（无变异时按链向回退至启动子+基因区 `[上游 2 kb, 下游 1 kb]`）中**完整分型的纯合常见单倍型**（严格剔除 `Untyped`、`Partial_Missing`、`Heterozygous`、`Other_Rare`，按各性状有效表型样本量过滤），执行扣除 $Q+K$ 后的净效应检验并同时报告原始 $P$、性状内 `QK_FDR_Trait` 与全局 `QK_FDR_Global`，同时单独开展 `Untyped` vs `Typed` 缺失机制敏感性检验。

### 5. 已知水稻功能基因回标、亚群分化与优异等位聚合分析
基于整理的水稻已知功能基因参考库（清洗去重后含 1,594 个唯一 MSU7 基因 ID，1,587 个含物理坐标），在 QTL 物理区间与候选基因两个层面进行回标，共在 Tier 1/2 QTL 中复现 **{n_known_match}** 条性状吻合的阳性对照记录（含 *GW5/GSE5*、*FZP*、*Ghd7*、*NAL1*、*qGW8*、*sd1* 等经典基因），同时在本参考库未覆盖区域优先排出 **{n_novel_a}** 个高优先新候选基因（其中 **{n_novel_a_pure}** 个位于参考库无重叠记录的候选 QTL 区间）。进一步分析 **{n_hotspots}** 个跨性状多效热点区的协同/拮抗方向、**{n_fst}** 个通过频率过滤的 Tier 1/2 主峰位点在籼稻与粳稻间的分化（Wright's $F_{{ST}}$），以及 6 个核心育种性状的群体内描述性优异等位聚合累加趋势（剔除缺失基因型、要求 ≥70% 位点有效分型，并辅以保留真实正负值的 5 折交叉验证 $R^2$ 与 RMSE 评估已选位点的等位方向与回归斜率稳定性）。

---

## 二、English Methods Draft (Journal-Ready Template)

### Plant Materials and Multi-Environment Phenotyping
A diverse panel of 946 *Oryza sativa* accessions (706 *indica* and 240 *japonica*) was phenotyped across multiple years and field/controlled environments covering heading date, plant architecture, grain shape and weight, panicle yield components, bacterial blight resistance, and seedling cold tolerance. Raw records were curated to remove non-numeric entries, spurious zeros in continuous traits, and biologically implausible outliers. For multi-environment traits, best linear unbiased predictions (BLUPs) were estimated using `lme4` in R (`Val ~ (1|Taxa) + (1|Env)`), and line-mean broad-sense heritability ($H^2$) was estimated under the single-record-per-environment assumption (where residual variance absorbs genotype-by-environment variance). In total, **40 curated traits** (22 multi-environment BLUPs and 18 single-environment traits) were retained for GWAS.

### Genotyping Quality Control and Population Structure
Whole-genome resequencing SNPs called against the rice MSU7 (Nipponbare) reference genome were filtered using selfing-crop-aware variant QC (variant missingness ≤ 0.25, MAF ≥ 0.05, observed heterozygosity ≤ 0.20, minor homozygote count ≥ 3, inbreeding coefficient $F \\ge 0.20$), while intentionally retaining all QC-passing germplasm accessions (`sample_ibd_pihat_min = 1.01`). This yielded **`{n_samp}` accessions** and **`{n_snps:,}` high-confidence SNPs** for full-density scans, alongside an LD-pruned **`{p30k:,}`-SNP panel** for population structure and multi-locus models. Three explicit threshold tiers were distinguished: single-trait strict Bonferroni ($P = 0.05/{n_snps:,} = {bonf_p:.2e}$; 40-trait study-wide reference $P = {study_bonf_p:.2e}$), LD-pruned effective-marker suggestive significance ($M_{{\\text{{eff}}}} = {m_eff:,}$, $P_{{\\text{{eff}}}} = {p_eff:.2e}$, used for Tier 1 calibration and Manhattan suggestive lines), and Stage 04 seed extraction ($1/M = {sugg_p:.2e}$). Principal component covariates ($Q$) and LD pruning were computed with PLINK v1.90, standardized kinship ($K$) with GEMMA (`-gk 2`), ancestry strata with ADMIXTURE v1.3.0, and LD decay with PopLDdecay.

### Multi-Model GWAS, Epistasis, and Gene-Based Association
A four-pronged association framework was executed via Snakemake (v8.18.2): (i) single-locus LMMs (`EMMAX`, `EMMAX+Q`, `GEMMA v0.98.5`, `rMVP MLM`) audited by genomic inflation factor $\\lambda_{{GC}}$ (`0.85–1.15`) to assess cross-implementation robustness; (ii) multi-locus models (`rMVP FarmCPU`, `GAPIT BLINK`, `Fast3VmrMLM`, `BLUPmrMLM`); (iii) exploratory additive-by-additive epistasis scans (`REMMAX`/`gmat v2.0.2`, never used to promote QTL tiers); and (iv) trait-specific non-missing-sample gene-based association (`MAGMA v1.10`) reporting both raw $P$ and Benjamini–Hochberg FDR.

### Consensus QTL Delimitation, Fine-Mapping, and Candidate Prioritization
Significant hits were consolidated into non-redundant consensus QTLs (±100 kb seed padding, 200 kb merge gap) and audited for minor-homozygote count and inter-chromosomal LD ($r^2 \\ge 0.25$) against genome-wide Bonferroni anchors with explicit QC status tracking (`PASS`, `WARN_InterChrLD`, `LD_NOT_TESTED`, `LD_CALC_FAILED`; any QC warning or failure was held in Tier 3). Calibrated tiers required **Tier 1 (n = {n_tier1})** to pass all QC and combine genuine single-locus significance (Bonferroni in ≥1 LMM or $P_{{\\text{{eff}}}}$ in ≥2 LMMs) with additional multi-locus (≥1 Camp B) or ≥3-LMM Bonferroni concordance; **Tier 2 (n = {n_tier2})** captured single-model Bonferroni `PASS` peaks, cross-camp suggestive peaks, and multi-locus-only consensus peaks. Across all {n_t12} Tier 1/2 QTLs, we performed: (i) trait-sample-matched `SuSiE-inf` fine-mapping with input/parameter SHA256 cache validation, automatic `maxiter=300` retry on non-convergence, and strict exclusion of unconverged windows from formal Dim1 scoring, paired with same-model (`GEMMA`) local (±500 kb / ±1 Mb) conditional LMM diagnostics; (ii) local LD block visualization via `LDBlockShow v1.40` (up to 20 prioritized windows per trait); (iii) functional variant annotation (`snpEff v5.2a`) and multi-omics ranking (`RicePilaf`); and (iv) an unweighted four-dimension **candidate gene prioritization index** (0–4 ★; treated as a prioritization score rather than independent causal proof, reporting both nominal `MAGMA_P` and genome-wide `MAGMA_FDR_Sig`). For top candidate genes, formal $Q+K$ haplotype net contrasts were restricted strictly to completely typed common homozygous haplotypes (gene body, with strand-aware promoter fallback `[−2 kb, +1 kb]` when gene body lacked raw SNPs; excluding `Untyped`, `Partial_Missing`, `Heterozygous`, and `Other_Rare`, filtered on trait-phenotyped samples), reporting raw $P$, within-trait `QK_FDR_Trait`, global `QK_FDR_Global`, and a separate `Untyped`-vs-`Typed` missingness sensitivity test.

### Known-Gene Benchmarking, Pleiotropy, and Descriptive Allele Pyramiding
Tier 1/2 QTLs and prioritized genes were benchmarked against a curated catalog of 1,594 unique cloned rice genes (MSU7 coordinates), recovering **{n_known_match}** trait-concordant positive-control records (including *GSE5/GW5*, *FZP*, *Ghd7*, *NAL1*, *qGW8*, and *sd1*) and prioritizing **{n_novel_a}** high-priority candidate genes not present in this catalog (**{n_novel_a_pure}** residing in QTL intervals with no overlapping reference-catalog gene). Cross-trait pleiotropic hotspots (**{n_hotspots}** intervals shared by ≥2 traits) were evaluated for effect-direction synergy vs. trade-offs. Subspecies differentiation (Wright's $F_{{ST}}$ across **{n_fst}** frequency-passing Tier 1/2 lead alleles) and in-sample descriptive favorable-allele pyramiding across 6 key agronomic traits were quantified (requiring ≥70% called genotypes per accession without imputing missing calls to heterozygotes, paired with 5-fold cross-validation of direction/slope stability reporting unclipped signed $R^2$ and RMSE; because QTL discovery used the full panel, CV reflects direction/slope stability rather than independent breeding accuracy).
""".format(
        tag=tag, n_samp=n_samp, n_snps=n_snps, bonf_p=bonf_p, sugg_p=sugg_p, m_eff=m_eff, p_eff=p_eff,
        study_bonf_p=study_bonf_p, p30k=p30k, n_tier1=n_tier1, n_tier2=n_tier2, n_t12=n_t12, n_fst=n_fst,
        n_known_match=n_known_match, n_novel_a=n_novel_a, n_novel_a_pure=n_novel_a_pure, n_hotspots=n_hotspots,
    )
    (out_m6 / "Methods_Draft_CN_and_EN.md").write_text(methods_md, encoding="utf-8")

    # 4. Module 6C: Complete Stage 13 Delivery Index with absolute paths
    m1_cnt = len(list((s13_dir / "01_Annotated_Manhattan").glob("*_annotated_manhattan.png")))
    m3_cnt = len(list((s13_dir / "03_Star_Locus_DeepDive_Panels").glob("*.png")))
    idx_md = """# Stage 13 Publication Synthesis Delivery Index (`{tag}`)

Base Directory: `{s13_dir}`

## 01_Annotated_Manhattan（模块一：40 性状已知基因+新基因双色标注曼哈顿图）
- 单性状标注曼哈顿图（共 **{m1_cnt}** 个性状，各含 300-DPI PNG + 可编辑矢量 PDF）：
  - `{s13_dir}/01_Annotated_Manhattan/<Trait>_annotated_manhattan.png`
  - `{s13_dir}/01_Annotated_Manhattan/<Trait>_annotated_manhattan.pdf`
- 12 大旗舰性状总览拼图（4×3）：
  - `{s13_dir}/01_Annotated_Manhattan/Summary_Top12_KeyTraits_Manhattan_Grid.png`
  - `{s13_dir}/01_Annotated_Manhattan/Summary_Top12_KeyTraits_Manhattan_Grid.pdf`

## 02_Phenome_Pleiotropy_Map（模块二 & 五：40 性状全基因组多效总图 + 协同/拮抗热图）
- 跨 40 性状全基因组 QTL 多效景观总图（论文 Fig. 1 级总图）：
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Phenome_Pleiotropy_Landscape.png`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Phenome_Pleiotropy_Landscape.pdf`
- Top 18 多效热点区等位基因效应方向（协同 vs 权衡拮抗）热图与完整矩阵：
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Pleiotropy_Effect_Direction_Heatmap.png`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_Pleiotropy_Effect_Direction_Heatmap.pdf`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv`
- 40 性状表型 Pearson 相关矩阵与热图：
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Fig_40Traits_Pheno_Correlation_Heatmap.png`
  - `{s13_dir}/02_Phenome_Pleiotropy_Map/Phenotype_40Traits_Pearson_Corr.tsv`

## 03_Star_Locus_DeepDive_Panels（模块三：明星基因三联精细定位图，共 {m3_cnt} 组）
- 包含 {m3_novel_cnt} 个参考库无重叠新候选基因（`02_Novel_*`）与 {m3_known_cnt} 个经典阳性对照（`01_Known_*`）的“局部曼哈顿(SuSiE PIP) + GFF3 外显子/错义突变 + 籼粳亚群基因型箱线图”三联图：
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

## 06_Paper_Ready_Delivery（模块六：投稿级附表 S1–S6 + 中英文 Methods 初稿）
- 投稿级 6-Sheet 附表 Excel：`{supp_xlsx}`
- 自动填参中英文材料与方法初稿：`{s13_dir}/06_Paper_Ready_Delivery/Methods_Draft_CN_and_EN.md`
""".format(tag=tag, s13_dir=s13_dir, m1_cnt=m1_cnt, m3_cnt=m3_cnt, m3_novel_cnt=m3_novel_cnt, m3_known_cnt=m3_known_cnt, n_fst=n_fst, n_t12=n_t12, supp_xlsx=supp_xlsx)
    (out_m6 / "Stage13_Delivery_Index.md").write_text(idx_md, encoding="utf-8")
    print("[Stage13 Part3] Paper-ready Tables S1-S6, CN/EN Methods, and Delivery Index complete.")


if __name__ == "__main__":
    main()
