"""Bilingual methods for the analysis actually selected in the source batch."""

from workflow.gapit import hd_threshold
from workflow.models import SINGLE_LOCUS, V48_SOURCES, V49_SOURCES, VERSION
from workflow.scripts.stage09.variance_profile import MAX_SWEEPS, PROFILE_TOL, SCORE_LIMIT, STABLE_SWEEPS
from workflow.scripts.stage11.missingness import MIN_CALL_RATE, MIN_FLANK_DP, FLANK_BP


def scans(batch, rows):
    c = batch.cfg
    qc = batch.qc
    models = c["models"]
    single = ", ".join(k for k in SINGLE_LOCUS if models[k])
    sparse = qc["panel30k_snps"]
    cn = [
        "每个定量性状独立分析。根据材料编号与 FAM 对齐，保留有观测的材料。成对完整记录中有至少 3 对且相同率 >50%，或 |r|>0.99 时提示复核。共同观测不足 20 份或相关系数不可估计时另行提示。标出零值、可能的数字缺失码和超出三倍四分位距外界的值，不自动改写。只能检查本次提交并选入的列。",
        f"单标记模型包括 {single}。GEMMA 采用 {c['gemma']['mode']} 模式和全基因组亲缘矩阵。GEMMA 与 rMVP MLM 使用主成分协变量。单标记提示阈值为 P < {qc['sugg_p']:.9g}。",
    ]
    en = [
        "Quantitative traits were aligned by FAM identifier and analyzed separately using observed phenotypes. Pairwise checks flagged exact agreement above 50% for at least three shared observations or |r|>0.99. Fewer than 20 pairs and undefined correlations were reported separately. Zeros, possible numeric missing codes and values beyond the outer three-IQR fences were flagged without editing data. Checks cover only selected input columns.",
        f"Single-marker models were {single}. GEMMA used {c['gemma']['mode']} mode and genome-wide kinship. GEMMA and rMVP MLM included principal components. The single-marker suggestive threshold was P < {qc['sugg_p']:.9g}.",
    ]
    if "panel_dir" in c:
        cn.append(
            "复用已质控的面板及其结构、协变量和亲缘矩阵。本批未重复执行基因型质控或结构推断，具体制备条件须查阅面板记录。"
        )
        en.append(
            "An existing QC panel, population assignments, covariates and kinship were reused. Genotype filtering and structure inference were performed upstream. Panel preparation details require the original panel record."
        )
    else:
        q = c["qc"]
        cn.append(
            f"本批从 VCF 建立面板，配置的最大位点缺失率为 {q['variant_max_missing']}，最低 MAF 为 {q['variant_min_maf']}，最低少数纯合子数为 {q['variant_min_hom_minor']}。"
        )
        en.append(
            f"Panel construction from VCF used a maximum locus missing fraction of {q['variant_max_missing']}, minimum MAF of {q['variant_min_maf']} and minimum minor homozygote count of {q['variant_min_hom_minor']}."
        )
    if models["rmvp_farmcpu"]:
        cn.append("rMVP FarmCPU 使用全密度面板和该面板的 Bonferroni 阈值。")
        en.append("rMVP FarmCPU used the full marker panel and its Bonferroni threshold.")
    if c.get("pipeline_version",VERSION) in V48_SOURCES and (models["blink"] or models["mlmm"]):
        p = hd_threshold(qc)
        n = qc["panel_hd_snps"]
        w, step, r2 = (qc["panel_hd_ld_" + k] for k in ("window", "step", "r2"))
        cn.append(f"GAPIT 4.1.0 使用 PLINK 按基因型剪枝得到的 {n:,} 个标记，窗口 {w} 个标记，步长 {step}，r² 上限 {r2}。先排除有表型材料中实测剂量不足两类的标记，再按全体面板各标记均值填补缺失剂量，使用外部主成分。按排除前标记数计算 Bonferroni 阈值为 P < {p:.9g}。")
        en.append(f"GAPIT 4.1.0 used {n:,} markers after genotype-only PLINK pruning (window {w} markers, step {step}, r² limit {r2}). Markers without two observed dosage classes among phenotyped samples were excluded before mean imputation across the panel. External PCs were used. The Bonferroni cutoff based on the original pruned marker count was P < {p:.9g}.")
        if models["blink"]:
            cn.append("BLINK 使用 Kansas 主扫描。")
            en.append("BLINK used the Kansas primary scan.")
        if models["mlmm"]:
            cn.append("MLMM 调用 mlmm_cof，使用 Stage03 全基因组亲缘矩阵，按有表型材料同时截取矩阵两维。前向最多加 9 个标记，随后反向剔除。仅将最小 extBIC 模型入选且 P 值过线的标记计入共识。模型选择后的 P 值仅作候选筛选。")
            en.append("MLMM used mlmm_cof with the Stage03 genome-wide kinship restricted to observed samples on both axes. Up to nine forward additions were followed by backward removal. Consensus required selection by minimum extBIC and a P value below the panel cutoff. Post-selection P values were used for prioritization.")
    elif models["blink"]:
        p = float(qc.get("bonf_alpha", 0.05)) / sparse
        cn.append(f"GAPIT BLINK 采用 Kansas 主扫描、{sparse:,} 个稀疏标记和 P < {p:.9g}。")
        en.append(f"The GAPIT BLINK Kansas primary scan used {sparse:,} sparse markers and P < {p:.9g}.")
    if models["blupmrllm"]:
        cutoff = c["blupmrllm"]["cri_lod"]
        cn.append(f"BLUPmrMLM 使用 {sparse:,} 个稀疏标记。仅方差拟合收敛且 LOD ≥ {cutoff} 的结果可进入共识。")
        en.append(
            f"BLUPmrMLM used {sparse:,} sparse markers. Eligibility required convergence of the variance fit and LOD ≥ {cutoff}."
        )
    if models["remmax"]:
        r = c["remmax"]
        cn.append(
            f"REMMAX 互作另表报告。配置的筛查阈值为 {r['p_cut']}，FDR 水平为 {r['fdr_alpha']}，探索阈值为 {r['exploratory_p']}。无法确认收敛的互作不可判定。"
        )
        en.append(
            f"REMMAX interaction settings used a screening cutoff of {r['p_cut']}, FDR level {r['fdr_alpha']} and exploratory threshold {r['exploratory_p']}. Fits lacking convergence evidence were treated as unavailable."
        )
    if models.get("bpea"):
        cn.append(f"BPEA 的初筛 P 阈值为 {c['bpea']['p1']}。")
        en.append(f"BPEA used an initial P threshold of {c['bpea']['p1']}.")
    if models["fast3_qtn"]:
        f = c["fast3"]
        params = f"svpal={f['svpal']}, svrad={f['svrad']}, LOD ≥ {f['svmlod']}"
        cn.append(
            f"Fast3VmrMLM 3.0 单性状 QTN 在全密度面板上使用中心化表型和截距模型，{params}。输入方差 ≤0.1 时软件使用秩逆正态变换。"
        )
        en.append(
            f"Single-trait Fast3VmrMLM 3.0 QTN used centered phenotypes and an intercept on the full panel, with {params}. The software applies a rank inverse-normal transform at input variance ≤0.1."
        )
        if f["calibration"] == "full":
            changed = sum(r["Fast3_Scale_Change"] == "YES" for r in rows)
            cn.append(
                f"全量方差比校准按 BIM 顺序分块，每块最多 16,384 个标记，另在染色体边界分割。按标记类别汇总可估计标记，预估阶段的停止次数不作全量校准限额。HE 回退、默认遗传力或非有限方差比对应的命中只作诊断。正式扫描结束后固定变换、材料、亲缘矩阵与种子，在原尺度、SD=1 和 SD=10 下重新比较 AI 空模型。所选性状有 {changed} 项求解状态改变。G/(E+G) 仅对收敛的配对计算报告，不用于替换正式拟合。"
            )
            en.append(
                f"Full variance-ratio calibration pooled estimable markers by class in BIM order, in blocks of at most 16,384 markers split at chromosome boundaries. The pilot stopping rule did not limit these blocks. HE fallback, substituted heritability or nonfinite variance ratios restricted calls to diagnostic use. After scanning, AI null models were compared at the original scale, SD=1 and SD=10, holding the transformation, sample set, kinship and seed fixed. Solver status changed for {changed} selected traits. G/(E+G) was reported only for converged probes and never replaced the formal fit."
            )
        else:
            cn.append("原生抽样校准仅供方法对照，未执行全量校准和尺度复核。")
            en.append("The native sampling control omitted full calibration and post-scan scale probes.")
    return "\n\n".join(cn), "\n\n".join(en)


def fine_mapping(batch, rows):
    f = batch.cfg["finemapping"]
    runs = f"{sum(int(r['SuSiE_Converged']) for r in rows)}/{sum(int(r['SuSiE_Windows']) for r in rows)}"
    specs = (
        f"L={f['L']}, coverage={f['coverage']}, purity={f['purity']}, "
        f"MAF ≥ {f['min_maf']}, meansq={f['meansq']}, method={f['method']}"
    )
    cn = f"SuSiE-inf 设置为 {specs}。所选性状收敛窗口数/窗口总数为 {runs}。"
    en = f"SuSiE-inf used {specs}. Converged/total windows for selected traits were {runs}."
    if batch.mode == "matched":
        cn += "核对 GEMMA 空模型样本和方差后，通过 I + (vg/ve)K 的 Cholesky 分解白化表型、基因型及协变量，用 QR 投影移除协变量，再从同一批标准化残差计算 z 和 LD。"
        en += " After checking GEMMA null samples and variances, we whitened phenotype, genotype and covariates by Cholesky factorization of I + (vg/ve)K. QR projection removed covariates before computing z and LD from the same standardized residuals."
    else:
        cn += f"采用 {f['susie_source_model']} 的 Wald z 与原始 LD 对照。"
        en += f" The comparison used {f['susie_source_model']} Wald z and unadjusted LD."
    if f["solver"] == "profile":
        cn += (
            f"方差分量采用一维剖面似然求解。逐效应后验概率、边际 PIP 及缩放方差分量的最大变化均连续 {STABLE_SWEEPS} 轮 < {PROFILE_TOL} 才接受收敛，"
            f"最多 {MAX_SWEEPS} 轮。投影梯度超过 {SCORE_LIMIT} 或求解器报警的窗口不计入正式评分。"
        )
        en += (
            f" Variance components used a one-dimensional profile likelihood. Convergence required maximum changes in per-effect probabilities, marginal PIP and scaled variance components below {PROFILE_TOL} "
            f"for {STABLE_SWEEPS} successive sweeps, with a limit of {MAX_SWEEPS}. A projected score above {SCORE_LIMIT} or a solver warning precluded formal scoring."
        )
    else:
        cn += "原方法对照沿用软件的收敛标志，PIP 容差 1e-3，先尝试 100 轮，未收敛再尝试 300 轮。"
        en += " The original solver control used the software convergence flag with PIP tolerance 1e-3, first allowing 100 sweeps and then 300 when needed."
    return cn, en


def evidence(batch):
    c = batch.cfg
    cc, g = c["consensus"], c["gene_prioritization"]
    m = batch.identity["study_wide_n_traits"]
    primary = cc["study_wide_primary_model"]
    strict = max(0.8, cc["tier1_min_lead_r2"])
    cutoff = cc["qc_max_interchr_r2"]
    if c["models"]["fast3_qtn"]:
        fast3_cn = "去掉 Fast3 重新建区的重叠关系另列，多对多重叠不代表复现。"
        fast3_en = "Rebuilding without Fast3 was analyzed separately. Many-to-many overlap does not establish replication."
    else:
        fast3_cn = "本批未启用 Fast3，移除该模型的对照不提供额外证据。"
        fast3_en = "Fast3 was disabled. Its omission provides no additional evidence."
    cn = (
        f"单标记 Bonferroni 命中、在 ±{cc['seed_pad_bp']:,} bp 内获得至少两个单标记模型支持的提示性命中，以及可用的多标记命中参与建区。"
        f"要求全体和有表型的材料中少数纯合子均不少于 {cc['qc_min_hom_minor']} 份。研究范围标记单列报告，以 {primary} 的 Bonferroni 阈值再除以 {m}。"
        "一级需通过质控，且直接支持代表位点的单标记模型中至少一个达到 Bonferroni 或至少两个达到有效检验数阈值，同时至少一个多标记模型支持或至少三个单标记模型达到 Bonferroni。"
        "区域符合一级而直接支持不足时降为二级。其他通过质控的区域如有一个 Bonferroni 命中、两个有效检验数命中、两类模型共同支持或至少两个多标记模型支持，也列为二级。其余为三级。"
        f"固定区域、代表和质控后，分别将直接支持门槛提高或保持至 r² ≥ {strict}，逐一移除参与模型，并改用有表型材料的 LD 复核。{fast3_cn}"
        f"正式跨染色体检查使用有单标记 Bonferroni 支持的合格代表，警告线为 r² ≥ {cutoff}。补充检查依次使用可估计的正式参照、有效检验数参照、{primary} 在其余各染色体的最小 P 位点。"
        "按全体材料中最大 r² 选取对照，再在有表型材料和面板记录的各亚群复核同一对位点。补充结果不改变等级。"
    )
    en = (
        f"Single-marker Bonferroni hits, suggestive hits supported by at least two single-marker models within ±{cc['seed_pad_bp']:,} bp, and eligible multi-locus hits seeded intervals. "
        f"At least {cc['qc_min_hom_minor']} minor homozygotes were required in both the panel and phenotyped subset. A separate study flag compared {primary} P with the Bonferroni threshold divided by {m}. "
        "Tier 1 required passing QC and direct support from at least one Bonferroni or two effective-test single-marker models, plus one multi-locus model or three Bonferroni single-marker models. "
        "Regional Tier 1 evidence with insufficient direct support was assigned Tier 2. Other QC-passing regions entered Tier 2 with one Bonferroni hit, two effective-test models, both model classes, or two multi-locus models. Remaining signals were Tier 3. "
        f"With regions, representatives and QC fixed, we separately tested a minimum r² of {strict}, omitted each contributing model and substituted LD from phenotyped samples. {fast3_en} "
        f"Formal inter-chromosome checks used eligible representatives with single-marker Bonferroni support and flagged r² ≥ {cutoff}. Supplemental checks took the first estimable pool among formal, effective-test and per-chromosome minimum {primary} P references outside the target chromosome. "
        "The maximum panel r² pair was rechecked in phenotyped samples and recorded subgroups without changing tiers."
    )
    mag = c["magma"]
    limit = g["top_genes_per_qtl"]
    use_rp = c["models"].get("ricepilaf", True)
    window = f"{int(g['gene_up_bp']) // 1000}/{int(g['gene_down_bp']) // 1000} kb"
    version = c.get("pipeline_version", VERSION)
    if version in V49_SOURCES:
        cn_rule = "按含上下游扩展的基因区间中点距内部切口的净距选定单一收敛主窗，并记录不同窗口的第一维判定差异。"
        en_rule = ("A single converged window was selected by the extended gene interval midpoint's interior-cut clearance. "
                   "Disagreements in dimension one were flagged separately.")
    elif version == "4.8.1":
        cn_rule = "从收敛且有可用位点的窗口中，按第一维是否得分、可信集成员资格和最大 PIP 依次优先选择一个证据窗口。"
        en_rule = ("A single evidence-ranked window was selected among converged windows with data, "
                   "prioritizing dimension-one support, credible-set membership and then maximum PIP.")
    else:
        cn_rule = "跨收敛窗口汇总基因范围内的位点，分别取最大 PIP 及是否有任一位点进入可信集。"
        en_rule = ("Variants in each gene interval were pooled across converged windows. "
                   "Maximum PIP and any credible-set membership were evaluated separately.")
    tie_cn = "再按基因编号排序" if version in V49_SOURCES else "保留原始录入次序"
    tie_en = "by gene ID" if version in V49_SOURCES else "in input order"
    dims = 4 if use_rp else 3
    criteria = (f"PIP ≥ {g['dim1_pip_min']}, MAGMA P < {g['dim2_magma_p_max']}, "
                f"rMVP MLM P < {g['dim3_mlm_p_max']}")
    if use_rp:
        criteria += f", RicePilaf rank ≤ {g['dim4_ricepilaf_top_n']} & score ≥ {g['dim4_ricepilaf_min_score']}"
    cn += (f"\n\nMAGMA 使用 {mag['source_model']} 的 P 值，执行方式为 {mag['mode']}，上下游窗口为 {window}。"
           f"{'' if use_rp else '本批未启用 RicePilaf。'}非转座元件基因按 {dims} 项证据等权计分（0–{dims} 分）。"
           f"判据为 {criteria}。{cn_rule}可信集成员也可获得第一维分数。第三项限 SnpEff 高或中等影响变异。"
           f"按总分、可用 PIP、MAGMA P{'、RicePilaf 分数' if use_rp else ''}排序。仍并列时{tie_cn}，每区间最多选 {limit} 个。")
    en += (f"\n\nMAGMA used {mag['source_model']} P values in {mag['mode']} mode with {window} upstream/downstream windows. "
           f"{'Non-transposon' if use_rp else 'With RicePilaf disabled, non-transposon'} genes received one point per dimension "
           f"(0–{dims} points) under {criteria}. {en_rule} Credible-set membership also qualified for dimension one. "
           "Dimension three required a high- or moderate-impact SnpEff variant. Genes were ordered by total points, "
           f"eligible PIP, MAGMA P{', RicePilaf score' if use_rp else ''}. Remaining ties were resolved {tie_en}, retaining up to {limit} per interval.")
    if c["models"]["remmax"]:
        if version == "4.8.1" or version in V49_SOURCES:
            cn += " 收敛模型中仅 Bonferroni 命中计为正式互作，BH 命中仅作探索性报告。"
            en += " Only Bonferroni hits in converged fits counted as interactions. BH hits were exploratory."
        else:
            cn += " 原批次的互作标记接受收敛模型中通过 Bonferroni 或 BH 的互作对。"
            en += " The source batch flagged pairs passing Bonferroni or BH in converged fits."
    return cn, en


def haplotypes(batch):
    g = batch.cfg["gene_prioritization"]
    depth, miss, minimum = g["untyped_dp_cut"], g["untyped_miss_cut"], g["min_hap_samples"]
    cn_dp = (
        f"有效判型位点的样本平均深度门槛为 {depth:g}，深度不全的材料不作完整判型。"
        if depth
        else "本批未按深度过滤。"
    )
    en_dp = (
        f"Mean sample depth at called sites had to reach {depth:g}, with complete depth records."
        if depth
        else "Depth filtering was disabled."
    )
    grid = "0, 0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95"
    root = batch.coverage[0]
    valid = sum(int(r["N_Estimable"]) for r in batch.coverage)
    if root["Correction_Scope"] == "COMPLETE":
        cn_scope = f"研究计划已齐，BH_Planned 对计划内 {root['M_Planned']} 项候选检验统一校正。"
        en_scope = (
            f"The complete plan allowed BH_Planned adjustment across {root['M_Planned']} candidate tests."
        )
    else:
        cn_scope = "本批不能单独完成计划范围校正，BH_Planned 留空。跨批汇总时须覆盖研究计划中的全部性状。"
        en_scope = (
            "BH_Planned was unavailable in this batch. Cross-batch adjustment requires every planned trait."
        )
    cn = (
        f"单倍型基于原始 VCF 基因体记录。没有变异记录才扩展至上下游区域。无判型或缺失率 > {miss:g} 归入未分型。{cn_dp}"
        f"正式 Q+K 检验仅含有观测的完整纯合单倍型，每组至少 {minimum} 份，至少两组且合计不少于 15 份。调整截距和主成分，按完整设计的似然从 ({grid}) 选择 h²，以 h²K+(1−h²)I 为协方差形状。"
        "以近似 Wald F 检验整个单倍型项，分子自由度为组数减一，分母为人数减设计秩。部分共线或不可估计的检验记为 NA。"
        f"未分型与其余可评估材料另作 Q+K 比较，排除深度缺失和无变异状态。原始 P < 0.05 或未分型占有表型材料 >10% 时，按亚群和高覆盖子集复核。"
        f"高覆盖要求面板判型率 ≥ {MIN_CALL_RATE} 且基因两侧各 {FLANK_BP:,} bp 内有记录的平均 FORMAT/DP 均 ≥ {MIN_FLANK_DP}。计入零深度，未记录不补零。"
        "子集比较保留同样的单倍型组并另算相应全体参照。另取全体频数最高的两个常见组，给出未经协变量调整的 B−A 均值差和 Welch 95% 区间，供描述。低深度不能证明基因缺失。"
        f"\n\nStage11 按性状对可估计的主检验作 Benjamini–Hochberg 校正。Stage13 从原始 Q+K P 重新计算 BH_Batch，纳入全批 {root['M_Batch']} 项，其中 {valid} 项可估计。不可估计项计入分母且保留 NA。{cn_scope}"
        "复核子集不进入正式校正。候选在发现群体中再次检验，可能有选择偏倚。未命中参考库不等于首次发现。候选排序不能代替独立验证。"
    )
    en = (
        f"Haplotypes used gene-body records in the raw VCF, extending into flanks only in the absence of records. No calls or a missing fraction > {miss:g} defined untyped samples. {en_dp} "
        f"Formal Q+K tests required complete homozygotes with observations, ≥{minimum} per group, ≥2 groups and ≥15 total. With intercept and PCs included, full-design likelihood selected h² from ({grid}) for covariance proportional to h²K+(1−h²)I. "
        "An approximate omnibus Wald F used group count minus one and sample count minus design rank as degrees of freedom. Aliased or unavailable tests remained NA. "
        "A separate Q+K comparison of untyped versus other evaluable samples omitted missing-depth and no-variant states. Raw P < 0.05 or >10% untyped among phenotyped samples triggered subgroup and high-coverage checks. "
        f"High coverage required panel call rate ≥ {MIN_CALL_RATE} and mean recorded FORMAT/DP ≥ {MIN_FLANK_DP} in each {FLANK_BP:,} bp flank. Observed zeros counted and missing depths were left missing. "
        "Each subset was compared with a full-sample fit on the same retained groups. For the two most frequent common haplotypes, unadjusted B−A mean differences and Welch 95% intervals were descriptive. Low depth cannot establish a deletion. "
        f"\n\nStage 11 applied Benjamini–Hochberg adjustment to estimable main tests within each trait. Stage 13 recomputed BH_Batch from raw Q+K P values over {root['M_Batch']} batch tests, {valid} estimable. Unavailable tests counted in the denominator and remained NA. {en_scope} "
        "Diagnostic subsets were excluded. Retesting in the discovery panel is subject to selection bias. Catalog absence does not establish novelty. Ranking requires independent validation."
    )
    return cn, en


def analysis_details(batch, rows):
    sections = [scans(batch, rows), evidence(batch), fine_mapping(batch, rows), haplotypes(batch)]
    return tuple("\n\n".join(parts) for parts in zip(*sections, strict=True))
