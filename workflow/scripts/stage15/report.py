"""Build a relative file index and traceable bilingual methods from the completed batch."""
from collections import defaultdict
from html import escape
from urllib.parse import quote

from workflow.models import REVIEW_SOURCES, SIGNAL_SOURCES, VERSION
from workflow.tables import table
from workflow.scripts.stage13.candidate_review import COVERAGE
from workflow.scripts.stage09.split_checks import FIELDS as SPLIT_FIELDS, read_split
from .evidence import CANDIDATE_FIELDS, KNOWN_FIELDS
from .population import EFFECT_COLUMNS, REGION_COLUMNS
from .peaks import PEAK_FIELDS
from .style import MODEL, write_tsv
from .workbook import workbook


def overview(batch, atlas):
    rows = []
    for t in atlas.opts.traits:
        ph = batch.audit["phenotype_qc_by_trait"][t]
        coverage = next(r for r in batch.coverage if r["Trait"] == t)
        row = dict(Trait=t, Label=atlas.title(t), Category=atlas.meta.get(t, {}).get("Category", ""),
                   Family=atlas.family(t), Direction=atlas.direction(t), Batch_Index=batch.names.index(t)+1,
                   Observed=ph["n_valid"], Missing=len(batch.samples)-ph["n_valid"], Source=ph["source_type"],
                   H2=batch.audit.get("heritability_by_trait", {}).get(t), H2_Status=ph.get("H2_status", "NA"),
                   **batch.summaries[t])
        row.update(coverage)
        for model, data in batch.scans[t].items():
            row.update({model+"_"+k: v for k, v in data.items()})
        rows.append(row)
    return rows


def selection_book(dest, qc_rows, contents):
    """One row per selected trait. Keep separate model peaks distinct from unique regions."""
    peaks = [r for ev in contents for r in ev.peaks if r["Status"] == "OK"]
    per_trait = defaultdict(list)
    for r in peaks:
        per_trait[r["Trait"]].append(r["QTL_ID"])
    overview_rows = []
    for r in qc_rows:
        ids = per_trait[r["Trait"]]
        overview_rows.append(dict(r, N_Model_Peaks=len(ids), N_Regions_With_Peak=len(set(ids))))
    workbook(dest/"00_Selected_Traits_QTL_Summary.xlsx",
             [("01_Selected_Traits_Overview", list(overview_rows[0]), overview_rows),
              ("02_Plotted_Tier_QTL_Peaks", PEAK_FIELDS, peaks)])


def scope_text(coverage, selected):
    row = coverage[0]
    return (f"本次选用 {selected} 列 · Stage08 校正范围 {row['Stage08_N_Traits']} 个性状 · "
            f"Stage13 {row['Correction_Scope']} · 已纳入 {row['Included_Traits']}/{row['Planned_Traits']} 个计划性状 · "
            f"M_Batch={row['M_Batch']} · M_Planned={row['M_Planned']}")


def supplement(batch, opts, qc_rows, known, candidates, effects, freq, top, folder, regions):
    known_fields, candidate_fields = KNOWN_FIELDS, CANDIDATE_FIELDS
    if getattr(batch, "reviews", None) is not None:
        from .reviews import annotate, diagnostic_tables
        known_fields,known = annotate(batch.reviews,KNOWN_FIELDS,known,"MSUID")
        candidate_fields,candidates = annotate(batch.reviews,CANDIDATE_FIELDS,candidates,"Gene_ID")
        checks = diagnostic_tables(batch.reviews,opts.traits)
        for name,columns,rows in checks:
            write_tsv(folder/"Diagnostics"/(name+".tsv"),columns,rows)
        workbook(folder/"Diagnostics"/"Sensitivity_Review.xlsx",checks)
    # Keep all candidates in S3 so the reader can see the original family and negative results.
    tables = [("Table_S1_Traits_QC", list(qc_rows[0]), qc_rows),
              ("Table_S2_Known_Genes", known_fields, known),
              ("Table_S3_Candidates", candidate_fields, candidates),
              ("Table_S4_Shared_Directions", EFFECT_COLUMNS, effects),
              ("Table_S5_Differentiation", *freq), ("Table_S6_Top20", *top)]
    for name, columns, rows in tables:
        write_tsv(folder/(name+".tsv"), columns, rows)
    workbook(folder/"Supplementary_Tables_S1_to_S6.xlsx", tables)
    write_tsv(folder/"Stage13_Correction_Scope.tsv", COVERAGE, batch.coverage)
    novel = [r for r in candidates if r["Priority_Class"] in ("Novel_Star_TierA", "Novel_Strong_TierB")]
    novel.sort(key=lambda r: (r["Priority_Class"], float(r["BH_Planned"]) if r["BH_Planned"] != "NA" else 2.,
                              -int(r["Evidence_Dimensions_Met"]), r["Trait"], r["QTL_ID"], r["Gene_ID"]))
    write_tsv(folder/"Catalog_Unmatched_A_B.tsv", candidate_fields, novel)
    workbook(folder/"Integrated_Evidence.xlsx", [
        ("Traits", list(qc_rows[0]), qc_rows), ("Catalog_Hits", known_fields, known),
        ("Catalog_Unmatched_A_B", candidate_fields, novel),
        ("Candidates", candidate_fields, candidates), ("Shared_Regions", REGION_COLUMNS, regions)])
    selected = [r for r in batch.master if r["Trait"] in opts.traits]
    write_tsv(folder/"Consensus_All_Tiers.tsv", batch.master_fields, selected)
    if batch.cfg["pipeline_version"] in SIGNAL_SOURCES and batch.cfg["models"]["conditional_lmm"]:
        comparisons = []
        tiers = batch.cfg["finemapping"].get("conditional_tiers", ["Tier 1", "Tier 2"])
        for t in opts.traits:
            path = batch.base(t)/"Stage09_FineMapping_Audit/conditional/split_signal_conditional.tsv"
            local = [r for r in selected if r["Trait"] == t]
            rows = read_split(path, local, tiers, batch.values[t].count())
            comparisons.extend(dict(Trait=t, **r) for r in rows)
        write_tsv(folder/"Split_Signal_Conditional.tsv", ["Trait", *SPLIT_FIELDS], comparisons)


def methods(batch, atlas, qc_rows):
    opts = atlas.opts
    qc = batch.qc
    env = batch.preflight
    versions = env.get("container_tools", {})
    tools = []
    for k in ("bcftools", "plink", "gemma", "magma", "snpEff", "admixture"):
        if k in versions:
            tools.append(" ".join(str(versions[k]).split()).split(" by ")[0].strip("* "))
    samples = ", ".join(f"{r['Trait']} (n={r['Observed']})" for r in qc_rows)
    model = MODEL[opts.model]
    settings = ", ".join(batch.identity["enabled_models"])
    diagnostic = ", ".join(f"{r['Trait']} ({r['Fast3_Withheld_LOD']}, {r['Fast3_Notes']})" for r in qc_rows
                           if r.get("Fast3_Evidence") == "DIAGNOSTIC_ONLY")
    note_cn = note_en = ""
    if any(r.get("Fast3_Null") == "AI_CHECKED" for r in qc_rows):
        note_cn = "Fast3 的 AI-REML 使用每轮更新前保存的方差分量核对收敛，阈值为 0.02，最多 20 轮。"
        note_en = ("Fast3 AI-REML convergence was checked against a separate copy of the previous variance "
                   "components at each iteration, using a tolerance of 0.02 and a limit of 20 iterations. ")
    if any(r.get("Fast3_Screen") == "native_serial_blocks" for r in qc_rows):
        note_cn += "Fast3 使用原生串行函数分块扫描，缺失率上限为 0.15，最小等位基因计数为 0.5。按全基因组顺序合并后统一筛选。"
        note_en += ("The native serial Fast3 kernel screened marker blocks with a maximum missing rate of 0.15 "
                    "and a minimum allele count of 0.5. Selection was applied once in genome-wide marker order. ")
    if diagnostic:
        note_cn += f"以下表型的 Fast3 命中仅供诊断，未参与区间和分级。括号内列出命中数和拟合提示。{diagnostic}。"
        note_en += (f"Fast3 calls were excluded from interval construction and tier assignment for "
                   f"{diagnostic}. Parentheses give the number of withheld calls and fit flags.")
    scope = scope_text(batch.coverage, len(qc_rows))
    pc = batch.cfg["structure"]["pca_num_pcs"]
    fine_cn = ("精细定位在同一 GEMMA 零模型下调整表型和基因型，使用配套的 z 统计量和 LD。"
               if batch.mode == "matched" else "此对照批次使用 Wald z 和未调整的 LD，精细定位对输入方式可能敏感。")
    fine_en = ("Fine mapping used matched scores and LD after adjusting both phenotypes and genotypes under the same GEMMA null model."
               if batch.mode == "matched" else "This comparison batch paired Wald z statistics with unadjusted LD. Posterior estimates may be sensitive to that choice.")
    split_cn = split_en = ""
    sides_cn, sides_en = "左右各扩展 10 kb", "extended by 10 kb on each side"
    if batch.cfg["pipeline_version"] in SIGNAL_SOURCES:
        cc = batch.cfg["consensus"]
        pad, gap = cc["seed_pad_bp"], cc["merge_gap_bp"]
        ld, vote = cc.get("samechr_high_ld_r2", 0.30), cc["tier1_min_lead_r2"]
        split_cn = (f"种子位点向两侧各扩展 {pad:,} bp，合并间距不超过 {gap:,} bp 的区间。"
                    f"相邻种子相隔超过 {pad:,} bp 时，只有跨界所有种子对在全体与有表型材料中的 r² 均可计算且小于 {ld} 才能拆分。"
                    f"保留指定区间与跨界的 BPEA 区间。每个模型各提名一个主峰，优先选与最多模型主峰直接连锁（全体 r² ≥ {vote}）的代表。"
                    f"并列时依次比较相同位点提名数、主模型 {cc['study_wide_primary_model']}、P 值和统计量。"
                    "固定代表优先。Rep_P 只属于代表位点，Min_P 是本区间最小值。局部信号不能证明存在独立因果变异。")
        split_en = (f"Seeds were padded by {pad:,} bp on each side and intervals up to {gap:,} bp apart were merged. "
                    f"Gaps between seeds greater than {pad:,} bp were split only when every cross-gap seed pair had "
                    f"measurable r² below {ld} in both the panel and phenotyped subset. Fixed regions and crossing BPEA "
                    f"intervals were preserved. Unless fixed, the representative maximized direct agreement (panel r² ≥ {vote}) "
                    "among one lead per model. Exact nominations, the primary model, P and test statistic broke ties. "
                    "Rep_P is marker-specific and Min_P is the interval minimum. Separation does not establish independent causes.")
        if batch.cfg["models"]["conditional_lmm"]:
            split_cn += "含条件分析目标的拆分区间另做双向 GEMMA 复核，比较另一侧同一代表位点的条件前后 P 值，仅供诊断。"
            split_en += " For split parents with an eligible child, reciprocal GEMMA checks compared the same target marker before and after conditioning, for diagnosis only."
        sides_cn = "向外各扩展 10 kb，拆分的内侧边界不扩展"
        sides_en = "extended by 10 kb on each side except at internal split boundaries"
    expanded_cn = expanded_en = ""
    if batch.cfg["pipeline_version"] in REVIEW_SOURCES:
        from .methods import analysis_details
        details_cn,details_en = analysis_details(batch, qc_rows)
        expanded_cn = "\n\n"+details_cn
        expanded_en = "\n\n"+details_en
    return f"""# 材料与方法初稿 / Methods draft

{batch.run.name} · v{batch.cfg['pipeline_version']} → Stage15 v{VERSION} · {batch.tag}

{scope}

## 材料与分析

本次选用 {len(qc_rows)} 个表型列，原批次有 {len(batch.names)} 列。样本面板经质控后包含 {qc['n_samples']:,} 份材料和 {qc['n_snps_M']:,} 个 SNP。各表型的有效人数为 {samples}。各模型实际检验位点数、基因组膨胀因子、警告和遗传力状态见表 S1。分析配置使用 {pc} 个主成分。各软件实际启用情况以本批记录为准。{note_cn}

曼哈顿图的主模型为 {model}。Bonferroni 阈值为 {qc['bonf_p']:.9g}，按 {qc['m_eff']:,} 个有效检验计算的参考线为 {qc['p_eff']:.9g}。主图沿用 Stage08 的分级，在每个区间{sides_cn}，分别选取对应模型中 P 值最小的位点。已知基因文字考虑区间两侧各 50 kb，表 S2 要求区间重叠或该基因列入本区间的 Stage11 表。邻近关系不证明因果。背景点在 −log₁₀(P) 低于 3.5 时按显示网格去重，统计量和高峰使用全部有效记录。

{split_cn}\n\n{fine_cn} 仅使用收敛窗口的后验值。图中的 LD 为面板内两个位点同时有分型的材料上计算的剂量相关系数平方。单倍型图使用 Stage11 的分组均值与标准误，Q+K 检验和多重校正沿用 Stage13 交付。只画部分性状时保留原检验范围。BH_Planned 缺失时不能声称通过计划范围校正。{expanded_cn}

共享区间由同一染色体间隔不超过 100 kb 的一级和二级区间合并，至少涉及两个性状。选取 Min_P 最小的区间，用该区间的代表位点作锚点，以 BIM A1 为效应等位基因。共享区域内涉及的性状检验数用于 Bonferroni 校正。共享和同向只描述当前样本。表型相关性使用成对完整记录。高低极端组、分层秩和检验、分化、剂量评分及可选标记比较均为探索性结果。

累加评分在同一条染色体上选相距至少 1 Mb 的代表位点，最多 10 个，要求至少 70% 有分型。五折验证仅复核方向与斜率，位点发现使用了整组材料。未声明育种方向的性状按数值升高作描述性计分，不输出 Top20 优异材料榜单亦不计入综合得分。组合计数只使用完整分型。表 S5 按位点比较所有合格组对，每组至少 20 份有分型的材料。缺少亚种标签时采用 ADMIXTURE 亚群。

## Analysis and visualization

The QC panel comprised {qc['n_samples']:,} accessions and {qc['n_snps_M']:,} SNPs. Observations per selected trait were {samples}. The configuration specified {pc} principal components. Model-specific marker counts and QC are reported in S1. {note_en} The primary display uses {model}, with Bonferroni and effective-test reference P values of {qc['bonf_p']:.9g} and {qc['p_eff']:.9g}. Each symbol indicates the minimum model P value within a consensus interval {sides_en}. Only the display background below −log₁₀(P) of 3.5 was thinned. Gene labels use a 50 kb flank. Table S2 requires interval overlap or Stage11 membership.

{split_en}\n\n{fine_en} Only converged window posteriors were used. Local LD is squared dosage correlation using pairwise-complete panel genotypes. Haplotype panels show group means and standard errors. Q+K tests and the study-wide candidate correction retain the original Stage13 family. A missing BH_Planned value provides no study-level conclusion.{expanded_en}

Tier 1/2 intervals separated by at most 100 kb on a chromosome were merged and retained if shared across traits. The representative of the lowest Min_P interval was used as the anchor. rMVP MLM effects are reported relative to BIM A1 with Bonferroni correction over planned region–trait comparisons. Phenotype correlations use pairwise-complete observations. Shared signals cannot distinguish linkage from pleiotropy.

Descriptive scores used at most ten representatives separated by at least 1 Mb on each chromosome, requiring calls at ≥70% of loci. Five-fold evaluation assessed direction and slope after full-panel discovery. With no declared breeding direction, scores describe increasing values and are omitted from Top20 parent tables and composite rankings. Stack counts require all genotypes. All eligible group pairs were compared at each marker, requiring at least 20 calls per group. ADMIXTURE groups were used when subspecies labels were absent. Subgroup, marker and stacking comparisons are exploratory.

## 本批记录 / Run details

- Models  {settings}
- Software  {' · '.join(tools)}
- Seed  {batch.cfg['random_seed']}
- SuSiE input  {batch.mode}
- LD anchor for automatic windows  {opts.locus_anchor}
- Requested modules  {', '.join(opts.plots)}
"""


def locus_warnings(dest):
    warnings = []
    for path in sorted((dest/"05_Locus_DeepDive_Packs").glob("*/Loci.tsv")):
        _, rows = table(path, ["Peaks_Differ", "Lead_In_QTL", "Status"])
        diff = sum(r["Peaks_Differ"] == "True" for r in rows)
        outside = sum(r["Lead_In_QTL"] == "False" for r in rows)
        missing = sum(r["Status"] == "NO_MARKER" for r in rows)
        partial = sum(r.get("SnpEff_Coverage_50kb") == "PARTIAL" for r in rows)
        absent = sum(r.get("SnpEff_Coverage_50kb") == "NONE" for r in rows)
        if partial or absent:
            warnings.append(f"{path.parent.name} · LD 参照点两侧各 50 kb 内，SnpEff 注释覆盖不全 {partial} 个，"
                            f"未覆盖 {absent} 个。空表无法排除功能变异。")
        if diff or outside or missing:
            warnings.append(f"{path.parent.name} · 局部峰与模型峰不同 {diff} 个，LD 参照点在区间外 {outside} 个，"
                            f"无可用位点 {missing} 个。位置和参照规则见 Loci.tsv。")
    return warnings


def fit_warnings(trait, row):
    from workflow.fast3 import NOTICES, diagnostic_message, null_message
    warnings = []
    if row["Fast3_Null"] in ("HE_NATIVE", "HE_AFTER_AI", "NATIVE_CONTROL"):
        info = dict(decision=row["Fast3_Null"], rounds=row["Fast3_AI_Rounds"],
                    change=row["Fast3_AI_Change"], status=row["Fast3_AI_Status"])
        warnings.append(f"{trait} · Fast3 · " + null_message(info))
    if row["Fast3_Evidence"] == "DIAGNOSTIC_ONLY":
        warnings.append(f"{trait} · Fast3 · DIAGNOSTIC_ONLY · " + diagnostic_message(row["Fast3_Withheld_LOD"]))
    for note in row["Fast3_Notes"].split(","):
        if note not in ("NONE_REPORTED", "DISABLED"):
            warnings.append(f"{trait} · Fast3 · {note} · {NOTICES[note]}")
    if row["Fast3_Pilot_Notes"] != "NONE_REPORTED":
        warnings.append(f"{trait} · Fast3 原抽样方差比未用于扫描。预估提示 {row['Fast3_Pilot_Notes']}")
    return warnings


def index(batch, atlas, qc_rows, dest):
    opts = atlas.opts
    scope = scope_text(batch.coverage, len(qc_rows))
    warnings = locus_warnings(dest)
    if not atlas.has_subspecies:
        warnings.append("没有可用的亚种注释。分化分析采用 ADMIXTURE 分组，每对亚群在该位点均需至少 20 份有效分型。")
    unknown_hubs = sum(r.get("REMMAX_Hub_Warn") == "NOT_RECORDED" for r in qc_rows)
    if unknown_hubs:
        warnings.append(f"源批次有 {unknown_hubs} 个所选性状未记录 REMMAX BH 集中度。不能据此判断是否存在高频互作位点，详见 S1。")
    if not atlas.known:
        warnings.append("没有已知基因参考表，未分类为新基因。")
    if batch.coverage[0]["Correction_Scope"] != "COMPLETE":
        warnings.append("计划内候选校正未完成。BH_Planned 为空，合并全部计划批次后再作判读。")
    if any(r["Direction"] == "increasing" for r in qc_rows):
        warnings.append("未声明育种方向的性状仅按数值升高作描述性计分，不进入 Top20_Accessions、Table_S6_Top20 或 Composite_Score。可通过 --trait-meta、--higher 或 --lower 声明方向。")
    if batch.mode != "matched":
        warnings.append("本批为 Wald 对照模式。请和配套计算分开解读。")
    for t in opts.traits:
        for m, values in batch.scans[t].items():
            notes = []
            if values["Count_Match"] != "PASS":
                notes.append(f"WARN_COUNT(invalid={values['N_Invalid']})")
            if values["Lambda_Gate"] != "PASS":
                notes.append(f"WARN_LAMBDA(lambda={values['Lambda_GC']})")
            if notes:
                warnings.append(f"{t} · {m} · {' / '.join(notes)}")
        summary = batch.summaries[t]
        if summary.get("REMMAX_Hub_Warn") == "Yes":
            warnings.append(f"{t} · REMMAX BH 存在 Hub 膨胀提示（{summary.get('REMMAX_Top_Hub')} 占 {summary.get('REMMAX_Top_Hub_Share', 0)*100:.1f}%），BH 仅作探索性参考。")
        warnings.extend(fit_warnings(t, summary))
        if summary.get("Fast3_Scale_Change")=="YES":
            warnings.append(f"{t} · Fast3 在配对尺度对照下出现不同的求解状态。正式计算沿用原尺度，详见 S1。")
        if summary.get("Review_Pairs") or summary.get("Review_Cells"):
            warnings.append(f"{t} · 全批有 {summary['Review_Pairs']} 个相关列对和 {summary['Review_Cells']} 个测量值需核实，见 Stage02。")
        if summary.get("Missingness_Review"):
            warnings.append(f"{t} · {summary['Missingness_Review']} 项单倍型检验触发缺失复核。详见 Stage11。")
        if summary.get("LD_Not_Tested") or summary.get("LD_High_Supplement"):
            warnings.append(f"{t} · 正式跨染色体 LD 未测 {summary['LD_Not_Tested']} 项，补充参照高 LD {summary['LD_High_Supplement']} 项。"
                            "背景参照只作复核，不能替代正式显著锚点。")
        if summary["Fast3_Lost"] != "NA" and (summary["Fast3_Lost"] or summary["Fast3_Changed"]):
            warnings.append(f"{t} · 移除 Fast3 后 {summary['Fast3_Lost']} 个原区间消失，"
                            f"{summary['Fast3_Changed']} 个区间变化。合计影响 {summary['Fast3_Tier12_Affected']} 个一、二级区间。")
        if batch.summaries[t]["SuSiE_Notes"] not in ("NONE_REPORTED", "NO_WINDOWS"):
            warnings.append(t+" · "+batch.summaries[t]["SuSiE_Notes"])
    records = [f"# {batch.run.name} · Stage15 v{VERSION}", "",
               f"Source v{batch.cfg['pipeline_version']} · {batch.tag} · SuSiE {batch.mode}", scope, "",
               f"Primary model {opts.model} · Comparison {', '.join(opts.compare_models)} · Tiers {opts.tiers}",
               f"Formats {', '.join(opts.formats)} · {opts.dpi} dpi · Y break {opts.y_break}",
               f"Automatic locus anchor {opts.locus_anchor} · Local window ±{opts.window_kb} kb",
               f"Modules {', '.join(opts.plots)}", "",
               "| Trait | Observed | Missing | Direction | Tier 1 | Tier 2 | Tier 3 |",
               "|---|---:|---:|---|---:|---:|---:|"]
    for r in qc_rows:
        records.append("| "+" | ".join(str(r[k]) for k in ("Trait", "Observed", "Missing", "Direction",
                                                            "Tier 1", "Tier 2", "Tier 3"))+" |")
    records.extend(["", "上表为完整批次中所选性状的分级计数。图中数量按绘图筛选及有无可用位点确定。", ""])
    records += ["- "+w for w in warnings]
    records += ["", "## 文件索引", ""]
    sections = defaultdict(list)
    for path in sorted(dest.rglob("*")):
        if path.is_file():
            rel = path.relative_to(dest).as_posix()
            sections[rel.split("/")[0]].append(rel)
    lines = ['<!doctype html><html lang="zh-CN"><meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width, initial-scale=1">',
             '<title>'+escape(batch.run.name)+' · Stage15</title>',
             '<style>body{font:16px/1.6 system-ui;margin:4vw auto;max-width:74rem;padding:0 2vw;color:#183d51}'
             'a{color:#006e72;text-decoration-thickness:1px;text-underline-offset:3px}summary{font-weight:650;'
             'cursor:pointer}details{padding:1em 0;border-top:1px solid #c4d9db}li{overflow-wrap:anywhere}'
             'p{color:#47627a}</style><body>', '<h1>'+escape(batch.run.name)+' · Stage15</h1>',
             '<p>'+escape(scope)+'</p><a href="00_Run_Manifest.md">批次和性状信息</a>']
    lines += ["<p>"+escape(w)+"</p>" for w in warnings]
    lines.append('<table><thead><tr><th>性状</th><th>有效样本</th><th>缺失</th>'
                 '<th>一级</th><th>二级</th><th>三级</th></tr></thead><tbody>')
    for row in qc_rows:
        lines.append('<tr>'+''.join('<td style="padding:3px 14px 3px 0">'+escape(str(row[key]))+'</td>'
                     for key in ("Label", "Observed", "Missing", "Tier 1", "Tier 2", "Tier 3"))+'</tr>')
    lines.append('</tbody></table><p>分级计数为所选性状的原始区间数。工作簿分别统计有峰的区间和各模型的绘图峰。</p>')
    for section, files in sections.items():
        if section == "00_Selected_Traits_QTL_Summary.xlsx":
            records.append(f"- [所选性状与绘图峰工作簿]({section})")
            lines.append(f'<p><a href="{section}">下载所选性状与绘图峰工作簿</a></p>')
            continue
        records.append(f"### {section}")
        lines.append("<details><summary>"+escape(section)+f" ({len(files)})</summary><ul>")
        for name in files:
            records.append(f"- [{name}]({quote(name)})")
            lines.append(f'<li><a href="{quote(name)}">{escape(name)}</a></li>')
        records.append("")
        lines.append("</ul></details>")
    lines.append("</body></html>")
    (dest/"00_Run_Manifest.md").write_text("\n".join(records)+"\n", encoding="utf-8")
    (dest/"00_Index.html").write_text("\n".join(lines)+"\n", encoding="utf-8")
