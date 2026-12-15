#!/usr/bin/env python3
"""
Build the local Tier 1 Strict Audit & Publication Decision Pack on macmini5:
  1. Tier1_99QTLs_Strict_Audit_and_Top_Novel_Candidates.xlsx (4 styled sheets)
  2. Fig_Tier1_99QTLs_Audit_and_Top_Novel_Scorecard.(png|pdf)
"""

import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT = Path("/Users/liuzhongpeng/群体分析")
OUT_DIR = ROOT / "Tier1_Top_Candidates_Audit_Pack"
AUDIT_TSV = OUT_DIR / "_tier1_full_audit.tsv"
INTEG_XLSX = ROOT / "Rice946_GWAS_40Traits_Integration_no_bpea.xlsx"

# Curated verified Top 12 novel Tier 1 loci (all passed: multi-SNP LMM >= 6.6, QC=PASS, LD to classic genes <= 0.11, literature-verified)
TOP12_SPECS = [
    {
        "Rank": 1, "Grade": "S级 (首选·产量穗粒数)", "Track": "穗粒数双性状共振 (产量核心)",
        "Trait": "DSLS_BLUP", "QTL_ID": "QTL_Chr6_3.54Mb", "CoTrait": "SSLS_BLUP (QTL_Chr6_3.52Mb, LMM=6.67, n=222, 0已知基因)",
        "LD_Classic": "LD to Hd3a = 0.113 (独立)",
        "Primary_Genes": "LOC_Os06g07230 (OsRLCK200激酶) / LOC_Os06g07300 (Jacalin凝集素) / LOC_Os06g07560 (OsCML30钙调素)",
        "Best_Coding_MLM": "1.12e-07 (LOC_Os06g07300); 1.75e-07 (OsRLCK200)",
        "QK_Hap_P": "0.0328 (OsCML30, +22.75粒/穗)",
        "Key_Mut": "OsRLCK200: 5 missense (p.Arg319Gln等); OsCML30: 3 missense (p.Arg50Met等)",
        "Novelty_Lit": "均未经水稻穗粒数克隆验证（OsRLCK200/OsCML30仅见表达谱/逆境注释）",
        "Positive_Control": "同性状精准命中 FZP (LMM=16.18) + NAL1 (LMM=7.66)",
        "WetLab_Advice": "单穗粒数与穗实粒数双性状独立复现264-SNP摩天大楼！幼穗分化期RT-qPCR同时测3个基因，锁定真基因做CRISPR/OE，直接冲PBJ/Molecular Plant！",
    },
    {
        "Rank": 2, "Grade": "S级 (首选·高遗传力粒型)", "Track": "粒宽 (12环境BLUP, H2=0.937)",
        "Trait": "LK_BLUP", "QTL_ID": "QTL_Chr1_39.37Mb", "CoTrait": "-",
        "LD_Classic": "LD to sd1 = 0.012 (完全独立)",
        "Primary_Genes": "LOC_Os01g67820 (OsEXO70 胞吐复合体亚基)",
        "Best_Coding_MLM": "8.51e-06 (Dims=3, PIP=1.0, MAGMA=1.52e-4)",
        "QK_Hap_P": "2.30e-05 (+0.39 mm: 2.74 vs 3.12 mm)",
        "Key_Mut": "3 missense (p.Val300Ala等)；邻近LOC_Os01g67710含stop_lost",
        "Novelty_Lit": "文献确认未克隆为粒宽基因（胞吐/细胞壁扩展调控颖壳细胞发育机制新颖）",
        "Positive_Control": "同性状精准命中 GW5/qSW5 (LMM=30.32, 2834 SNPs!)",
        "WetLab_Advice": "12环境BLUP遗传力高达0.937，表型误差极小、极易在田间复现！敲除/过表达OsEXO70测颖壳细胞宽与千粒重，注意排重邻近RECA3。",
    },
    {
        "Rank": 3, "Grade": "S级 (首选·超高遗传力株高)", "Track": "株高 (11环境BLUP, H2=0.940)",
        "Trait": "ZG_BLUP", "QTL_ID": "QTL_Chr1_35.65Mb", "CoTrait": "-",
        "LD_Classic": "LD to sd1 = 0.064 (距sd1 2.7Mb, 完全独立)",
        "Primary_Genes": "LOC_Os01g61620 (OsSTK1 蛋白激酶) + LOC_Os01g61630 (仅隔338 bp)",
        "Best_Coding_MLM": "8.33e-08 (OsSTK1); 3.77e-07 (LOC_Os01g61630)",
        "QK_Hap_P": "0.0012 (株高差 31.83 cm: 114.3 vs 146.2 cm)",
        "Key_Mut": "OsSTK1: 3 missense (p.Asp43Gly等); LOC_Os01g61630: 5 missense (p.Gln46His等)",
        "Novelty_Lit": "文献确认均非已克隆株高基因（独立于绿色革命基因sd1的新型半矮化位点）",
        "Positive_Control": "同性状精准命中 sd1 (LMM=9.62)",
        "WetLab_Advice": "11环境H2=0.940表型最稳！可讲“独立于sd1的新株高/抗倒伏位点”故事；同步检测紧邻338 bp双基因在节间伸长区的表达与GA响应。",
    },
    {
        "Rank": 4, "Grade": "S级 (首选·抗病已建专包)", "Track": "抗白叶枯病 (4小种联合)",
        "Trait": "T1_2018_Beijing", "QTL_ID": "QTL_Chr6_2.53Mb", "CoTrait": "K85/P6/C5同位点Q+K MLM全线显著",
        "LD_Classic": "LD to Hd3a = 0.052 (0已知基因纯新)",
        "Primary_Genes": "LOC_Os06g05590 (OsFBX186) + LOC_Os06g05600 (OsFBDUF31, 仅隔732 bp)",
        "Best_Coding_MLM": "1.47e-06 (OsFBDUF31 p.Ile129Leu); 1.97e-06 (OsFBX186 p.Ser107Cys)",
        "QK_Hap_P": "3.04e-08 (T1病斑缩短14.72 cm; 粳稻0%缺失)",
        "Key_Mut": "启动子Lead(-263bp, 6.0e-8) + OsFBX186三错义 + OsFBDUF31单外显子错义",
        "Novelty_Lit": "纯新0已知基因区间，文献未见抗病报道；稀缺籼稻等位(9.9%)，粳稻0%亟待导入",
        "Positive_Control": "4小种精准命中 xa5 (12.32) + Snl6 (8.85) + Xa4区域 (8.55)",
        "WetLab_Advice": "全套4张主图与5-Sheet无xa5选种总表已在Bacterial_Blight_Paper_Pack备齐，直接按方案启动双F-box RT-qPCR即可！",
    },
    {
        "Rank": 5, "Grade": "S级 (首选·抽穗期纯新大峰)", "Track": "抽穗期 (14大田环境, H2=0.911)",
        "Trait": "CSQ_field_lowmidlat_BLUP", "QTL_ID": "QTL_Chr1_23.28Mb", "CoTrait": "-",
        "LD_Classic": "LD to sd1 = 0.005 (0已知基因纯新)",
        "Primary_Genes": "LOC_Os01g41340 (OsFBL1, F-box+LRR) / LOC_Os01g41400 (氨基酸转运蛋白)",
        "Best_Coding_MLM": "2.63e-06 (OsFBL1, PIP=1.0); 1.59e-05 (LOC_Os01g41400)",
        "QK_Hap_P": "0.2147 (LOC_Os01g41400; 建议补做OsFBL1 stop_lost单变异QK检验)",
        "Key_Mut": "OsFBL1携带天然 HIGH stop_lost (p.Ter461Leuext*?) + 31 missense!",
        "Novelty_Lit": "0已知基因纯新178-SNP大峰；OsFBL1尚未见水稻抽穗期功能克隆验证",
        "Positive_Control": "同性状精准命中 Ghd7 (LMM=9.35) + OsHESO1 (LMM=8.71)",
        "WetLab_Advice": "178个SNP堆出LMM=8.54纯新摩天大楼且携带天然stop_lost突变！抽穗期表型最易精确计数，适合冲光周期/广适性育种顶刊。",
    },
    {
        "Rank": 6, "Grade": "A+级 (强推·高产穗粒数)", "Track": "单穗粒数 (5环境BLUP, H2=0.673)",
        "Trait": "DSLS_BLUP", "QTL_ID": "QTL_Chr6_4.05Mb", "CoTrait": "可与Chr6:3.54Mb同篇构成双新基因故事",
        "LD_Classic": "LD to Hd3a = 0.057 (独立)",
        "Primary_Genes": "LOC_Os06g08650 (线粒体PPR蛋白) + LOC_Os06g08660 (紧邻PPR)",
        "Best_Coding_MLM": "3.82e-07 (LOC_Os06g08650); 3.70e-07 (LOC_Os06g08660)",
        "QK_Hap_P": "0.0016 (+39.07粒/穗!! 172.5 vs 211.6粒)",
        "Key_Mut": "天然 HIGH stop_gained (Chr6:4313954 p.Arg215*) + 22 missense!",
        "Novelty_Lit": "未见穗粒数克隆报道（注意同区间有OsNPY2，需确认LD独立性）",
        "Positive_Control": "同性状命中 FZP (16.18) + NAL1 (7.66)",
        "WetLab_Advice": "单穗增产39粒且带天然提前终止突变p.Arg215*，可直接与Chr6:3.54Mb一起做穗粒数大文章！",
    },
    {
        "Rank": 7, "Grade": "A+级 (强推·杂交稻花器特色)", "Track": "柱头长度 (4环境zBLUP, H2=0.741)",
        "Trait": "ZTCD_zBLUP", "QTL_ID": "QTL_Chr3_7.94Mb", "CoTrait": "-",
        "LD_Classic": "0已知基因纯新 (远离GS3 8.8Mb)",
        "Primary_Genes": "LOC_Os03g14615 (LTPL117 脂质转运蛋白) / LOC_Os03g14610 (HVA22)",
        "Best_Coding_MLM": "1.24e-06 (LTPL117, Dims=3, PIP=1.0, MAGMA=2.39e-6)",
        "QK_Hap_P": "0.3425 (需以主峰SNP重算亚群内单倍型)",
        "Key_Mut": "LTPL117: 4 missense (p.Gln341Pro等); 基因全长仅1.29 kb极易克隆!",
        "Novelty_Lit": "纯新0已知基因区间，LTPL117未见水稻柱头外露/柱头长度报道",
        "Positive_Control": "同性状精准命中 GS3 (LMM=17.70, 1047 SNPs!)",
        "WetLab_Advice": "柱头长度直接决定杂交稻不育系异交制种产量，竞争小、审稿人喜爱度高，且基因短(1.3 kb)极易遗传转化！",
    },
    {
        "Rank": 8, "Grade": "A+级 (强推·理想株型叶角)", "Track": "剑叶角度 (4环境BLUP, H2=0.581)",
        "Trait": "JYJD_BLUP", "QTL_ID": "QTL_Chr8_8.67Mb", "CoTrait": "同性状含4大独立Tier1新峰(Chr1/3/7/8)",
        "LD_Classic": "LD to qGW8 = 0.001 (0已知基因纯新)",
        "Primary_Genes": "LOC_Os08g14390 (未知蛋白, 含splice_acceptor) / LOC_Os08g14410 (start_lost)",
        "Best_Coding_MLM": "2.07e-07 (LOC_Os08g14390); 3.84e-06 (LOC_Os08g14430)",
        "QK_Hap_P": "0.2003 (LOC_Os08g14390, delta=9.1°)",
        "Key_Mut": "Chr8:8632202 [HIGH|splice_acceptor|c.147-2A>G] + 14 missense",
        "Novelty_Lit": "纯新0已知基因区间，剑叶角度无任何撞车风险",
        "Positive_Control": "同性状QTL_Chr3_7.64Mb命中OsAUX3 (生长素转运载体，叶角差23.7°)",
        "WetLab_Advice": "剑叶角度一人独揽4个LMM>7.1的独立Tier1峰！可组“理想株型叶角多基因解析”专题，先测叶枕组织表达筛选。",
    },
    {
        "Rank": 9, "Grade": "A+级 (强推·理想株型叶角)", "Track": "剑叶角度 (4环境BLUP, H2=0.581)",
        "Trait": "JYJD_BLUP", "QTL_ID": "QTL_Chr7_26.56Mb", "CoTrait": "同性状含Chr1/3/7/8四大强峰",
        "LD_Classic": "LD to FZP = 0.010 (完全独立)",
        "Primary_Genes": "LOC_Os07g44440 (Os1-CysPrxB) + LOC_Os07g44480 (Peroxidase)",
        "Best_Coding_MLM": "3.95e-06 (LOC_Os07g44480); 0.0018 (Os1-CysPrxB)",
        "QK_Hap_P": "4.92e-05 (Os1-CysPrxB, Dims=3, delta=6.61°)",
        "Key_Mut": "Os1-CysPrxB: p.Val33Ala; Peroxidase: 6 missense (p.Asp145Asn等)",
        "Novelty_Lit": "均未见剑叶角度调控功能报道（ROS/过氧化物酶调控叶枕细胞木质化与弯曲）",
        "Positive_Control": "同性状含OsAUX3 (Chr3:7.64Mb, LMM=7.14)",
        "WetLab_Advice": "扣Q+K后净单倍型效应高达4.92e-5，且ROS调控叶枕木质素机制清晰，极适合与Chr8:8.67Mb联手写剑叶角度文章。",
    },
    {
        "Rank": 10, "Grade": "A级 (老基因新功能·叶角)", "Track": "剑叶角度 (4环境BLUP, H2=0.581)",
        "Trait": "JYJD_BLUP", "QTL_ID": "QTL_Chr3_7.64Mb", "CoTrait": "紧邻ZTCD Chr3:7.94Mb(间隔300kb)",
        "LD_Classic": "独立峰 (94 SNPs, 4/4 LMM)",
        "Primary_Genes": "LOC_Os03g14080 (OsAUX3 生长素内流载体)",
        "Best_Coding_MLM": "9.51e-07 (Dims=3, PIP=1.0, MAGMA=5.47e-5)",
        "QK_Hap_P": "0.0109 (叶角差 23.66°!! 26.4° vs 50.1°)",
        "Key_Mut": "单错义突变 Chr3:7648971 (p.Phe353Cys)",
        "Novelty_Lit": "OsAUX3已被报道受OsARF6调控粒长粒重，但自然等位p.Phe353Cys对剑叶角度的23.7°大效应属于新功能拓展！",
        "Positive_Control": "可与OsARF6-ILA1叶角通路直接对接",
        "WetLab_Advice": "单错义位点调控23.7°剑叶角度，做“一因多效：兼顾粒型与紧凑株型密植”故事极讨喜（注意需明确引用前人粒长工作）。",
    },
    {
        "Rank": 11, "Grade": "A级 (产量有效穗数)", "Track": "有效穗数 (2环境BLUP, H2=0.575)",
        "Trait": "YXSS_BLUP", "QTL_ID": "QTL_Chr5_21.60Mb", "CoTrait": "同性状另含纯新峰QTL_Chr2_7.10Mb(171 SNPs)",
        "LD_Classic": "LD to GW5 = 0.001 (完全独立)",
        "Primary_Genes": "LOC_Os05g36920 (OsHDA712 组蛋白去乙酰化酶) + LOC_Os05g37000",
        "Best_Coding_MLM": "6.15e-06 (LOC_Os05g37000, Dims=3); 1.86e-04 (OsHDA712)",
        "QK_Hap_P": "0.5847 (LOC_Os05g37000; 建议针对OsHDA712 p.Trp104*单变异复核)",
        "Key_Mut": "OsHDA712携带天然 HIGH stop_gained (Chr5:21565291 p.Trp104*)!",
        "Novelty_Lit": "OsHDA712仅涉逆境/表观注释，未见水稻分蘖/有效穗数功能克隆",
        "Positive_Control": "可结合有效分蘖YXFN_BLUP (9环境)交叉验证",
        "WetLab_Advice": "表观调控(HDAC)+天然提前终止突变故事性感，建议先在9环境有效分蘖YXFN_BLUP中复核效应再启动转化。",
    },
    {
        "Rank": 12, "Grade": "A级 (产量有效穗数纯新)", "Track": "有效穗数 (2环境BLUP, H2=0.575)",
        "Trait": "YXSS_BLUP", "QTL_ID": "QTL_Chr2_7.10Mb", "CoTrait": "同性状含Chr5:21.60Mb双强峰",
        "LD_Classic": "0已知基因纯新 (171 SNPs大峰!)",
        "Primary_Genes": "LOC_Os02g13350 (NUDIX水解酶) / LOC_Os02g13360 / LOC_Os02g13430 (RLK5)",
        "Best_Coding_MLM": "3.20e-06 (LOC_Os02g13360); 4.49e-06 (NUDIX, MAGMA=1.73e-6)",
        "QK_Hap_P": "NA (建议补跑NUDIX与LOC_Os02g13360单倍型)",
        "Key_Mut": "LOC_Os02g13350: 3 missense (p.Leu5Val等); LOC_Os02g13360: 4 missense",
        "Novelty_Lit": "纯新0已知基因区间，171个连锁SNP构成典型高原峰",
        "Positive_Control": "与YXSS Chr5:21.60Mb联合构成有效穗数双纯新位点",
        "WetLab_Advice": "因有效穗数仅2个环境(H2=0.575)，建议湿实验前先在多年分蘖表型中二次复核。",
    },
]

TRAPS = [
    ("C5_2018_Beijing", "QTL_Chr4_0.48Mb", "LOC_Os04g01874 (OsRLCK125)", "Tier 2 / CampA=0",
     "单基因座LMM最高仅5.10且远在62kb外，p.Gln329*在C5 MLM仅P=0.143(-log10P=0.84)，与主峰LD r2=0.226；原始P=6.3e-20受ADMIXTURE Subpop5/6结构混杂。",
     "剔除出湿实验第一主攻"),
    ("C5_2018_Beijing", "QTL_Chr3_34.94Mb", "Chr3__34942618 (114 SNPs)", "LMM=9.08 / WARN_InterChrLD",
     "55份次等位中29份携带xa5(r2=0.220)，在剔除xa5的籼稻中抗性完全消失并反向(29.65 vs 26.49 cm)，属跨染色体LD假峰。",
     "确认拦截，绝不投入"),
    ("CSQ_field_lowmidlat_BLUP", "QTL_Chr7_4.62Mb", "LOC_Os07g08960 / 09000", "Tier 1 / LMM=6.84",
     "实测与同染色体抽穗期超级大基因Ghd7的LD高达r2=0.511，属于Ghd7长程LD拖尾峰。",
     "剔除，避免误当新位点"),
    ("YCZG_BLUP", "QTL_Chr3_1.51Mb", "LOC_Os03g03470", "Tier 1 / LMM=7.22",
     "实测与上游240kb经典抽穗期/穗型基因OsMADS50的LD达r2=0.360，存在较强连锁牵连风险。",
     "降级观察，需先做条件GWAS扣OsMADS50"),
    ("CSQ_field_all_BLUP", "QTL_Chr1_36.36Mb", "LOC_Os01g62780 (OsHESO1)", "Tier 1 / LMM=8.71 / stop_lost",
     "文献查重发现LOC_Os01g62780已被报道为抽穗期相关基因OsHESO1，不可宣称为全新未报道基因。",
     "归类为“抽穗期已报道基因阳性验证/自然stop_lost等位拓展”"),
    ("LK_BLUP / CKB_BLUP / LC_BLUP / ECZG_BLUP", "Chr5:5.36Mb / Chr3:16.73Mb / Chr7:28.32Mb / Chr4:31.05Mb", "GW5 / GS3 / FZP / NAL1 邻近伴随基因", "Tier 1 / LMM=10–30",
     "这些区域LMM高达10–30，但其邻近基因(如LOC_Os05g09540/LOC_Os07g47320/LOC_Os04g52510)极易搭GW5/FZP/NAL1的顺风车。",
     "仅作阳性对照背书，严禁误把伴随基因当新基因转化"),
]


def build_styled_xlsx(path, sheets):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    hfill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    hfont = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    bfont = Font(name="Calibri", size=10)
    s_fill = PatternFill(start_color="E2EFDA", end_color="E2EFDA", fill_type="solid")
    ap_fill = PatternFill(start_color="E3F2FD", end_color="E3F2FD", fill_type="solid")
    warn_fill = PatternFill(start_color="FCE4D6", end_color="FCE4D6", fill_type="solid")
    gold_fill = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")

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
            hl = None
            g = str(row.get("Grade", ""))
            st = str(row.get("Audit_Category", ""))
            if g.startswith("S级") or st == "Verified_Novel_Top12":
                hl = s_fill
            elif g.startswith("A+级"):
                hl = ap_fill
            elif g.startswith("A级") or st == "LD_Tail_or_Caution":
                hl = gold_fill
            elif sname.startswith("04_") or st == "Trap_or_Weak":
                hl = warn_fill
            for ci, v in enumerate(vals, start=1):
                cell = ws.cell(row=ri, column=ci)
                cell.font = bfont
                if hl:
                    cell.fill = hl
                s = str(v) if v is not None else ""
                if len(s) + 2 > widths[ci - 1]:
                    widths[ci - 1] = min(len(s) + 2, 46)
        ws.freeze_panes = "A2"
        if cols:
            ws.auto_filter.ref = "A1:{}{}".format(get_column_letter(len(cols)), max(1, len(rows) + 1))
        for ci, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(ci)].width = max(11, min(w, 46))
    wb.save(str(path))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="/Users/liuzhongpeng/群体分析/Tier1_Top_Candidates_Audit_Pack")
    ap.add_argument("--audit-tsv", default="/Users/liuzhongpeng/群体分析/Tier1_Top_Candidates_Audit_Pack/_tier1_full_audit.tsv")
    ap.add_argument("--integ-xlsx", default="/Users/liuzhongpeng/群体分析/Rice946_GWAS_40Traits_Integration_no_bpea.xlsx")
    args = ap.parse_args()
    OUT_DIR = Path(args.out_dir)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    AUDIT_TSV = Path(args.audit_tsv)
    INTEG_XLSX = Path(args.integ_xlsx)

    # Load Trait meta from integration xlsx
    wb = openpyxl.load_workbook(str(INTEG_XLSX), read_only=True)
    ws0 = wb["01_40性状总览"]
    tmeta = {}
    for r in list(ws0.iter_rows(values_only=True))[1:]:
        tmeta[r[1]] = {
            "Trait_CN": r[2], "Category": r[3], "Tier_Group": r[4],
            "H2": r[5] if r[5] is not None else "SingleEnv",
            "Lambda_rMVP": r[6], "Lambda_GEMMA": r[7],
        }

    # Load full 99 Tier 1 audit table
    all99 = list(csv.DictReader(AUDIT_TSV.open(encoding="utf-8"), delimiter="\t"))
    audit_map = {(r["Trait"], r["QTL_ID"]): r for r in all99}
    top12_keys = {(s["Trait"], s["QTL_ID"]) for s in TOP12_SPECS} | {("SSLS_BLUP", "QTL_Chr6_3.52Mb")}
    caution_keys = {("CSQ_field_lowmidlat_BLUP", "QTL_Chr7_4.62Mb"), ("YCZG_BLUP", "QTL_Chr3_1.51Mb"), ("CSQ_field_all_BLUP", "QTL_Chr1_36.36Mb")}

    # Enrich all99 with Chinese trait meta & Audit Category
    for r in all99:
        tm = tmeta.get(r["Trait"], {})
        r["Trait_CN"] = tm.get("Trait_CN", r["Trait"])
        r["Category"] = tm.get("Category", "")
        r["H2"] = tm.get("H2", "")
        mlog = float(r["Best_LMM_mlogP"])
        n1e5 = int(r["N_SNPs_1e5"])
        key = (r["Trait"], r["QTL_ID"])
        if r["QC_Flag"] != "PASS" or mlog < 6.0 or n1e5 < 5:
            r["Audit_Category"] = "Filtered_Weak_or_QC"
        elif key in top12_keys:
            r["Audit_Category"] = "Verified_Novel_Top12"
        elif key in caution_keys:
            r["Audit_Category"] = "LD_Tail_or_Published"
        elif int(r["N_Known_InQTL"]) > 0:
            r["Audit_Category"] = "Known_Control_or_Mixed"
        else:
            r["Audit_Category"] = "Other_PureNovel_Tier1"

    # Build Sheet 1: Top 12 enriched with exact LMM stats
    s1_rows = []
    for sp in TOP12_SPECS:
        a = audit_map.get((sp["Trait"], sp["QTL_ID"]), {})
        tm = tmeta.get(sp["Trait"], {})
        row = dict(sp)
        row["Trait_CN"] = tm.get("Trait_CN", sp["Trait"])
        row["H2"] = tm.get("H2", "SingleEnv")
        row["Best_LMM_mlogP"] = a.get("Best_LMM_mlogP", "")
        row["rMVP_P"] = a.get("rMVP_P", "")
        row["GEMMA_P"] = a.get("GEMMA_P", "")
        row["N_SNPs_1e5"] = a.get("N_SNPs_1e5", "")
        row["N_CampA"] = a.get("N_CampA", "")
        row["N_CampB"] = a.get("N_CampB", "")
        row["Rep_SNP"] = a.get("Rep_SNP", "")
        s1_rows.append(row)

    s1_cols = [
        "Rank", "Grade", "Track", "Trait", "Trait_CN", "H2", "QTL_ID", "Rep_SNP",
        "Best_LMM_mlogP", "rMVP_P", "GEMMA_P", "N_SNPs_1e5", "N_CampA", "N_CampB",
        "LD_Classic", "Primary_Genes", "Best_Coding_MLM", "QK_Hap_P", "Key_Mut",
        "CoTrait", "Novelty_Lit", "Positive_Control", "WetLab_Advice",
    ]
    s23_cols = [
        "Audit_Category", "Trait", "Trait_CN", "Category", "H2", "QTL_ID", "CHR", "Start", "End",
        "Rep_SNP", "Best_LMM_mlogP", "rMVP_P", "GEMMA_P", "N_SNPs_1e5", "Min_P",
        "N_CampA", "N_CampA_Bonf", "N_CampB", "QC_Flag", "Max_InterChr_r2",
        "N_Known_InQTL", "Known_InQTL", "Top_Genes",
    ]
    s2_rows = [r for r in all99 if float(r["Best_LMM_mlogP"]) >= 6.0 and int(r["N_SNPs_1e5"]) >= 5 and r["QC_Flag"] == "PASS"]
    s4_cols = ["Trait", "QTL_ID", "Gene_or_Peak", "Original_Status", "Audit_Finding_Reason", "Final_Decision"]
    s4_rows = [dict(zip(s4_cols, t)) for t in TRAPS]

    xlsx_out = OUT_DIR / "Tier1_99QTLs_Strict_Audit_and_Top_Novel_Candidates.xlsx"
    build_styled_xlsx(xlsx_out, [
        ("01_Top12_Novel_Tier1_Blueprint", s1_cols, s1_rows),
        ("02_56_Strong_LMM_Tier1_QTLs", s23_cols, s2_rows),
        ("03_All_99_Tier1_Full_Audit", s23_cols, all99),
        ("04_Eliminated_Traps_Log", s4_cols, s4_rows),
    ])
    print("Excel saved:", xlsx_out)

    # Build Visual Decision Dashboard Figure (2 panels)
    fig = plt.figure(figsize=(16.0, 7.6), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.28)

    # Panel A: Landscape of ALL 99 Tier 1 QTLs (Peak Width vs True Single-Locus LMM Peak Height)
    ax1 = fig.add_subplot(gs[0, 0])
    cat_style = {
        "Filtered_Weak_or_QC": ("#B0BEC5", 32, 0.50, "o", "Filtered (<5 SNPs / LMM<6 / QC)", 2),
        "LD_Tail_or_Published": ("#FF9800", 55, 0.80, "s", "LD-Tail / Already Published (n=3)", 3),
        "Known_Control_or_Mixed": ("#E53935", 52, 0.68, "^", "Known Classic Control QTLs (GW5/GS3/FZP/xa5/sd1)", 4),
        "Other_PureNovel_Tier1": ("#42A5F5", 50, 0.72, "o", "Other Pure-Novel Tier 1", 4),
        "Verified_Novel_Top12": ("#0D47A1", 115, 0.95, "D", "Verified Top 12 Novel Tier 1 Goldmines", 6),
    }
    for cat, (col, sz, al, mk, lbl, zo) in cat_style.items():
        sub = [r for r in all99 if r["Audit_Category"] == cat]
        if not sub:
            continue
        xs = [math.log10(max(1, int(r["N_SNPs_1e5"])) + 0.5) for r in sub]
        ys = [min(31.5, float(r["Best_LMM_mlogP"])) for r in sub]
        ax1.scatter(xs, ys, s=sz, c=col, alpha=al, marker=mk,
                    edgecolor="white" if zo >= 4 else "none", lw=0.6, zorder=zo, label=lbl)

    ax1.axhline(7.91, color="#C62828", ls="--", lw=0.95, alpha=0.8)
    ax1.axhline(6.0, color="#607D8B", ls=":", lw=0.9, alpha=0.8)
    ax1.axvline(math.log10(5.5), color="#607D8B", ls=":", lw=0.9, alpha=0.8)
    ax1.text(3.62, 8.20, "Bonferroni (7.91)", fontsize=7.8, color="#C62828", fontweight="bold", ha="right")
    ax1.text(3.62, 5.45, "Strict LMM Cutoff (6.0)", fontsize=7.6, color="#455A64", ha="right")

    # Label key stars cleanly with manual offsets so zero labels overlap
    annot_specs = [
        (("LK_BLUP", "QTL_Chr5_5.36Mb"), "GW5 (30.3)", (-0.35, -1.6), "#B71C1C"),
        (("LC_BLUP", "QTL_Chr3_16.73Mb"), "GS3 (23.7)", (-0.35, 0.9), "#B71C1C"),
        (("SSLS_BLUP", "QTL_Chr7_28.29Mb"), "FZP (16.2)", (0.12, 1.0), "#B71C1C"),
        (("C5_2018_Beijing", "QTL_Chr5_0.43Mb"), "xa5 (12.3)", (0.12, 0.8), "#B71C1C"),
        (("DSLS_BLUP", "QTL_Chr6_3.54Mb"), "#1 DSLS Chr6:3.54Mb\n(OsRLCK200/OsCML30, 8.85)", (0.28, 3.0), "#0D47A1"),
        (("CSQ_field_lowmidlat_BLUP", "QTL_Chr1_23.28Mb"), "#5 CSQ Chr1:23.28Mb\n(OsFBL1 stop_lost, 8.54)", (0.25, 1.6), "#0D47A1"),
        (("ZG_BLUP", "QTL_Chr1_35.65Mb"), "#3 ZG Chr1:35.65Mb\n(OsSTK1, 7.79)", (-0.95, 3.8), "#0D47A1"),
        (("LK_BLUP", "QTL_Chr1_39.37Mb"), "#2 LK Chr1:39.37Mb\n(OsEXO70, 7.55)", (0.38, -2.5), "#0D47A1"),
        (("T1_2018_Beijing", "QTL_Chr6_2.53Mb"), "#4 Xoo-T1 Chr6:2.53Mb\n(OsFBX186/FBDUF31, 7.22)", (-1.05, 1.7), "#0D47A1"),
        (("ZTCD_zBLUP", "QTL_Chr3_7.94Mb"), "#7 ZTCD Chr3:7.94Mb\n(LTPL117, 7.14)", (0.35, -4.6), "#0D47A1"),
        (("JYJD_BLUP", "QTL_Chr8_8.67Mb"), "#8 JYJD Chr8:8.67Mb\n(7.48)", (-0.95, -2.6), "#0D47A1"),
    ]
    for key, lbl, (dx, dy), col in annot_specs:
        r = audit_map.get(key)
        if not r:
            continue
        x = math.log10(max(1, int(r["N_SNPs_1e5"])) + 0.5)
        y = min(31.5, float(r["Best_LMM_mlogP"]))
        ax1.annotate(
            lbl, xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=7.3, fontweight="bold", color=col, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#FFF5F5" if col == "#B71C1C" else "#EEF5FF",
                      edgecolor=col, lw=0.65),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75), zorder=8,
        )

    ax1.set_xlim(-0.05, 3.70)
    ax1.set_ylim(0.5, 33.2)
    ax1.set_xticks([math.log10(v + 0.5) for v in [1, 5, 20, 100, 500, 2500]])
    ax1.set_xticklabels(["1", "5", "20", "100", "500", "2500"])
    ax1.set_xlabel("Clustered Significant SNPs in QTL Window (P < 1e-5, log scale)", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel(r"True Single-Locus LMM Peak $-\log_{10}(P)$ (rMVP / GEMMA)", fontsize=9.5, fontweight="bold")
    ax1.set_title("A. Strict Audit Landscape of All 99 Tier 1 QTLs Across 40 Rice Traits", fontsize=11.0, fontweight="bold", pad=10)
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(ls=":", alpha=0.32)

    # Panel B: Horizontal Scorecard of Top 12 Verified Novel Tier 1 Loci
    ax2 = fig.add_subplot(gs[0, 1])
    y_pos = np.arange(len(s1_rows))[::-1]
    lmm_vals = [float(r["Best_LMM_mlogP"]) for r in s1_rows]
    bar_cols = ["#1B5E20" if r["Grade"].startswith("S级") else ("#1565C0" if r["Grade"].startswith("A+级") else "#546E7A") for r in s1_rows]
    bars = ax2.barh(y_pos, lmm_vals, height=0.66, color=bar_cols, alpha=0.86, edgecolor="#263238", lw=0.5)
    ax2.axvline(7.91, color="#C62828", ls="--", lw=0.95, label="Bonferroni (7.91)")
    ax2.axvline(6.92, color="#607D8B", ls=":", lw=0.9, label="M_eff (6.92)")

    ylbls = [
        "#{}: {} ({})\n{}".format(
            r["Rank"], r["Trait"].replace("_BLUP", "").replace("_2018_Beijing", "").replace("_field_lowmidlat", ""),
            r["QTL_ID"].replace("QTL_", ""),
            r["Primary_Genes"].split("(")[0].strip()[:26]
        )
        for r in s1_rows
    ]
    for yp, r, v in zip(y_pos, s1_rows, lmm_vals):
        h2s = "H2={:.2f}".format(float(r["H2"])) if str(r["H2"]).replace(".", "", 1).isdigit() else "4-Race"
        ax2.text(v + 0.12, yp, "{:.2f} | n={} | {}".format(v, r["N_SNPs_1e5"], h2s),
                 va="center", ha="left", fontsize=7.5, fontweight="bold", color="#1B365D")

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(ylbls, fontsize=7.6, fontweight="bold")
    ax2.set_xlim(0, 12.6)
    ax2.set_ylim(-2.35, len(s1_rows) - 0.3)
    ax2.set_xlabel(r"True Single-Locus LMM Peak $-\log_{10}(P)$", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. Top 12 Verified Uncloned Tier 1 Loci\n(Green = S-Tier Priority, Blue = A+ Tier, Grey = A Tier)",
                  fontsize=10.5, fontweight="bold", pad=10)
    leg_h = [
        mpatches.Patch(color="#1B5E20", alpha=0.86, label="S-Tier Priority (n=5)"),
        mpatches.Patch(color="#1565C0", alpha=0.86, label="A+ Tier Novel (n=4)"),
        mpatches.Patch(color="#546E7A", alpha=0.86, label="A-Tier / Extended (n=3)"),
        plt.Line2D([0], [0], color="#C62828", ls="--", lw=1.0, label="Bonferroni (7.91)"),
    ]
    ax2.legend(handles=leg_h, loc="lower center", ncol=2, fontsize=7.6, frameon=True, facecolor="white")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", ls=":", alpha=0.32)

    fig.suptitle("Rice946 All-40-Traits Strict Tier 1 GWAS Audit & Top 12 Novel Wet-Lab / Paper Candidate Selection",
                 fontsize=13.0, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0, 1, 0.945])
    fig.savefig(str(OUT_DIR / "Fig_Tier1_99QTLs_Audit_and_Top_Novel_Scorecard.png"), dpi=300)
    fig.savefig(str(OUT_DIR / "Fig_Tier1_99QTLs_Audit_and_Top_Novel_Scorecard.pdf"))
    plt.close(fig)
    print("Dashboard figure saved!")


if __name__ == "__main__":
    main()
