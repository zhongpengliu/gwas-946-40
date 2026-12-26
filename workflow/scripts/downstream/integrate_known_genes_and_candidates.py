#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Downstream integration for a single batch.
1. Clean & deduplicate user's known rice functional gene list (sheet "汇总").
2. Cross-annotate all traits' Tier 1/2 QTLs (physical interval overlap) and prioritized candidate genes (exact MSUID match).
3. Integrate Stage 04 lambda QC, Stage 10 snpEff HIGH/MODERATE coding mutations, Stage 11 haplotype Q+K contrasts & stratified means.
4. Report catalogue matches alongside ranked candidates (distinguishing pure novel QTLs vs. known-gene-bearing QTLs).
5. Cluster cross-trait pleiotropic Tier 1/2 QTL hotspots.
6. Export 5 TSVs + 1 styled multi-sheet Excel workbook + 1 Chinese Markdown summary report.

Reusable for both `--downstream-tag no_bpea` and `--downstream-tag with_bpea`.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import csv
import hashlib
import json
import math
import os
import sys
import re
from collections import defaultdict
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import canonical_gene_id
from workflow.models import VERSION

MSU_RE = re.compile(r"LOC_Os\d{2}g\d{5,7}", re.IGNORECASE)
RAP_RE = re.compile(r"Os\d{2}g\d{7}", re.IGNORECASE)
GENERIC_GENE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_.-]{3,}$")


if __package__:
    from .table_io import parse_float
else:
    from table_io import parse_float


def parse_int(val):
    v = parse_float(val)
    if v is None:
        return None
    return int(round(v))


def parse_chr(val):
    if val is None:
        return None
    s = str(val).strip()
    m = re.search(r"(\d+)", s)
    if not m:
        return None
    c = int(m.group(1))
    if 1 <= c <= 12:
        return c
    return None


def fmt_p(v):
    if v is None:
        return "NA"
    if v == 0:
        return "0"
    if v < 1e-3:
        return "{:.3e}".format(v)
    return "{:.4f}".format(v)


def uniq_join(items, sep="; "):
    seen = set()
    out = []
    for x in items:
        if x is None:
            continue
        s = str(x).strip()
        if not s or s == "-":
            continue
        if s not in seen:
            seen.add(s)
            out.append(s)
    return sep.join(out)


def load_trait_meta(path):
    meta = {}
    if not path:
        return meta
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            t = (row.get("性状列名") or "").strip()
            if not t:
                continue
            meta[t] = {
                "order": parse_int(row.get("序号")) or 999,
                "tier_group": (row.get("梯队") or "").strip(),
                "category": (row.get("生物学分类") or "").strip(),
                "cn_name": (row.get("中文名称") or t).strip(),
                "n_env": (row.get("环境数") or "").strip(),
                "n_valid": (row.get("有效样本数") or "").strip(),
                "h2": (row.get("广义遗传力H2") or "").strip(),
            }
    return meta


def load_and_clean_known_genes(xlsx_path, out_clean_tsv):
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb["汇总"]

    # Header indices in sheet "汇总":
    # 0: No., 1: Name, 2: Gene Annotation, 3: Traits, 4: None,
    # 5: 基因(座)名称, 6: 基因符号, 7: RAPID, 8: MSUID, 9: chr(Chr5), 10: chr(5), 11: start, 12: stop, 13: Http
    raw_rows = 0
    no_msu_rows = 0
    by_msu = {}

    for i, r in enumerate(ws.iter_rows(values_only=True)):
        if i == 0:
            continue
        if not any(r):
            continue
        raw_rows += 1
        vals = list(r) + [None] * max(0, 14 - len(r))
        name = vals[1] or vals[6]
        ann = vals[2] or vals[5]
        trait = vals[3]
        rapid = vals[7]
        msu_raw = vals[8]
        chrom = parse_chr(vals[10]) or parse_chr(vals[9])
        start = parse_int(vals[11])
        stop = parse_int(vals[12])
        url = vals[13]

        msu_ids = []
        if msu_raw is not None:
            found = MSU_RE.findall(str(msu_raw))
            for m in found:
                m_can = canonical_gene_id(m)
                if m_can and m_can not in msu_ids:
                    msu_ids.append(m_can)
            if not msu_ids:
                for tok in re.split(r"[,;|\s/]+", str(msu_raw).strip()):
                    tok_clean = canonical_gene_id(tok)
                    if (tok_clean and tok_clean.lower() not in ("none", "na", "n/a", "null", "uncloned")
                            and GENERIC_GENE_RE.fullmatch(tok_clean) and any(ch.isdigit() for ch in tok_clean)):
                        if tok_clean not in msu_ids:
                            msu_ids.append(tok_clean)
        if not msu_ids and rapid is not None:
            for rp in RAP_RE.findall(str(rapid)):
                rp_can = canonical_gene_id(rp)
                if rp_can and rp_can not in msu_ids:
                    msu_ids.append(rp_can)

        if not msu_ids:
            no_msu_rows += 1
            continue

        if start is not None and stop is not None and start > stop:
            start, stop = stop, start

        for msu in msu_ids:
            if msu not in by_msu:
                by_msu[msu] = {
                    "MSUID": msu,
                    "symbols": [],
                    "annotations": [],
                    "traits": [],
                    "rapids": [],
                    "urls": [],
                    "chr": chrom,
                    "start": start,
                    "stop": stop,
                }
            rec = by_msu[msu]
            if name:
                rec["symbols"].append(str(name).strip())
            if ann:
                rec["annotations"].append(str(ann).strip())
            if trait is not None and str(trait).strip() not in ("", "0"):
                rec["traits"].append(str(trait).strip())
            if rapid:
                for rp in RAP_RE.findall(str(rapid)):
                    rec["rapids"].append(rp)
            if url:
                rec["urls"].append(str(url).strip())
            if rec["chr"] is None and chrom is not None:
                rec["chr"] = chrom
            if rec["start"] is None and start is not None:
                rec["start"] = start
            if rec["stop"] is None and stop is not None:
                rec["stop"] = stop

    clean_dict = {}
    by_chr = defaultdict(list)

    os.makedirs(os.path.dirname(out_clean_tsv), exist_ok=True)
    fieldnames = [
        "MSUID", "RAPID", "Known_Symbol", "Known_Traits",
        "Known_Annotation_CN", "CHR", "Start", "Stop", "RiceData_URL"
    ]
    with open(out_clean_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for msu in sorted(by_msu.keys()):
            rec = by_msu[msu]
            row = {
                "MSUID": msu,
                "RAPID": uniq_join(rec["rapids"], "; "),
                "Known_Symbol": uniq_join(rec["symbols"], " | "),
                "Known_Traits": uniq_join(rec["traits"], "; "),
                "Known_Annotation_CN": uniq_join(rec["annotations"], " | "),
                "CHR": rec["chr"] if rec["chr"] is not None else "",
                "Start": rec["start"] if rec["start"] is not None else "",
                "Stop": rec["stop"] if rec["stop"] is not None else "",
                "RiceData_URL": uniq_join(rec["urls"], "; "),
            }
            w.writerow(row)
            clean_dict[msu] = row
            if rec["chr"] is not None and rec["start"] is not None and rec["stop"] is not None:
                by_chr[rec["chr"]].append(row)

    stats = {
        "raw_rows": raw_rows,
        "no_msu_rows": no_msu_rows,
        "unique_msuid": len(clean_dict),
        "with_coords": sum(len(v) for v in by_chr.values()),
    }
    return clean_dict, by_chr, stats


def category_matches_known_traits(trait_category, known_traits_str):
    if not trait_category or not known_traits_str:
        return False
    kt = known_traits_str
    mapping = {
        "抗白叶枯病": ["抗病性"],
        "抗病": ["抗病性"],
        "粒型与粒重": ["千粒重", "品质性状", "每穗粒数"],
        "穗部与分蘖": ["每穗粒数", "千粒重", "分蘖数", "育性"],
        "穗部与产量构成": ["每穗粒数", "千粒重", "分蘖数", "育性"],
        "穗部": ["每穗粒数", "千粒重", "分蘖数", "育性"],
        "分蘖补充": ["分蘖数", "每穗粒数", "株高"],
        "分蘖": ["分蘖数", "株高"],
        "株型与叶型": ["株高", "分蘖数", "倒伏性", "抗倒伏"],
        "株高": ["株高", "倒伏性", "抗倒伏"],
        "株型": ["株高", "分蘖数", "倒伏性", "抗倒伏"],
        "剑叶形态": ["株高", "每穗粒数", "千粒重"],
        "抽穗期": ["抽穗期", "生育期", "株高", "每穗粒数", "育性", "千粒重"],
        "杂交稻花器": ["育性", "每穗粒数"],
        "室内耐冷根系": ["耐寒性", "干旱性", "耐盐性", "耐涝性", "中胚轴长度"],
        "田间耐冷": ["耐寒性", "干旱性", "耐盐性", "耐涝性"],
        "耐冷与生理": ["耐寒性", "干旱性", "耐盐性", "耐涝性"],
        "耐冷": ["耐寒性", "干旱性", "耐盐性", "耐涝性"],
        "根系": ["干旱性", "耐寒性", "耐盐性", "耐涝性", "中胚轴长度"],
        "耐低磷": ["干旱性", "耐盐性", "分蘖数", "每穗粒数"],
    }
    for key, targets in mapping.items():
        if key in trait_category:
            for t in targets:
                if t in kt:
                    return True
    return False


def parse_snpeff_mutations(vcf_path):
    """Return dict[Gene_ID] -> list of concise HIGH/MODERATE mutation descriptions."""
    gene_muts = defaultdict(list)
    seen_per_gene = defaultdict(set)
    if not os.path.isfile(vcf_path):
        return gene_muts
    with open(vcf_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, _vid, ref, alt, _q, _flt, info = parts[:8]
            ann_str = ""
            for kv in info.split(";"):
                if kv.startswith("ANN="):
                    ann_str = kv[4:]
                    break
            if not ann_str:
                continue
            for entry in ann_str.split(","):
                f = entry.split("|")
                if len(f) < 11:
                    continue
                effect = f[1]
                impact = f[2]
                gene_id = f[3].strip() or f[4].strip()
                hgvs_p = f[10].strip()
                hgvs_c = f[9].strip()
                if impact not in ("HIGH", "MODERATE"):
                    continue
                if not gene_id:
                    continue
                m = MSU_RE.search(gene_id)
                gene_id = canonical_gene_id(m.group(0)) if m else canonical_gene_id(gene_id)
                change = hgvs_p if hgvs_p else hgvs_c
                short_eff = effect.split("&")[0].replace("_variant", "")
                key = (chrom, pos, change)
                if key in seen_per_gene[gene_id]:
                    continue
                seen_per_gene[gene_id].add(key)
                tag = "{}:{}[{}|{}|{}]".format(chrom, pos, impact, short_eff, change)
                gene_muts[gene_id].append((0 if impact == "HIGH" else 1, tag))
    out = {}
    for gid, items in gene_muts.items():
        items.sort(key=lambda x: x[0])
        tags = [x[1] for x in items]
        if len(tags) > 5:
            out[gid] = "; ".join(tags[:5]) + " (+{} more)".format(len(tags) - 5)
        else:
            out[gid] = "; ".join(tags)
    return out


def parse_haplotype_summary(strat_path):
    """Return dict[(QTL_ID, Gene_ID)] -> concise contrast of highest vs lowest major Hap (N>=10, All stratum)."""
    by_key = defaultdict(list)
    if not os.path.isfile(strat_path):
        return {}
    with open(strat_path, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("Subpop_Stratum") != "All":
                continue
            hg = (row.get("Hap_Group") or "").strip()
            if not hg.startswith("Hap_"):
                continue
            n = parse_int(row.get("N"))
            mean = parse_float(row.get("Mean_Trait"))
            if n is None or mean is None or n < 10:
                continue
            by_key[(row.get("QTL_ID", ""), row.get("Gene_ID", ""))].append((mean, n, hg))
    summary = {}
    for k, vals in by_key.items():
        if len(vals) < 2:
            continue
        vals.sort(key=lambda x: x[0])
        lo_m, lo_n, lo_h = vals[0]
        hi_m, hi_n, hi_h = vals[-1]
        diff = hi_m - lo_m
        summary[k] = "{}(N={}, {:.2f}) vs {}(N={}, {:.2f}) | delta={:.2f}".format(
            lo_h, lo_n, lo_m, hi_h, hi_n, hi_m, diff
        )
    return summary


def write_tsv(path, fieldnames, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})


def build_excel(xlsx_path, sheets_spec):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    header_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
    header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=10)
    tier_a_fill = PatternFill(start_color="E2EFDA", end_color="E2EFDA", fill_type="solid")
    match_fill = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")

    for sheet_name, cols, rows in sheets_spec:
        ws = wb.create_sheet(title=sheet_name[:31])
        ws.append(cols)
        for col_idx in range(1, len(cols) + 1):
            c = ws.cell(row=1, column=col_idx)
            c.fill = header_fill
            c.font = header_font
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

        max_lens = [len(str(c)) + 4 for c in cols]
        for r_idx, row in enumerate(rows, start=2):
            vals = [row.get(c, "") for c in cols]
            ws.append(vals)
            highlight = None
            if row.get("Priority_Class") == "Novel_Star_TierA" and row.get("QTL_Has_Known_Gene") == "No":
                highlight = tier_a_fill
            elif row.get("Trait_Category_Match") == "Yes":
                highlight = match_fill

            for c_idx, v in enumerate(vals, start=1):
                cell = ws.cell(row=r_idx, column=c_idx)
                cell.font = body_font
                if highlight is not None:
                    cell.fill = highlight
                s = str(v) if v is not None else ""
                if len(s) + 2 > max_lens[c_idx - 1]:
                    max_lens[c_idx - 1] = min(len(s) + 2, 48)

        ws.freeze_panes = "A2"
        ws.auto_filter.ref = "A1:{}{}".format(get_column_letter(len(cols)), max(1, len(rows) + 1))
        for c_idx, width in enumerate(max_lens, start=1):
            ws.column_dimensions[get_column_letter(c_idx)].width = max(10, min(width, 48))

    os.makedirs(os.path.dirname(xlsx_path), exist_ok=True)
    wb.save(xlsx_path)


def valid_haplotype_p(row):
    p = parse_float(row.get("QK_Net_Contrast_P"))
    if row.get("Hap_Test_Status") == "OK" and p is not None and 0 <= p <= 1:
        return p
    return None


def global_haplotype_fdr(contrasts):
    """BH over all estimable Stage 11 tests, including anchors outside Top3."""
    ordered = sorted((p, key) for key, row in contrasts.items()
                     if (p := valid_haplotype_p(row)) is not None)
    adjusted = {}
    ceiling = 1.0
    for rank in range(len(ordered), 0, -1):
        p, key = ordered[rank - 1]
        ceiling = min(ceiling, p * len(ordered) / rank)
        adjusted[key] = ceiling
    return adjusted


def priority_class(known, p, global_q, dimensions, n_high_mod):
    # Historical class IDs are part of the TSV interface consumed by plotting.
    if known:
        return "Catalog_Hit"
    annotated = dimensions >= 2 and n_high_mod >= 1
    if annotated and p is not None and global_q is not None and global_q < 0.05:
        return "Novel_Star_TierA"
    if annotated or (p is not None and p < 0.05):
        return "Novel_Strong_TierB"
    return "Novel_Standard_TierC"


def load_families(path):
    mapping = {}
    with Path(path).open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            trait, family = row["Trait"].strip(), row["Family"].strip()
            if not trait or not family or trait in mapping:
                raise ValueError(f"Invalid or duplicate trait in {path}: {trait}")
            mapping[trait] = family
    return mapping


TRAIT_COUNT_FIELDS = ["N_Pheno", "N_Called_Pheno", "N_Hom_Minor_Pheno", "MAF_Pheno", "F_MISS_Pheno"]


def phenotype_summary(audit, trait, meta_h2):
    """Use the frozen Stage 02 estimate, keeping discrepancies with the catalog visible."""
    details = audit["phenotype_qc_by_trait"][trait]
    value = audit["heritability_by_trait"][trait]
    if value is not None and not 0 <= value <= 1:
        raise ValueError(f"{trait}: invalid Stage 02 H2")
    catalog = parse_float(meta_h2)
    if meta_h2 in ("", "NA", "-"):
        agreement = "NO_METADATA"
    elif catalog is None or not 0 <= catalog <= 1:
        agreement = "INVALID_METADATA"
    elif value is None:
        agreement = "NO_STAGE02_ESTIMATE"
    else:
        agreement = "MATCH" if math.isclose(value, catalog, abs_tol=0.00005) else "MISMATCH"
    return {"广义遗传力H2": "NA" if value is None else value, "H2_status": details["H2_status"],
            "Metadata_H2": meta_h2, "H2_Comparison": agreement, "N_Pheno": details["n_valid"]}


def verify_manifest(manifest, config_hash, trait, tag, previous_run=None):
    """Require all traits to share one Stage 12 mode and effective configuration."""
    version = manifest.get("pipeline_version")
    if manifest.get("config_sha256") != config_hash or version != VERSION:
        raise ValueError(f"Outdated Stage 12 run for {trait}. Check config and recompute using this version.")
    if manifest.get("trait") != trait or manifest.get("downstream_tag") != tag:
        raise ValueError(f"Stage 12 trait/tag mismatch for {trait} in {tag}")
    mode = manifest.get("use_bpea")
    effective = manifest.get("effective_config_sha256")
    if not isinstance(mode, bool) or not re.fullmatch(r"[0-9a-f]{64}", effective or ""):
        raise ValueError(f"Missing or invalid Stage 12 mode or effective config for {trait}")
    wrong_mode = "no_bpea" if mode else "with_bpea"
    if re.search(rf"(^|[_.-]){wrong_mode}($|[_.-])", tag, re.I):
        raise ValueError(f"Stage 12 BPEA mode conflicts with tag {tag}")
    snapshot = manifest.get("env_versions")
    if snapshot != "Not_Recorded_Before_Run" and (
            not isinstance(snapshot, dict) or snapshot.get("status") != "PASS"
            or snapshot.get("config_sha256") != config_hash or snapshot.get("use_bpea") is not mode):
        raise ValueError(f"Stage 00 provenance mismatch for {trait}")
    key = mode, effective, version
    if previous_run is not None and key != previous_run:
        raise ValueError(f"Mixed Stage 12 modes or effective configurations at {trait}")
    return key


@dataclass
class TraitEvidence:
    trait: str
    manifest: dict
    phenotype: dict
    genes: dict
    contrasts: dict
    haplotypes: dict
    annotations: dict
    top: list


def main():
    p = argparse.ArgumentParser(description="Integrate known rice gene list with multi-trait GWAS results.")
    p.add_argument("--pipeline-dir", required=True, type=Path)
    p.add_argument("--known-xlsx", required=True)
    p.add_argument("--trait-meta", type=Path)
    p.add_argument("--trait-families", type=Path)
    p.add_argument("--downstream-tag", default="no_bpea")
    p.add_argument("--workers", type=int, default=1, help="Maximum parallel workers (default 1)")
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")

    pipe = Path(args.pipeline_dir)
    tag = args.downstream_tag
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", tag):
        raise ValueError("Invalid downstream_tag")
    out_dir = pipe / "output" / "Downstream_Integration" / tag
    out_dir.mkdir(parents=True)

    clean_known_tsv = out_dir / "known_genes_clean.tsv"
    known_dict, known_by_chr, known_stats = load_and_clean_known_genes(args.known_xlsx, str(clean_known_tsv))
    trait_meta = load_trait_meta(args.trait_meta)
    families = load_families(args.trait_families) if args.trait_families else {}

    # 1. Load Lambda QC
    lambda_map = defaultdict(dict)
    lambda_path = pipe / "output" / "Stage04_SingleLocus_LMM" / "gwas_lambda_qc.tsv"
    if lambda_path.is_file():
        with lambda_path.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                t = row.get("Trait", "")
                m = row.get("Model", "")
                lambda_map[t][m] = (row.get("Lambda_GC", ""), row.get("Lambda_Gate(0.85-1.15)", ""))

    # 2. Load AllTraits Pipeline Summary & AllTraits Master QTL Summary
    pipe_sum_path = pipe / "output" / "AllTraits_Pipeline_Summary.{}.tsv".format(tag)
    master_qtl_path = pipe / "output" / "AllTraits_Master_QTL_Summary.{}.tsv".format(tag)

    pipe_summary = {}
    trait_order = []
    with pipe_sum_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            t = row["Trait"].strip()
            if not t or t in pipe_summary:
                raise ValueError(f"Missing or duplicate trait {t!r}")
            pipe_summary[t] = row
            trait_order.append(t)

    tier12_qtls = []
    qtl_lookup = {}
    with master_qtl_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tier = (row.get("Evidence_Tier") or "").strip()
            t = (row.get("Trait") or "").strip()
            qid = (row.get("QTL_ID") or "").strip()
            if t not in pipe_summary or (t, qid) in qtl_lookup:
                raise ValueError(f"Unknown trait or duplicate QTL: {t}, {qid}")
            qtl_lookup[(t, qid)] = row
            if tier in ("Tier 1", "Tier 2"):
                tier12_qtls.append(row)

    # 3. Load per-trait Stage 10/11/12 gene & haplotype details
    all_genes_by_trait_qtl = defaultdict(dict)  # (trait, qid) -> {gid: row}
    top_genes_rows = []
    contrasts_map = {}  # (trait, qid, gid) -> row
    hap_summary_map = {}  # (trait, qid, gid) -> str
    snpeff_by_trait = {}

    config_hash = hashlib.sha256((pipe / "config/config.yaml").read_bytes()).hexdigest()
    pheno_by_trait = {}

    def read_trait(t):
        genes = defaultdict(dict)
        contrasts = {}
        haplotypes = {}
        top = []
        tdir = pipe / "output" / "traits" / t / tag
        manifest = json.loads((tdir / "Stage12_Final_Delivery/run_manifest.json").read_text(encoding="utf-8"))
        pheno = phenotype_summary(manifest["phenotype_audit"], t, trait_meta.get(t, {}).get("h2", ""))
        counts = {f"Tier {i}": int(pipe_summary[t][f"Tier{i}_QTLs"]) for i in (1, 2, 3)}
        if manifest.get("qtl_tier_counts") != counts:
            raise ValueError(f"Stage 12 manifest and summary counts differ for {t}")
        observed_counts = dict.fromkeys(counts, 0)
        for (trait, qid), row in qtl_lookup.items():
            if trait != t:
                continue
            if int(row["N_Pheno"]) != pheno["N_Pheno"]:
                raise ValueError(f"Stage 02 and Stage 08 phenotype counts disagree for {t}, {qid}")
            observed_counts[row["Evidence_Tier"]] += 1
        if observed_counts != counts:
            raise ValueError(f"Master QTL rows differ from the manifest for {t}")
        all_g_path = tdir / "Stage11_Gene_Haplotype_Valid" / "Master_Gene_Prioritization_All.tsv"
        top_g_path = tdir / "Stage12_Final_Delivery" / "Top_Candidate_Genes_Per_QTL.tsv"
        con_path = tdir / "Stage11_Gene_Haplotype_Valid" / "Top_Gene_Haplotype_Contrasts.tsv"
        strat_path = tdir / "Stage12_Final_Delivery" / "Top_Gene_Haplotypes_Stratified.tsv"
        vcf_path = tdir / "Stage10_Functional_MultiOmics" / "snpeff" / "tier12_all.ann.vcf"

        if not top_g_path.is_file():
            raise FileNotFoundError(top_g_path)
        if all_g_path.is_file():
            with all_g_path.open("r", encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    genes[(t, row.get("QTL_ID", ""))][row.get("Gene_ID", "")] = row

        # A missing/stale file must not shrink the global multiplicity denominator.
        with con_path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            required = {"Hap_Test_Status", "QK_Net_Contrast_P", "QTL_ID", "Gene_ID"}
            if not required.issubset(reader.fieldnames or []):
                raise ValueError(f"Rerun Stage 11 for {t}: outdated {con_path}")
            for row in reader:
                key = (t, row["QTL_ID"], row["Gene_ID"])
                if key in contrasts:
                    raise ValueError(f"Duplicate Stage 11 contrast: {key}")
                if row["Hap_Test_Status"] == "OK" and valid_haplotype_p(row) is None:
                    raise ValueError(f"Invalid P for estimable contrast: {key}")
                contrasts[key] = row

        for (qid, gid), s in parse_haplotype_summary(str(strat_path)).items():
            haplotypes[(t, qid, gid)] = s

        annotations = parse_snpeff_mutations(str(vcf_path))

        with top_g_path.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                row["_Trait"] = t
                top.append(row)
        return TraitEvidence(trait=t, manifest=manifest, phenotype=pheno, genes=genes,
                             contrasts=contrasts, haplotypes=haplotypes, annotations=annotations, top=top)

    run_key = None
    with ThreadPoolExecutor(max_workers=min(args.workers, len(trait_order) or 1)) as pool:
        for evidence in pool.map(read_trait, trait_order):
            t = evidence.trait
            run_key = verify_manifest(evidence.manifest, config_hash, t, tag, run_key)
            pheno_by_trait[t] = evidence.phenotype
            all_genes_by_trait_qtl.update(evidence.genes)
            contrasts_map.update(evidence.contrasts)
            hap_summary_map.update(evidence.haplotypes)
            snpeff_by_trait[t] = evidence.annotations
            top_genes_rows.extend(evidence.top)

    global_fdr = global_haplotype_fdr(contrasts_map)
    top_gid_set = set((r["_Trait"], r.get("QTL_ID", ""), r.get("Gene_ID", "")) for r in top_genes_rows)

    # 4. Dimension A: Tier 1/2 QTL Interval Overlap with Known Rice Genes
    qtl_known_hits = []
    qtl_to_known_syms = defaultdict(list)  # (trait, qid) -> list of known symbols
    trait_known_qtls = defaultdict(set)
    trait_known_genes = defaultdict(set)
    trait_matched_known_syms = defaultdict(list)

    for q in tier12_qtls:
        t = q["Trait"].strip()
        qid = q["QTL_ID"].strip()
        tier = q["Evidence_Tier"].strip()
        chrom = parse_chr(q.get("CHR"))
        q_start = parse_int(q.get("Start"))
        q_end = parse_int(q.get("End"))
        rep_bp = parse_int(q.get("Rep_BP"))
        min_p = parse_float(q.get("Min_P"))
        tm = trait_meta.get(t, {})
        cn_name = tm.get("cn_name", t)
        cat = tm.get("category", "")

        hits_msu = set()
        # A1: physical interval overlap against known_by_chr
        if chrom is not None and q_start is not None and q_end is not None:
            for kg in known_by_chr.get(chrom, []):
                gs = parse_int(kg["Start"])
                ge = parse_int(kg["Stop"])
                if gs is not None and ge is not None and gs <= q_end and ge >= q_start:
                    hits_msu.add(kg["MSUID"])

        # A2: also catch any gene listed in Master_Gene_Prioritization_All for this QTL
        for gid in all_genes_by_trait_qtl.get((t, qid), {}).keys():
            if gid in known_dict:
                hits_msu.add(gid)

        for msu in sorted(hits_msu):
            kg = known_dict[msu]
            gs = parse_int(kg["Start"])
            ge = parse_int(kg["Stop"])
            dist_kb = None
            if rep_bp is not None and gs is not None and ge is not None:
                if gs <= rep_bp <= ge:
                    dist_kb = 0.0
                else:
                    dist_kb = min(abs(rep_bp - gs), abs(rep_bp - ge)) / 1000.0
            ginfo = all_genes_by_trait_qtl.get((t, qid), {}).get(msu, {})
            cinfo = contrasts_map.get((t, qid, msu), {})
            cat_match = category_matches_known_traits(cat, kg["Known_Traits"])
            in_top3 = "Yes" if (t, qid, msu) in top_gid_set else "No"

            qtl_known_hits.append({
                "Trait": t,
                "中文性状名": cn_name,
                "生物学分类": cat,
                "QTL_ID": qid,
                "Evidence_Tier": tier,
                "Trait_Category_Match": "Yes" if cat_match else "No",
                "CHR": chrom,
                "QTL_Start": q_start,
                "QTL_End": q_end,
                "Min_P": fmt_p(min_p),
                "Rep_SNP": q.get("Rep_SNP", ""),
                "Rep_BP": rep_bp,
                **{field: q[field] for field in TRAIT_COUNT_FIELDS},
                "MSUID": msu,
                "RAPID": kg["RAPID"],
                "Known_Symbol": kg["Known_Symbol"],
                "Known_Traits": kg["Known_Traits"],
                "Known_Annotation_CN": kg["Known_Annotation_CN"],
                "Gene_Start": gs if gs is not None else "",
                "Gene_Stop": ge if ge is not None else "",
                "Dist_to_RepBP_kb": "{:.1f}".format(dist_kb) if dist_kb is not None else "NA",
                "In_Top3_Prioritized": in_top3,
                "Max_PIP": ginfo.get("Max_PIP", "NA"),
                "MAGMA_P": ginfo.get("MAGMA_P", "NA"),
                "N_High_Mod": ginfo.get("N_High_Mod", "NA"),
                "QK_Net_Contrast_P": fmt_p(valid_haplotype_p(cinfo)),
                "Depth_Status": cinfo.get("Depth_Status", "NA"),
                "N_Depth_Missing_Pheno": cinfo.get("N_Depth_Missing_Pheno", "NA"),
                "RiceData_URL": kg["RiceData_URL"],
                "_sort_tier": 0 if tier == "Tier 1" else 1,
                "_sort_match": 0 if cat_match else 1,
                "_sort_dist": dist_kb if dist_kb is not None else 1e9,
                "_sort_p": min_p if min_p is not None else 1.0,
            })
            first_sym = kg["Known_Symbol"].split(";")[0].split("|")[0].strip()
            qtl_to_known_syms[(t, qid)].append("{}({})".format(first_sym, msu))
            trait_known_qtls[t].add(qid)
            trait_known_genes[t].add(msu)
            if cat_match:
                trait_matched_known_syms[t].append(first_sym)

    qtl_known_hits.sort(key=lambda x: (x["_sort_match"], x["_sort_tier"], x["_sort_dist"], x["_sort_p"]))

    # 5. Dimension B: Enrich ALL Top_Candidate_Genes_Per_QTL across traits + Rank Novel Star Candidates
    annotated_top_rows = []
    novel_ranked_rows = []
    trait_novel_tierA_cnt = defaultdict(int)
    trait_novel_pure_tierA_cnt = defaultdict(int)
    trait_novel_tierB_cnt = defaultdict(int)

    for r in top_genes_rows:
        t = r["_Trait"]
        qid = r.get("QTL_ID", "")
        gid = r.get("Gene_ID", "")
        qrow = qtl_lookup[(t, qid)]
        tier = (qrow.get("Evidence_Tier") or "").strip()
        min_p = parse_float(qrow.get("Min_P"))
        tm = trait_meta.get(t, {})
        cn_name = tm.get("cn_name", t)
        cat = tm.get("category", "")

        kg = known_dict.get(gid)
        is_known = kg is not None
        cinfo = contrasts_map.get((t, qid, gid), {})
        raw_p = parse_float(cinfo.get("Overall_Raw_P"))
        qk_p = valid_haplotype_p(cinfo)
        qk_global = global_fdr.get((t, qid, gid))
        qk_fdr_tr = parse_float(cinfo.get("QK_FDR_Trait"))
        n_haps = cinfo.get("N_Typed_Haps", "NA")
        n_typed_ph = cinfo.get("N_Typed_Pheno", "NA")
        ev_dims = parse_int(r.get("Evidence_Dimensions_Met")) or 0
        n_hm = parse_int(r.get("N_High_Mod")) or 0
        susie_conv = r.get("SuSiE_Converged", "NA")
        max_pip = parse_float(r.get("Max_PIP"))
        magma_p = parse_float(r.get("MAGMA_P"))
        magma_fdr = parse_float(r.get("MAGMA_FDR"))
        magma_fdr_sig = r.get("MAGMA_FDR_Sig", "Yes" if (magma_fdr is not None and magma_fdr < 0.05) else ("No" if magma_fdr is not None else "NA"))
        func_p = parse_float(r.get("Func_Var_MLM_P"))
        ut_n = cinfo.get("N_Untyped_Pheno", "NA")
        ut_p = parse_float(cinfo.get("Untyped_Sensitivity_QK_P"))

        qtl_known_list = qtl_to_known_syms.get((t, qid), [])
        qtl_has_known = "Yes" if len(qtl_known_list) > 0 else "No"
        qtl_known_str = "; ".join(qtl_known_list[:4]) + (" (+{} more)".format(len(qtl_known_list) - 4) if len(qtl_known_list) > 4 else "")

        pclass = priority_class(is_known, qk_p, qk_global, ev_dims, n_hm)
        if pclass == "Novel_Star_TierA":
            trait_novel_tierA_cnt[t] += 1
            if qtl_has_known == "No":
                trait_novel_pure_tierA_cnt[t] += 1
        elif pclass == "Novel_Strong_TierB":
            trait_novel_tierB_cnt[t] += 1

        rec = {
            "Priority_Class": pclass,
            "Trait": t,
            "中文性状名": cn_name,
            "生物学分类": cat,
            "QTL_ID": qid,
            "Evidence_Tier": tier,
            "QTL_Min_P": fmt_p(min_p),
            **{field: qrow[field] for field in TRAIT_COUNT_FIELDS},
            "CHR": r.get("CHR", ""),
            "Gene_ID": gid,
            "Gene_Start": r.get("Start", ""),
            "Gene_End": r.get("End", ""),
            "Is_Known_Gene": "Yes" if is_known else "No",
            "Known_Symbol": kg["Known_Symbol"] if is_known else "-",
            "Known_Traits": kg["Known_Traits"] if is_known else "-",
            "Known_Annotation_CN": kg["Known_Annotation_CN"] if is_known else "-",
            "QTL_Has_Known_Gene": qtl_has_known,
            "Known_Genes_In_Same_QTL": qtl_known_str if qtl_known_str else "-",
            "Evidence_Dimensions_Met": ev_dims,
            "SuSiE_Converged": susie_conv,
            "Max_PIP": "{:.4f}".format(max_pip) if max_pip is not None else "NA",
            "In_CS": r.get("In_CS", "NA"),
            "CS_Coverage": r.get("CS_Coverage", "NA"),
            "MAGMA_P": fmt_p(magma_p),
            "MAGMA_FDR": fmt_p(magma_fdr),
            "MAGMA_FDR_Sig": magma_fdr_sig,
            "N_High_Mod": n_hm,
            "Func_Var_MLM_P": fmt_p(func_p),
            "N_Typed_Haps": n_haps,
            "N_Typed_Pheno": n_typed_ph,
            "Overall_Raw_P": fmt_p(raw_p),
            "QK_Net_Contrast_P": fmt_p(qk_p),
            "QK_FDR_Trait": fmt_p(qk_fdr_tr),
            "QK_FDR_Global": f"{qk_global:.12g}" if qk_global is not None else "NA",
            "Hap_Test_Status": cinfo.get("Hap_Test_Status", "NOT_TARGETED"),
            "Depth_Status": cinfo.get("Depth_Status", "NA"),
            "N_Depth_Missing_Pheno": cinfo.get("N_Depth_Missing_Pheno", "NA"),
            "Effective_Hap_DF": cinfo.get("Effective_Hap_DF", "NA"),
            "Design_Condition_Number": cinfo.get("Design_Condition_Number", "NA"),
            "Untyped_Test_Status": cinfo.get("Untyped_Test_Status", "NOT_TARGETED"),
            "N_Untyped_Pheno": ut_n,
            "Untyped_Sensitivity_QK_P": f"{ut_p:.16e}" if ut_p is not None else "NA",
            "Major_Hap_Effect_Summary": hap_summary_map.get((t, qid, gid), "NA"),
            "Key_Coding_Mutations": snpeff_by_trait.get(t, {}).get(gid, "-"),
            "MSU7_Note": r.get("MSU7_Note", ""),
            "RiceData_URL": kg["RiceData_URL"] if is_known else "-",
            "_sort_class": {"Novel_Star_TierA": 0, "Novel_Strong_TierB": 1, "Catalog_Hit": 2, "Novel_Standard_TierC": 3}[pclass],
            "_sort_pure": 0 if qtl_has_known == "No" else 1,
            "_sort_tier": 0 if tier == "Tier 1" else 1,
            "_sort_qk": qk_p if qk_p is not None else 1.0,
            "_sort_dims": -ev_dims,
            "_sort_p": min_p if min_p is not None else 1.0,
        }
        annotated_top_rows.append(rec)
        if not is_known and pclass in ("Novel_Star_TierA", "Novel_Strong_TierB"):
            novel_ranked_rows.append(rec)

    annotated_top_rows.sort(key=lambda x: (x["_sort_tier"], x["Trait"], x["QTL_ID"], x["_sort_class"], x["_sort_qk"]))
    novel_ranked_rows.sort(key=lambda x: (x["_sort_class"], x["_sort_pure"], x["_sort_tier"], x["_sort_qk"], x["_sort_dims"], x["_sort_p"]))

    # 6. Cluster Cross-Trait Pleiotropic Tier 1/2 QTL Hotspots (overlap or gap <= 100 kb)
    by_chr_qtl = defaultdict(list)
    for q in tier12_qtls:
        c = parse_chr(q.get("CHR"))
        st = parse_int(q.get("Start"))
        en = parse_int(q.get("End"))
        if c is not None and st is not None and en is not None:
            by_chr_qtl[c].append((st, en, q))

    hotspots = []
    gap_bp = 100000
    for c in sorted(by_chr_qtl.keys()):
        items = sorted(by_chr_qtl[c], key=lambda x: (x[0], x[1]))
        clusters = []
        for st, en, q in items:
            if not clusters or st > clusters[-1]["end"] + gap_bp:
                clusters.append({"start": st, "end": en, "qtls": [q]})
            else:
                clusters[-1]["end"] = max(clusters[-1]["end"], en)
                clusters[-1]["qtls"].append(q)

        for cl in clusters:
            traits_set = []
            cats_set = []
            best_p = None
            tier1_cnt = 0
            known_in_cl = []
            novel_in_cl = []
            for q in cl["qtls"]:
                t = q["Trait"].strip()
                qid = q["QTL_ID"].strip()
                if t not in traits_set:
                    traits_set.append(t)
                cat = trait_meta.get(t, {}).get("category", "")
                if cat and cat not in cats_set:
                    cats_set.append(cat)
                mp = parse_float(q.get("Min_P"))
                if mp is not None and (best_p is None or mp < best_p):
                    best_p = mp
                if q.get("Evidence_Tier") == "Tier 1":
                    tier1_cnt += 1
                for ks in qtl_to_known_syms.get((t, qid), []):
                    known_in_cl.append(ks)
            if len(traits_set) < 2:
                continue
            # Also gather TierA novel genes in this hotspot
            for rec in novel_ranked_rows:
                if rec["Priority_Class"] == "Novel_Star_TierA" and parse_chr(rec["CHR"]) == c:
                    gs = parse_int(rec["Gene_Start"])
                    ge = parse_int(rec["Gene_End"])
                    if gs is not None and ge is not None and gs <= cl["end"] and ge >= cl["start"]:
                        novel_in_cl.append("{}({})".format(rec["Gene_ID"], rec["Trait"]))

            mid_mb = (cl["start"] + cl["end"]) / 2.0 / 1e6
            hid = "Hotspot_Chr{}_{:.2f}Mb".format(c, mid_mb)
            traits_cn = [trait_meta.get(t, {}).get("cn_name", t) for t in traits_set]
            groups = sorted({families.get(t, t) for t in traits_set})
            hotspots.append({
                "Hotspot_ID": hid,
                "CHR": c,
                "Start": cl["start"],
                "End": cl["end"],
                "Span_kb": "{:.1f}".format((cl["end"] - cl["start"]) / 1000.0),
                "N_Traits": len(traits_set),
                "N_Trait_Families": len(groups),
                "Trait_Families": "; ".join(groups),
                "N_Categories": len(cats_set),
                "N_Tier1_QTLs": tier1_cnt,
                "Best_Min_P": fmt_p(best_p),
                "Categories": "; ".join(cats_set),
                "Traits_CN": "; ".join(traits_cn),
                "Traits_Raw": "; ".join(traits_set),
                "Known_Genes_In_Hotspot": uniq_join(known_in_cl[:8]) or "-",
                "Novel_Star_TierA_In_Hotspot": uniq_join(novel_in_cl[:6]) or "-",
                "_sort_nf": -len(groups),
                "_sort_nt": -len(traits_set),
                "_sort_nc": -len(cats_set),
                "_sort_p": best_p if best_p is not None else 1.0,
            })

    hotspots.sort(key=lambda x: (x["_sort_nf"], x["_sort_nt"], x["_sort_nc"], x["_sort_p"]))

    # 7. Build Sheet 1: Trait Overview
    overview_rows = []
    for t in trait_order:
        ps = pipe_summary[t]
        tm = trait_meta.get(t, {})
        lm_rmvp, gate_rmvp = lambda_map.get(t, {}).get("rmvp_mlm", ("NA", "NA"))
        lm_gemma, gate_gemma = lambda_map.get(t, {}).get("gemma_lmm", ("NA", "NA"))
        t1 = parse_int(ps.get("Tier1_QTLs")) or 0
        t2 = parse_int(ps.get("Tier2_QTLs")) or 0
        t3 = parse_int(ps.get("Tier3_QTLs")) or 0
        overview_rows.append({
            "序号": tm.get("order", ""),
            "Trait": t,
            "中文性状名": tm.get("cn_name", t),
            "生物学分类": tm.get("category", ""),
            "梯队": tm.get("tier_group", ""),
            **pheno_by_trait[t],
            "Lambda_rMVP": lm_rmvp,
            "Lambda_GEMMA": lm_gemma,
            "Tier1_QTLs": t1,
            "Tier2_QTLs": t2,
            "Tier3_QTLs": t3,
            "Total_QTLs": parse_int(ps.get("Total_QTLs")) or 0,
            "Tier12_QTLs_Hit_Known": len(trait_known_qtls.get(t, set())),
            "Unique_Known_Genes_Hit": len(trait_known_genes.get(t, set())),
            "TraitMatched_Known_Symbols": uniq_join(trait_matched_known_syms.get(t, [])[:6]) or "-",
            "Novel_Star_TierA_All": trait_novel_tierA_cnt.get(t, 0),
            "Novel_Star_TierA_PureNewQTL": trait_novel_pure_tierA_cnt.get(t, 0),
            "Novel_Strong_TierB": trait_novel_tierB_cnt.get(t, 0),
            "Delivery_Dir": ps.get("Delivery_Dir", ""),
        })

    # 8. Write all 5 TSVs
    cols_overview = [
        "序号", "Trait", "中文性状名", "生物学分类", "梯队", "广义遗传力H2",
        "H2_status", "Metadata_H2", "H2_Comparison", "N_Pheno",
        "Lambda_rMVP", "Lambda_GEMMA", "Tier1_QTLs", "Tier2_QTLs", "Tier3_QTLs", "Total_QTLs",
        "Tier12_QTLs_Hit_Known", "Unique_Known_Genes_Hit", "TraitMatched_Known_Symbols",
        "Novel_Star_TierA_All", "Novel_Star_TierA_PureNewQTL", "Novel_Strong_TierB", "Delivery_Dir"
    ]
    cols_known = [
        "Trait", "中文性状名", "生物学分类", "QTL_ID", "Evidence_Tier", "Trait_Category_Match",
        "CHR", "QTL_Start", "QTL_End", "Min_P", "Rep_SNP", "Rep_BP",
        *TRAIT_COUNT_FIELDS, "MSUID", "RAPID", "Known_Symbol", "Known_Traits", "Known_Annotation_CN",
        "Gene_Start", "Gene_Stop", "Dist_to_RepBP_kb", "In_Top3_Prioritized",
        "Max_PIP", "MAGMA_P", "N_High_Mod", "QK_Net_Contrast_P", "Depth_Status",
        "N_Depth_Missing_Pheno", "RiceData_URL"
    ]
    cols_top = [
        "Priority_Class", "Trait", "中文性状名", "生物学分类", "QTL_ID", "Evidence_Tier", "QTL_Min_P",
        *TRAIT_COUNT_FIELDS, "CHR", "Gene_ID", "Gene_Start", "Gene_End",
        "Is_Known_Gene", "Known_Symbol", "Known_Traits", "Known_Annotation_CN",
        "QTL_Has_Known_Gene", "Known_Genes_In_Same_QTL",
        "Evidence_Dimensions_Met", "SuSiE_Converged", "Max_PIP", "In_CS", "CS_Coverage",
        "MAGMA_P", "MAGMA_FDR", "MAGMA_FDR_Sig", "N_High_Mod", "Func_Var_MLM_P",
        "N_Typed_Haps", "N_Typed_Pheno", "Overall_Raw_P", "QK_Net_Contrast_P",
        "QK_FDR_Trait", "QK_FDR_Global", "N_Untyped_Pheno", "Untyped_Sensitivity_QK_P",
        "Hap_Test_Status", "Effective_Hap_DF", "Design_Condition_Number", "Untyped_Test_Status",
        "Depth_Status", "N_Depth_Missing_Pheno", "Major_Hap_Effect_Summary",
        "Key_Coding_Mutations", "MSU7_Note", "RiceData_URL"
    ]
    cols_hotspot = [
        "Hotspot_ID", "CHR", "Start", "End", "Span_kb", "N_Traits", "N_Categories",
        "N_Trait_Families", "Trait_Families", "N_Tier1_QTLs", "Best_Min_P", "Categories", "Traits_CN", "Traits_Raw",
        "Known_Genes_In_Hotspot", "Novel_Star_TierA_In_Hotspot"
    ]

    write_tsv(str(out_dir / "00_Traits_Overview.tsv"), cols_overview, overview_rows)
    write_tsv(str(out_dir / "01_Tier12_QTL_KnownGene_Hits.tsv"), cols_known, qtl_known_hits)
    write_tsv(str(out_dir / "02_TopCandidates_Annotated_Full.tsv"), cols_top, annotated_top_rows)
    write_tsv(str(out_dir / "03_Novel_Star_Candidates_Ranked.tsv"), cols_top, novel_ranked_rows)
    write_tsv(str(out_dir / "04_Pleiotropic_QTL_Hotspots.tsv"), cols_hotspot, hotspots)

    # 9. Build styled Excel workbook
    xlsx_out = out_dir / "Rice_GWAS_Integration_{}.xlsx".format(tag)
    build_excel(str(xlsx_out), [
        ("01_性状总览", cols_overview, overview_rows),
        ("02_参考库_已知基因匹配", cols_known, qtl_known_hits),
        ("03_参考库未匹配候选排序", cols_top, novel_ranked_rows),
        ("04_全部Tier12候选基因全表", cols_top, annotated_top_rows),
        ("05_跨性状共享热点", cols_hotspot, hotspots),
    ])

    # 10. Write concise Chinese Markdown summary report
    matched_hits = [h for h in qtl_known_hits if h["Trait_Category_Match"] == "Yes"]
    tier_a_all = [r for r in novel_ranked_rows if r["Priority_Class"] == "Novel_Star_TierA"]
    tier_a_pure = [r for r in tier_a_all if r["QTL_Has_Known_Gene"] == "No"]
    tier_b_all = [r for r in novel_ranked_rows if r["Priority_Class"] == "Novel_Strong_TierB"]
    top_known_exact = [r for r in annotated_top_rows if r["Is_Known_Gene"] == "Yes"]

    md_lines = [
        "# 水稻多性状 GWAS（`{}`）已知基因回标与候选基因整合报告".format(tag),
        "",
        "## 一、核心统计总览",
        "",
        f"- 参考库读取自 `{Path(args.known_xlsx).name}` 的 `汇总` 工作表。",
        "  - 原始记录：`{}` 条 → 清洗合并后唯一 `MSUID (LOC_Os...)`：**`{}` 个**（其中 `{}` 个含物理坐标，{} 条原记录缺少有效 MSUID 已跳过）。".format(
            known_stats["raw_rows"], known_stats["unique_msuid"], known_stats["with_coords"], known_stats["no_msu_rows"]
        ),
        f"- {len(trait_order)} 个性状包含 {len(tier12_qtls)} 个 Tier 1/2 区间，与参考库基因匹配 {len(qtl_known_hits)} 条，其中 {len(matched_hits)} 条性状类别相符。",
        f"- {len(annotated_top_rows)} 条候选记录中有 {len(top_known_exact)} 条精确匹配参考库基因 ID。",
        f"- QK_FDR_Global 覆盖本批 {len(global_fdr)} 个可估计的单倍型检验，含锚点。跨批次候选校正请查看 Stage13 的 BH_Planned。检验对象已按同一批数据筛选，校正值只用于候选排序。",
        f"- 参考库未匹配的 A 级候选共 {len(tier_a_all)} 条，其中 {len(tier_a_pure)} 条所在区间也未匹配到参考库基因。A 级要求全局 QK 校正值 < 0.05、至少两个证据维度及 HIGH/MODERATE 变异。",
        f"- B 级探索性候选共 {len(tier_b_all)} 条，满足名义 QK P < 0.05 或同时具有至少两个证据维度和 HIGH/MODERATE 变异。未收录无法证明首次报道。",
        f"- {len(hotspots)} 个区域由多个性状标签共享。性状家族按本次提供的映射合并，未列出的标签各自计数。共享区域可能包含多个连锁信号。",
        "",
        "## 二、按主峰距离列出的性状类别匹配记录（前 15 条）",
        "",
    ]
    for h in matched_hits[:15]:
        md_lines.append(
            "- **{}（{}）** | `{}` ({}, Min_P={}) → **`{}`** (`{}`, 距主峰 `{} kb`, {}) — {}".format(
                h["Trait"], h["中文性状名"], h["QTL_ID"], h["Evidence_Tier"], h["Min_P"],
                h["Known_Symbol"], h["MSUID"], h["Dist_to_RepBP_kb"], h["Known_Traits"], h["Known_Annotation_CN"]
            )
        )

    md_lines.extend([
        "",
        "## 三、参考库未匹配的候选基因（`Novel_Star_TierA`，参考库未匹配的区间 优先，前 15 条）",
        "",
    ])
    for r in tier_a_all[:15]:
        pure_lbl = "参考库未匹配区间" if r["QTL_Has_Known_Gene"] == "No" else "同区间含已知基因: " + r["Known_Genes_In_Same_QTL"]
        md_lines.append(
            "- **{}（{}）** | `{}` ({}, {}) → **`{}`** | `QK_FDR_Global={}` | `Dims={}` | `N_High_Mod={}` | 单倍型: `{}` | 注释: {}".format(
                r["Trait"], r["中文性状名"], r["QTL_ID"], r["Evidence_Tier"], pure_lbl,
                r["Gene_ID"], r["QK_FDR_Global"], r["Evidence_Dimensions_Met"],
                r["N_High_Mod"], r["Major_Hap_Effect_Summary"], r["MSU7_Note"]
            )
        )

    md_lines.extend([
        "",
        "## 四、跨性状共享 QTL 热点区（前 10 个）",
        "",
    ])
    for hs in hotspots[:10]:
        md_lines.append(
            "- **`{}`** (`Chr{}:{}-{}`, `{} kb`) | 共享 **{} 个性状**（{}）：{} | 已知基因：`{}`".format(
                hs["Hotspot_ID"], hs["CHR"], hs["Start"], hs["End"], hs["Span_kb"],
                hs["N_Traits"], hs["Categories"], hs["Traits_CN"], hs["Known_Genes_In_Hotspot"]
            )
        )

    md_lines.extend([
        "",
        "## 五、服务器输出文件清单",
        "",
        "- 标准化已知基因参考库：`{}`".format(clean_known_tsv),
        "- 性状总览：`{}`".format(out_dir / "00_Traits_Overview.tsv"),
        "- Tier 1/2 参考库匹配：`{}`".format(out_dir / "01_Tier12_QTL_KnownGene_Hits.tsv"),
        "- 全部 Tier 1/2 候选基因注释表：`{}`".format(out_dir / "02_TopCandidates_Annotated_Full.tsv"),
        "- 参考库未匹配候选排序：`{}`".format(out_dir / "03_Novel_Star_Candidates_Ranked.tsv"),
        "- 跨性状共享热点表：`{}`".format(out_dir / "04_Pleiotropic_QTL_Hotspots.tsv"),
        "- 精排多 Sheet Excel：`{}`".format(xlsx_out),
    ])

    report_md = out_dir / "INTEGRATION_SUMMARY_REPORT.md"
    report_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    print("INTEGRATION_DONE")
    print("KNOWN_STATS:", known_stats)
    print("TIER12_QTLS:", len(tier12_qtls))
    print("QTL_KNOWN_HITS:", len(qtl_known_hits), "TRAIT_MATCHED:", len(matched_hits))
    print("TOP_GENES_TOTAL:", len(annotated_top_rows), "EXACT_KNOWN:", len(top_known_exact))
    print("NOVEL_TIER_A:", len(tier_a_all), "PURE_NEW_QTL_TIER_A:", len(tier_a_pure), "NOVEL_TIER_B:", len(tier_b_all))
    print("PLEIOTROPIC_HOTSPOTS:", len(hotspots))
    print("EXCEL_OUT:", xlsx_out)


if __name__ == "__main__":
    main()
