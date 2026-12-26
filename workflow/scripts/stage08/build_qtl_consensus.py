#!/usr/bin/env python3
"""Stage 08: Multi-software QTL interval merging, anti-artifact audits, missingness monitoring,
single-elevation back-mounting, and <=500kb / <=8000-SNP fine-mapping window slicing."""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import subprocess
import tempfile
import shutil
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import parse_rice_chrom, read_chrom_map, vcf_chrom
from workflow.gapit import collect_audits
from workflow.fast3 import check_consensus_input
from workflow.tables import source_labels
from workflow.scripts.stage08.sensitivity import write_fast3_sensitivity
from workflow.scripts.stage08.local_signals import SIGNAL_FIELDS, choose_lead, hit_order, local_intervals
from workflow.models import SINGLE_LOCUS as CAMP_A_MODELS, MULTI_LOCUS as CAMP_B_MODELS, remmax_fit


if __package__:
    from .trait_hit_qc import COUNT_FIELDS, count_variants, dosage_r2, screen_hits
else:
    from trait_hit_qc import COUNT_FIELDS, count_variants, dosage_r2, screen_hits


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--trait", required=True)
    p.add_argument("--pheno-tsv", required=True)
    p.add_argument("--out-hit-qc", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--var-stats", required=True)
    p.add_argument("--bfile", required=True)
    p.add_argument("--camp-a-sigs", nargs="*", default=[])
    p.add_argument("--camp-a-single-env", nargs="*", default=[], help="trait:gwas_tsv pairs")
    p.add_argument("--camp-b-sigs", nargs="*", default=[])
    p.add_argument("--blink-audit", default="")
    p.add_argument("--mlmm-audit", default="")
    p.add_argument("--fast3-audit", default="")
    p.add_argument("--fast3-withheld", default="")
    p.add_argument("--bpea", default="")
    p.add_argument("--qei", default="")
    p.add_argument("--remmax", default="")
    p.add_argument("--remmax-audit", default="")
    p.add_argument("--out-fast3-sensitivity")
    p.add_argument("--out-master", required=True)
    p.add_argument("--out-windows", required=True)
    p.add_argument("--out-bed", required=True)
    p.add_argument("--out-epi-pairs", required=True)
    p.add_argument("--out-env-peaks", required=True)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.threads < 1:
        p.error("threads must be positive")
    return args


def norm_chr(c: str) -> int | None:
    s = str(c or "").strip().replace("Chr", "").replace("chr", "")
    try:
        v = float(s)
        return int(v) if v.is_integer() and 1 <= v <= 12 else None
    except ValueError:
        return None


def safe_float(x, default=None):
    try:
        v = float(x)
        return v if math.isfinite(v) else default
    except Exception:
        return default


def load_std_sig(path: str, allowed_models: tuple[str, ...]):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        needed = {"SNP", "CHR", "BP", "MODEL", "P", "STAT"}
        if not needed.issubset(r.fieldnames or []):
            raise ValueError(f"{path}: missing standardized signal columns")
        for row in r:
            ch, bp = norm_chr(row["CHR"]), safe_float(row["BP"])
            mod, snp = row["MODEL"].strip(), row["SNP"].strip()
            if mod not in allowed_models or not snp or not ch or not bp or bp <= 0 or not bp.is_integer():
                raise ValueError(f"{path}:{r.line_num}: invalid model or coordinates")
            pv = safe_float(row["P"])
            missing_p = row["P"].strip().upper() in ("", "NA", ".")
            invalid = not missing_p and (pv is None or not 0 <= pv <= 1)
            rows.append({"SNP": snp, "CHR": ch, "BP": int(bp), "P": pv, "STAT": safe_float(row["STAT"]),
                         "MODEL": mod, "INVALID_P": invalid})
    return rows


def _stage06_rows(path, required):
    """Only an omitted input or a valid header-only table means no observations."""
    if not path:
        return
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        columns = reader.fieldnames or []
        if len(set(columns)) != len(columns) or not set(required) <= set(columns):
            raise ValueError(f"{path}: invalid Stage 06 schema, expected {required}")
        for row in reader:
            if None in row or any(not (row[col] or "").strip() for col in required):
                raise ValueError(f"{path}:{reader.line_num} incomplete Stage 06 record")
            for key in required:
                if key in ("CHR", "CHR1", "CHR2"):
                    value = row[key].strip().lower()
                    row[key] = int(value[3:] if value.startswith("chr") else value)
                    if not 1 <= row[key] <= 12:
                        raise ValueError(f"{path}:{reader.line_num} invalid chromosome")
                elif key in ("BP", "BP1", "BP2", "START", "END"):
                    row[key] = int(row[key])
                    if row[key] < 1:
                        raise ValueError(f"{path}:{reader.line_num} invalid position")
                elif key in ("SNP", "SNP1", "SNP2") and row[key] in (".", "NA"):
                    raise ValueError(f"{path}:{reader.line_num} missing marker ID")
            yield row


def load_bpea(path: str):
    """Take transitive unions of directly overlapping intervals, independent of file order."""
    rows = _stage06_rows(path, ("CHR", "START", "END"))
    merged = []
    for ch, start, end in sorted((r["CHR"], r["START"], r["END"]) for r in rows):
        if start > end:
            raise ValueError(f"{path}: reversed BPEA interval {ch}:{start}-{end}")
        if merged and ch == merged[-1][0] and start <= merged[-1][2]:
            merged[-1] = (ch, merged[-1][1], max(merged[-1][2], end))
        else:
            merged.append((ch, start, end))
    return merged


def load_qei(path: str, trait: str):
    if path and not trait:
        raise ValueError("A target trait is required to use QEI annotations")
    hits = []
    cols = ("SNP", "CHR", "BP", "CLASS", "Target_Trait", "QEI_Supported", "P", "STAT", "SIGNIFICANCE")
    for row in _stage06_rows(path, cols):
        if row["QEI_Supported"] not in ("Yes", "No"):
            raise ValueError(f"{path}: invalid QEI support schema")
        if (row["Target_Trait"] != trait or row["CLASS"] != "QEI_Sheet"
                or row["QEI_Supported"] != "Yes"):
            continue
        sig = (row["SIGNIFICANCE"] or "").strip().lower()
        lod = safe_float(row["STAT"])
        pv = None if row["P"] == "NA" else float(row["P"])
        if (sig not in {"yes", "true", "significant", "sig", "*", "**", "***"}
                or lod is None or lod <= 0 or (pv is not None and not 0 <= pv < 0.05)):
            raise ValueError(f"{path}: contradictory QEI support for {row['SNP']}")
        hits.append({"SNP": row["SNP"], "CHR": row["CHR"], "BP": row["BP"],
                     "P": pv, "SIGNIFICANCE": row["SIGNIFICANCE"]})
    return hits


def load_remmax(path: str, fit="CONVERGED", expected_count=None):
    pairs, seen = [], set()
    flags = ("SIG_BONF", "SIG_BH_FDR", "EXPLORATORY_1E8")
    allowed = ("Yes", "No") if fit == "CONVERGED" else ("NA",)
    cols = ("SNP1", "CHR1", "BP1", "SNP2", "CHR2", "BP2", "P", "BH_FDR_FullSet", "VARIANCE_FIT", *flags)
    for row in _stage06_rows(path, cols):
        pair = frozenset((row["SNP1"], row["SNP2"]))
        pv, fdr = float(row["P"]), float(row["BH_FDR_FullSet"])
        if (len(pair) != 2 or pair in seen or not 0 <= pv <= fdr <= 1
                or row["VARIANCE_FIT"] != fit or any(row[key] not in allowed for key in flags)):
            raise ValueError(f"{path}: invalid or duplicate REMMAX pair {sorted(pair)}")
        seen.add(pair)
        if fit != "CONVERGED":
            continue
        pairs.append({
            "SNP1": row["SNP1"], "CHR1": row["CHR1"], "BP1": row["BP1"],
            "SNP2": row["SNP2"], "CHR2": row["CHR2"], "BP2": row["BP2"],
            "P": pv, "FDR": fdr, "SIG_BONF": row["SIG_BONF"],
            "SIG_BH_FDR": row["SIG_BH_FDR"], "EXP_1E8": row["EXPLORATORY_1E8"],
        })
    if expected_count is not None and len(seen) != expected_count:
        raise ValueError(f"{path}: REMMAX pair count disagrees with its audit")
    return pairs


def compute_pairwise_r2(plink: str, bfile: str, snps, bim_coords, threads) -> tuple[dict[tuple[str, str], float], set[str], str, str]:
    """Compute pairwise r^2 across all extracted SNPs (both intra-chr any distance and inter-chr).

    Returns (r2_map, present_snps_in_bim, status, error_msg) where status is one of:
    'OK', 'NOT_NEEDED', 'LD_CALC_FAILED'.
    Explicitly rejects header-only .ld outputs and never coerces NaN/missing pairs to 0.0.
    """
    r2_map: dict[tuple[str, str], float] = {}
    uniq_snps = sorted({s for s in snps if s})
    if not uniq_snps:
        return r2_map, set(), "NOT_NEEDED", ""

    # These coordinates were already read from the same BIM, including override IDs.
    present_snps = set(uniq_snps).intersection(bim_coords)
    valid_snps = sorted(present_snps)
    if len(valid_snps) < 2:
        return r2_map, present_snps, "NOT_NEEDED", ""

    tmpd = Path(tempfile.mkdtemp(prefix="qtl_pairwise_ld_"))
    try:
        sfile = tmpd / "snps.txt"
        sfile.write_text("\n".join(valid_snps) + "\n", encoding="utf-8")
        outp = tmpd / "ld"
        try:
            proc = subprocess.run(
                [plink, "--bfile", bfile, "--extract", str(sfile), "--r2", "inter-chr", "--ld-window-r2", "0",
                 "--keep-allele-order", "--allow-extra-chr", "--threads", str(threads), "--out", str(outp)],
                check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            )
        except OSError as exc:
            print(f"[Stage08 WARN] PLINK binary launch failed ({exc})")
            return r2_map, present_snps, "LD_CALC_FAILED", str(exc)
        ld_file = Path(str(outp) + ".ld")
        if proc.returncode != 0 or not ld_file.is_file():
            err_msg = (proc.stderr or proc.stdout or "").strip().splitlines()
            err_tail = " | ".join(err_msg[-3:]) if err_msg else f"rc={proc.returncode}, ld_file_missing"
            print(f"[Stage08 WARN] PLINK pairwise LD failed ({err_tail})")
            return r2_map, present_snps, "LD_CALC_FAILED", err_tail
        n_data_lines = 0
        with ld_file.open(encoding="utf-8") as fh:
            fh.readline()
            for line in fh:
                ps = line.split()
                if len(ps) >= 7:
                    n_data_lines += 1
                    r2 = safe_float(ps[6], None)
                    if r2 is not None and 0 <= r2 <= 1:
                        s1, s2 = ps[2], ps[5]
                        r2_map[(s1, s2)] = r2
                        r2_map[(s2, s1)] = r2
        if n_data_lines == 0:
            print(f"[Stage08 WARN] PLINK .ld output is empty (header-only) for {len(valid_snps)} valid SNPs.")
            return r2_map, present_snps, "LD_CALC_FAILED", "empty_ld_header_only"
        return r2_map, present_snps, "OK", ""
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)


def tier1_supported(n_bonf: int, n_peff: int, n_b: int) -> bool:
    return (n_bonf >= 1 or n_peff >= 2) and (n_b >= 1 or n_bonf >= 3)


def audit_model_leads(q, r2_map, bim_coords, min_r2, bonf_p, p_eff, genotypes):
    """One lead per model, directly compared to the representative. Never chain LD."""
    rep = q["Rep_SNP"]
    rep_ok = bim_coords.get(rep) == (q["CHR"], q["Rep_BP"])
    linked = []
    details = []
    subset_r2, subset_n, changes = [], [], []
    for model, lead in sorted(q["Leads"].items()):
        snp = lead["SNP"]
        r2 = None
        n, observed = 0, None
        if rep_ok and bim_coords.get(snp) == (lead["CHR"], lead["BP"]):
            r2 = 1.0 if snp == rep else r2_map.get((rep, snp))
            n, observed = dosage_r2(genotypes[rep]["observed_calls"], genotypes[snp]["observed_calls"])
        subset_n.append(f"{model}:{n}")
        subset_r2.append(f"{model}:{observed if observed is not None else 'NA'}")
        if r2 is None or observed is None:
            changes.append(f"{model}:NA")
        elif (r2 >= min_r2) != (observed >= min_r2):
            changes.append(f"{model}:CROSSED")
        if r2 is not None and min_r2 <= r2 <= 1:
            linked.append(lead)
        details.append(f"{model}:{r2}" if r2 is not None else f"{model}:NA")
    a_p = [h["P"] for h in linked if h["MODEL"] in CAMP_A_MODELS]
    q["N_Linked_CampA_Bonf"] = sum(p < bonf_p for p in a_p)
    q["N_Linked_CampA_Peff"] = sum(p < p_eff for p in a_p)
    q["N_Linked_CampB"] = len(linked) - len(a_p)
    q["Model_Lead_r2"] = "; ".join(details)
    q["Model_Lead_r2_Pheno"] = "; ".join(subset_r2)
    q["Model_Lead_N_Pheno"] = "; ".join(subset_n)
    q["Lead_LD_Sensitivity"] = "; ".join(changes) or "STABLE"
    q["Tier1_Min_Lead_r2"] = min_r2


def read_variant_qc(path, wanted):
    # Keep only QC stats for candidate markers, avoiding a genome-sized dict per trait.
    vstats = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["SNP"] not in wanted:
                continue
            if row["SNP"] in vstats:
                raise ValueError(f"Duplicate variant QC: {row['SNP']}")
            vstats[row["SNP"]] = {
                "N_HOM_MINOR": int(float(row["N_HOM_MINOR"])),
                "F_MISS": float(row["F_MISS"]),
                "MAF": float(row["MAF"]),
            }
    return vstats


def read_marker_map(prefix, wanted):
    # Load bim SNP coordinates for SNP count caps inside fine-mapping windows
    bim_coords, offsets = {}, {}
    m_total = 0
    bim_pos_by_chr = defaultdict(list)
    with open(prefix + ".bim", encoding="utf-8") as fh:
        for m_total, line in enumerate(fh, start=1):
            ps = line.split()
            ch = norm_chr(ps[0])
            if ch:
                bim_pos_by_chr[ch].append(int(ps[3]))
                if ps[1] in wanted:
                    if ps[1] in bim_coords:
                        raise ValueError(f"Ambiguous SNP id in .bim: {ps[1]}")
                    bim_coords[ps[1]] = (ch, int(ps[3]))
                    offsets[ps[1]] = m_total - 1
    for ch in bim_pos_by_chr:
        bim_pos_by_chr[ch].sort()
    return bim_coords, offsets, m_total, bim_pos_by_chr


def infer_regions(args, cfg, qc, hits, bim_coords, vstats, gt):
    ccfg = cfg["consensus"]
    bonf_p = float(qc["bonf_p"])
    p_eff = float(qc.get("p_eff", bonf_p))
    study_n_traits = int(ccfg.get("study_wide_n_traits", max(1, len(cfg.get("traits", {}).get("gwas_traits", [])))))
    primary_model = ccfg.get("study_wide_primary_model", "gemma_lmm")
    min_lead_r2 = float(ccfg.get("tier1_min_lead_r2", 0.6))
    if study_n_traits < len(set(cfg.get("traits", {}).get("gwas_traits", []))):
        raise ValueError("study_wide_n_traits cannot be smaller than the number of configured traits")
    if primary_model not in CAMP_A_MODELS:
        raise ValueError(f"Invalid study_wide_primary_model {primary_model!r}")
    if not 0 < min_lead_r2 <= 1 or study_n_traits < 1:
        raise ValueError("Require 0 < tier1_min_lead_r2 <= 1 and study_wide_n_traits >= 1")
    study_bonf_p = bonf_p / study_n_traits
    plink_bin = cfg["runtime"]["host_plink"]

    seed_pad = int(ccfg["seed_pad_bp"])
    merge_gap = int(ccfg["merge_gap_bp"])
    min_hom = int(ccfg["qc_min_hom_minor"])
    max_r2_inter = float(ccfg["qc_max_interchr_r2"])
    samechr_r2_cut = float(ccfg.get("samechr_high_ld_r2", 0.30))
    miss_note_cut = float(ccfg["high_missing_note_cut"])
    rem_pad = int(ccfg["remmax_match_pad_bp"])
    qei_pad = int(ccfg["qei_match_pad_bp"])
    overrides = ccfg.get("region_overrides", []) or []

    # Only eligible markers may form or enlarge a region or support another lead.
    camp_a_raw = [h for h in hits if h["GT_QC"] == "PASS" and h["MODEL"] in CAMP_A_MODELS]
    camp_b_raw = [h for h in hits if h["GT_QC"] == "PASS" and h["MODEL"] in CAMP_B_MODELS]

    # Filter Camp A seeds: all Bonferroni OR Suggestive co-detected by >=2 Camp A models within +-100kb
    camp_a_bonf = [r for r in camp_a_raw if r["P"] < bonf_p]
    camp_a_sugg = [r for r in camp_a_raw if r["P"] >= bonf_p]
    camp_a_sugg_keep = []
    for r in camp_a_sugg:
        models_near = {x["MODEL"] for x in camp_a_raw if x["CHR"] == r["CHR"] and abs(x["BP"] - r["BP"]) <= seed_pad}
        if len(models_near) >= 2:
            camp_a_sugg_keep.append(r)

    all_hits = camp_a_bonf + camp_a_sugg_keep + camp_b_raw
    bpea_ivs = load_bpea(args.bpea)
    qei_hits = load_qei(args.qei, args.trait)
    if bool(args.remmax) != bool(args.remmax_audit):
        raise ValueError("Provide the REMMAX table and its fit audit together")
    fit, n_pairs = remmax_fit(args.remmax_audit)
    remmax_pairs = load_remmax(args.remmax, fit, n_pairs)
    no_interaction = "No" if fit == "CONVERGED" else "NA"

    # Step 1a & 1b: seed +-100kb, union ONLY overlapping BPEA intervals
    raw_ivs = []
    for h in all_hits:
        st, en = max(1, h["BP"] - seed_pad), h["BP"] + seed_pad
        for bc, bs, be in bpea_ivs:
            if bc == h["CHR"] and not (en < bs or st > be):
                st, en = min(st, bs), max(en, be)
        raw_ivs.append((h["CHR"], st, en))

    # Apply configurable region overrides (e.g. QTL_Chr7_Cen)
    ov_by_chr = defaultdict(list)
    for ov in overrides:
        ov_by_chr[int(ov["chrom"])].append(ov)

    # Step 1c: merge within merge_gap per chrom
    merged = []
    for ch in range(1, 13):
        ivs = sorted([iv for iv in raw_ivs if iv[0] == ch], key=lambda x: (x[1], x[2]))
        cur = []
        for _, st, en in ivs:
            # Check override containment
            hit_ov = next((o for o in ov_by_chr[ch] if not (en < int(o["start"]) or st > int(o["end"]))), None)
            if hit_ov:
                st, en = min(st, int(hit_ov["start"])), max(en, int(hit_ov["end"]))
            if not cur or st > cur[-1][1] + merge_gap:
                cur.append([st, en])
            else:
                cur[-1][1] = max(cur[-1][1], en)
        for st, en in cur:
            ov = next((o for o in ov_by_chr[ch] if not (en < int(o["start"]) or st > int(o["end"]))), None)
            merged.append({"CHR": ch, "Start": st, "End": en, "Override": ov})

    if not 0 < samechr_r2_cut <= 1 or seed_pad < 0 or merge_gap < 0:
        raise ValueError("Require 0 < samechr_high_ld_r2 <= 1 and nonnegative interval lengths")
    eligible = camp_a_raw + camp_b_raw
    merged = [signal for parent in merged for signal in local_intervals(
        parent, all_hits, eligible, gt, seed_pad, samechr_r2_cut, bpea_ivs)]

    # Keep isolated significant QC failures visible as Tier 3. Rejected
    # rows inside a region are recorded separately, never bridging regions.
    rejected = defaultdict(list)
    for h in hits:
        if h["GT_QC"] != "PASS" and (h["MODEL"] in CAMP_B_MODELS or h["P"] < bonf_p):
            rejected[h["SNP"]].append(h)
    for snp, rows in rejected.items():
        ch, bp = bim_coords[snp]
        if not any(r["CHR"] == ch and r["Start"] <= bp <= r["End"] for r in merged):
            merged.append(dict(CHR=ch, Start=bp, End=bp, Override=None, Rejected=rows,
                               Parent_Start=bp, Parent_End=bp, Parent_Rep_SNP=snp,
                               Signal_Index=1, Signal_Count=1, Signal_Status="QC_REJECTED",
                               Max_Split_r2="NA", Max_Split_r2_Pheno="NA"))

    # Attach Camp A/B hits to intervals
    qtls = []
    seen_qids: dict[str, int] = defaultdict(int)
    for m in merged:
        ch, st, en = m["CHR"], m["Start"], m["End"]
        in_a = [h for h in camp_a_raw if h["CHR"] == ch and st <= h["BP"] <= en]
        in_a_seed = [h for h in (camp_a_bonf + camp_a_sugg_keep) if h["CHR"] == ch and st <= h["BP"] <= en]
        in_b = [h for h in camp_b_raw if h["CHR"] == ch and st <= h["BP"] <= en]
        if "Rejected" in m:
            in_a = in_a_seed = [h for h in m["Rejected"] if h["MODEL"] in CAMP_A_MODELS]
            in_b = [h for h in m["Rejected"] if h["MODEL"] in CAMP_B_MODELS]
        if not in_a_seed and not in_b:
            continue
        m_a = sorted({h["MODEL"] for h in in_a})
        m_a_bonf = sorted({h["MODEL"] for h in in_a if h["P"] < bonf_p})
        m_a_peff = sorted({h["MODEL"] for h in in_a if h["P"] < p_eff})
        m_b = sorted({h["MODEL"] for h in in_b})
        camp_a_min_p = min((h["P"] for h in in_a), default=None)
        primary_min_p = min((h["P"] for h in in_a if h["MODEL"] == primary_model), default=None)

        cand_rep = sorted(in_a + in_b, key=hit_order)
        by_mod = {}
        for h in cand_rep:
            by_mod.setdefault(h["MODEL"], h)
        rep = choose_lead(by_mod.values(), gt, min_lead_r2, primary_model)
        if m["Override"] and m["Override"].get("rep_snp"):
            rep_snp = m["Override"]["rep_snp"]
            if rep_snp not in bim_coords or bim_coords[rep_snp][0] != ch or not st <= bim_coords[rep_snp][1] <= en:
                raise ValueError(f"Override representative {rep_snp} outside the requested interval or absent from BIM")
            rep_bp = bim_coords[rep_snp][1]
            qtl_id = m["Override"]["id"]
        else:
            rep_snp = rep["SNP"]
            rep_bp = rep["BP"]
            base_qid = f"QTL_Chr{ch}_{round(rep_bp / 1e6, 2):.2f}Mb"
            seen_qids[base_qid] += 1
            qtl_id = base_qid if seen_qids[base_qid] == 1 else f"{base_qid}_{seen_qids[base_qid]}"

        rep_hits = [h for h in cand_rep if h["SNP"] == rep_snp and h["P"] is not None]
        min_hit = cand_rep[0]
        model_leads = "; ".join(f"{k}:{v['SNP']}" for k, v in sorted(by_mod.items()))

        qei_match = any(q["CHR"] == ch and (st - qei_pad) <= q["BP"] <= (en + qei_pad) for q in qei_hits)
        rem_strict = [rp for rp in remmax_pairs if rp["SIG_BONF"] == "Yes" and (
            (rp["CHR1"] == ch and (st - rem_pad) <= rp["BP1"] <= (en + rem_pad)) or
            (rp["CHR2"] == ch and (st - rem_pad) <= rp["BP2"] <= (en + rem_pad))
        )]
        rem_bh_exp = [rp for rp in remmax_pairs if rp["SIG_BH_FDR"] == "Yes" and (
            (rp["CHR1"] == ch and (st - rem_pad) <= rp["BP1"] <= (en + rem_pad)) or
            (rp["CHR2"] == ch and (st - rem_pad) <= rp["BP2"] <= (en + rem_pad))
        )]
        rem_exp = [rp for rp in remmax_pairs if rp["EXP_1E8"] == "Yes" and (
            (rp["CHR1"] == ch and (st - rem_pad) <= rp["BP1"] <= (en + rem_pad)) or
            (rp["CHR2"] == ch and (st - rem_pad) <= rp["BP2"] <= (en + rem_pad))
        )]

        vs = vstats.get(rep_snp, {"N_HOM_MINOR": -1, "F_MISS": None})
        counts = gt.get(rep_snp, {})
        qtls.append({
            **{key: counts.get(key, "NA") for key in COUNT_FIELDS},
            **{key: m[key] for key in SIGNAL_FIELDS},
            "QTL_ID": qtl_id, "CHR": ch, "Start": st, "End": en, "Length_kb": round((en - st) / 1000.0, 1),
            "Rep_SNP": rep_snp, "Rep_BP": rep_bp, "Min_P": min_hit["P"], "CampA_Min_P": camp_a_min_p,
            "Min_P_SNP": min_hit["SNP"] if min_hit["P"] is not None else "NA",
            "Min_P_Model": min_hit["MODEL"] if min_hit["P"] is not None else "NA",
            "Rep_P": f"{rep_hits[0]['P']:.8g}" if rep_hits else "NA",
            "Rep_P_Model": rep_hits[0]["MODEL"] if rep_hits else "NA",
            "Rep_Nominations": ",".join(sorted(k for k, v in by_mod.items() if v["SNP"] == rep_snp)) or "None",
            "StudyWide_Model": primary_model,
            "Primary_Model_Min_P": f"{primary_min_p:.8g}" if primary_min_p is not None else "NA",
            "Pass_StudyWide_Bonf": ("NA" if primary_min_p is None else
                                    "Yes" if primary_min_p < study_bonf_p else "No"),
            "N_Hom_Minor": vs["N_HOM_MINOR"], "Lead_F_MISS": vs["F_MISS"],
            "Miss_Audit_Note": ("NA" if vs["F_MISS"] is None else
                                "NOTE_MISS_10_25" if max(vs["F_MISS"], counts.get("F_MISS_Pheno", 0)) > miss_note_cut else "OK"),
            "N_CampA": len(m_a), "N_CampA_Bonf": len(m_a_bonf), "N_CampA_Peff": len(m_a_peff),
            "CampA_Models": ",".join(m_a) or "None",
            "CampA_Bonf_Models": ",".join(m_a_bonf) or "None",
            "CampA_Peff_Models": ",".join(m_a_peff) or "None",
            "N_CampB": len(m_b), "CampB_Models": ",".join(m_b) or "None",
            "QEI_Hit": "Yes" if qei_match else "No",
            "REMMAX_Fit": fit,
            "REMMAX_Epi_Hit": "Yes" if rem_strict else no_interaction,
            "REMMAX_BH_Exploratory": "Yes" if rem_bh_exp else no_interaction,
            "REMMAX_Exploratory_1e8": "Yes" if rem_exp else no_interaction,
            "Model_Lead_SNPs": model_leads, "Leads": by_mod,
            "Hits": in_a + in_b, "Anchor_List": rem_strict,
        })

    # Step 2: Generalizable inter-chromosomal confounding audit & same-chromosome long-range LD radar
    anchors = sorted({(q["Rep_SNP"], q["CHR"]) for q in qtls if q["N_CampA_Bonf"] >= 1
                      and gt.get(q["Rep_SNP"], {}).get("GT_QC") == "PASS"})
    # Batch the direct lead comparisons with the existing representative-SNP LD audit.
    ld_snps = {q["Rep_SNP"] for q in qtls} | {h["SNP"] for q in qtls for h in q["Leads"].values()}
    r2_map, present_snps, ld_status, _ld_err = compute_pairwise_r2(
        plink_bin, args.bfile, ld_snps, bim_coords, args.threads)

    for q in qtls:
        flags = []
        if q["Rep_SNP"] not in present_snps:
            flags.append("WARN_SNPNotFound")
        elif bim_coords.get(q["Rep_SNP"]) != (q["CHR"], q["Rep_BP"]):
            flags.append("WARN_PositionMismatch")
        if q["N_Hom_Minor"] < 0:
            flags.append("WARN_MissingVariantQC")
        elif q["N_Hom_Minor"] < min_hom:
            flags.append("WARN_LowHomMinor")
        elif gt.get(q["Rep_SNP"], {}).get("GT_QC") == "WARN_LowHomMinorPheno":
            flags.append("WARN_LowHomMinorPheno")

        other_anchors = [(asnp, ach) for asnp, ach in anchors if ach != q["CHR"]]
        if not other_anchors:
            q["InterChr_LD_Status"] = "LD_NOT_TESTED"
            q["Max_InterChr_r2"] = "NA"
            q["Max_InterChr_Anchor"] = "None"
        elif ld_status == "LD_CALC_FAILED":
            q["InterChr_LD_Status"] = "LD_CALC_FAILED"
            q["Max_InterChr_r2"] = "NA"
            q["Max_InterChr_Anchor"] = "None"
            flags.append("WARN_LDCalcFailed")
        elif q["Rep_SNP"] not in present_snps:
            q["InterChr_LD_Status"] = "SNP_NOT_FOUND"
            q["Max_InterChr_r2"] = "NA"
            q["Max_InterChr_Anchor"] = "None"
        else:
            valid_anchors = [(asnp, ach) for asnp, ach in other_anchors if asnp in present_snps]
            if not valid_anchors:
                flags.append("WARN_LDPairMissing")
                q["InterChr_LD_Status"] = "LD_CALC_FAILED"
                q["Max_InterChr_r2"] = "NA"
                q["Max_InterChr_Anchor"] = "None"
            else:
                best_r2 = None
                best_anc = "None"
                tested_pairs = 0
                missing_pairs = len(other_anchors) - len(valid_anchors)
                for asnp, _ach in valid_anchors:
                    val = r2_map.get((q["Rep_SNP"], asnp), None)
                    if val is None:
                        missing_pairs += 1
                        continue
                    tested_pairs += 1
                    if best_r2 is None or val > best_r2:
                        best_r2 = val
                        best_anc = asnp
                if tested_pairs == 0 or best_r2 is None:
                    # All requested cross-chromosome pairs were missing or NaN in PLINK .ld output!
                    q["InterChr_LD_Status"] = "LD_CALC_FAILED"
                    q["Max_InterChr_r2"] = "NA"
                    q["Max_InterChr_Anchor"] = "None"
                    flags.append("WARN_LDPairMissing")
                else:
                    q["Max_InterChr_r2"] = round(best_r2, 4)
                    q["Max_InterChr_Anchor"] = best_anc
                    if best_r2 >= max_r2_inter:
                        q["InterChr_LD_Status"] = "WARN_InterChrLD"
                        flags.append("WARN_InterChrLD")
                    elif missing_pairs > 0:
                        q["InterChr_LD_Status"] = "LD_PARTIAL_MISSING"
                        flags.append("WARN_PartialLDPairMissing")
                    else:
                        q["InterChr_LD_Status"] = "PASS"

        same_chr_others = [o for o in qtls if o["CHR"] == q["CHR"] and o["QTL_ID"] != q["QTL_ID"]]
        if not same_chr_others:
            q["Max_SameChr_QTL_r2"] = "NA"
            q["SameChr_HighLD_Partners"] = "None"
        elif ld_status == "LD_CALC_FAILED" or q["Rep_SNP"] not in present_snps:
            q["Max_SameChr_QTL_r2"] = "NA"
            q["SameChr_HighLD_Partners"] = ld_status if ld_status == "LD_CALC_FAILED" else "SNP_NOT_FOUND"
        else:
            max_same_r2 = 0.0
            missing_same = 0
            same_partners = []
            for o in same_chr_others:
                if o["Rep_SNP"] == q["Rep_SNP"]:
                    val = 1.0
                else:
                    val = r2_map.get((q["Rep_SNP"], o["Rep_SNP"]))
                    if val is None:
                        missing_same += 1
                        continue
                if val > max_same_r2:
                    max_same_r2 = val
                if val >= samechr_r2_cut:
                    same_partners.append((val, o["QTL_ID"], o["Rep_SNP"]))
            same_partners.sort(key=lambda x: (-x[0], x[1]))
            q["Max_SameChr_QTL_r2"] = "NA" if missing_same else round(max_same_r2, 4)
            q["SameChr_HighLD_Partners"] = (
                "; ".join(f"{qid}({rsnp}:r2={val:.3f})" for val, qid, rsnp in same_partners)
                if same_partners else "None"
            )
            if missing_same:
                q["SameChr_HighLD_Partners"] += f"; missing_pairs={missing_same}"

        q["QC_Flag"] = "PASS" if not flags else ",".join(flags)

        # Retain the regional classification for auditable before/after comparisons.
        if q["QC_Flag"] != "PASS":
            q["Regional_Tier"] = "Tier 3"
        elif tier1_supported(q["N_CampA_Bonf"], q["N_CampA_Peff"], q["N_CampB"]):
            q["Regional_Tier"] = "Tier 1"
        elif (
            q["N_CampA_Bonf"] >= 1
            or q["N_CampA_Peff"] >= 2
            or (q["N_CampA"] >= 1 and q["N_CampB"] >= 1)
            or q["N_CampB"] >= 2
        ):
            q["Regional_Tier"] = "Tier 2"
        else:
            q["Regional_Tier"] = "Tier 3"

        audit_model_leads(q, r2_map, bim_coords, min_lead_r2, bonf_p, p_eff, gt)
        q["Evidence_Tier"] = q["Regional_Tier"]
        if q["Regional_Tier"] == "Tier 1" and not tier1_supported(
            q["N_Linked_CampA_Bonf"], q["N_Linked_CampA_Peff"], q["N_Linked_CampB"]
        ):
            q["Evidence_Tier"] = "Tier 2"

    # Assign deterministic same-chromosome long-range LD clusters (connected components at r2 >= cluster_cut)
    cluster_cut = float(ccfg.get("samechr_cluster_r2", max(0.60, samechr_r2_cut)))
    by_chr = defaultdict(list)
    for idx_q, q in enumerate(qtls):
        by_chr[q["CHR"]].append(idx_q)
    for ch, idxs in sorted(by_chr.items()):
        if ld_status == "LD_CALC_FAILED":
            for i in idxs:
                qtls[i]["SameChr_LD_Cluster"] = "LD_CALC_FAILED"
                qtls[i]["SameChr_LD_Cluster_Size"] = "NA"
            continue
        adj = {i: set() for i in idxs}
        for pos_a, ia in enumerate(idxs):
            sa = qtls[ia]["Rep_SNP"]
            if sa not in present_snps:
                continue
            for ib in idxs[pos_a + 1:]:
                sb = qtls[ib]["Rep_SNP"]
                if sb not in present_snps:
                    continue
                val = 1.0 if sa == sb else r2_map.get((sa, sb))
                if val is not None and val >= cluster_cut:
                    adj[ia].add(ib)
                    adj[ib].add(ia)
        seen_c = set()
        comps = []
        for i in idxs:
            if i in seen_c:
                continue
            stack = [i]
            comp = []
            seen_c.add(i)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nxt in adj[cur]:
                    if nxt not in seen_c:
                        seen_c.add(nxt)
                        stack.append(nxt)
            comps.append(comp)
        comps.sort(key=lambda c: (min(qtls[i]["Start"] for i in c), min(qtls[i]["QTL_ID"] for i in c)))
        for c_num, comp in enumerate(comps, 1):
            cid = f"Chr{ch}_LD{c_num}"
            csize = len(comp)
            for i in comp:
                qtls[i]["SameChr_LD_Cluster"] = cid
                qtls[i]["SameChr_LD_Cluster_Size"] = csize

    return qtls


def main():
    args = parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    source = source_labels(cfg, args.trait)
    ccfg = cfg["consensus"]
    qc = json.loads(Path(args.qc_json).read_text(encoding="utf-8"))
    bonf_p = float(qc["bonf_p"])
    seed_pad = int(ccfg["seed_pad_bp"])
    max_win_bp = int(ccfg["max_finemap_window_bp"])
    max_win_snps = int(ccfg["max_finemap_snps"])
    min_hom = int(ccfg["qc_min_hom_minor"])
    overrides = ccfg.get("region_overrides", []) or []

    camp_a_raw = [h for p in args.camp_a_sigs for h in load_std_sig(p, CAMP_A_MODELS)]
    camp_b_raw = [h for p in args.camp_b_sigs for h in load_std_sig(p, CAMP_B_MODELS)]
    if cfg.get("pipeline_version") or args.blink_audit or args.mlmm_audit:
        collect_audits(cfg, args.trait, qc, {"blink": args.blink_audit, "mlmm": args.mlmm_audit}, camp_b_raw)
        if any(not cfg["models"][h["MODEL"]] for h in camp_b_raw):
            raise ValueError("Disabled model supplied formal evidence")
    if bool(args.fast3_audit) != bool(args.fast3_withheld):
        raise ValueError("Fast3 needs both the audit and the diagnostic table")
    if args.fast3_audit:
        audit = json.loads(Path(args.fast3_audit).read_text())
        check_consensus_input(audit, Path(args.fast3_withheld), camp_b_raw)
    wanted = {h["SNP"] for h in camp_a_raw + camp_b_raw} | {ov.get("rep_snp") for ov in overrides}

    # Keep the large position list in this process. The worker returns only candidate QC.
    if args.threads > 1 and wanted:
        with ProcessPoolExecutor(max_workers=1) as pool:
            qc_rows = pool.submit(read_variant_qc, args.var_stats, wanted)
            bim_coords, offsets, m_total, bim_pos_by_chr = read_marker_map(args.bfile, wanted)
            vstats = qc_rows.result()
    else:
        vstats = read_variant_qc(args.var_stats, wanted)
        bim_coords, offsets, m_total, bim_pos_by_chr = read_marker_map(args.bfile, wanted)

    gt = count_variants(args, offsets, m_total, vstats, min_hom)
    hits = screen_hits(args, cfg, qc, camp_a_raw + camp_b_raw, bim_coords, gt)
    qtls = infer_regions(args, cfg, qc, hits, bim_coords, vstats, gt)
    if args.out_fast3_sensitivity:
        reduced = [h for h in hits if h["MODEL"] != "fast3_qtn"]
        control = qtls if len(reduced) == len(hits) else infer_regions(
            args, cfg, qc, reduced, bim_coords, vstats, gt)
        write_fast3_sensitivity(args.out_fast3_sensitivity, args.trait, qtls, control)

    # Single-elevation Stage 04 back-mounting & Env_Specific_SingleLocus_Peaks
    env_traits = {}
    for spec in args.camp_a_single_env:
        if ":" in spec:
            tr, gp = spec.split(":", 1)
            if Path(gp).is_file():
                env_traits[tr] = gp
    k_traits = max(1, len(env_traits))
    study_bonf = bonf_p / k_traits
    env_peaks = []
    # Scan single-env gwas files once to attach min_P inside QTLs AND record Bonf peaks
    qtl_env_min = {q["QTL_ID"]: {tr: 1.0 for tr in env_traits} for q in qtls}
    for tr, gp in env_traits.items():
        with open(gp, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                ch = norm_chr(row.get("CHR", ""))
                bp = safe_float(row.get("BP", ""))
                pv = safe_float(row.get("P", ""), 1.0)
                if not ch or bp is None:
                    continue
                bp_i = int(bp)
                for q in qtls:
                    if q["CHR"] == ch and q["Start"] <= bp_i <= q["End"] and pv < qtl_env_min[q["QTL_ID"]][tr]:
                        qtl_env_min[q["QTL_ID"]][tr] = pv
                if pv < bonf_p:
                    in_t12 = any(q["Evidence_Tier"] in ("Tier 1", "Tier 2") and q["CHR"] == ch and q["Start"] <= bp_i <= q["End"] for q in qtls)
                    env_peaks.append((tr, row["SNP"], ch, bp_i, pv, "Yes" if pv < study_bonf else "No", "Yes" if in_t12 else "No"))

    env_tmp = Path(args.out_env_peaks + ".tmp")
    env_tmp.parent.mkdir(parents=True, exist_ok=True)
    with env_tmp.open("w", encoding="utf-8") as fh:
        fh.write("Trait\tSNP\tCHR\tBP\tP\tPass_StudyWide_Bonf\tCovered_By_Primary_Tier12\n")
        for r in sorted(env_peaks, key=lambda x: (x[0], x[4])):
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.6e}\t{r[5]}\t{r[6]}\n")
    env_tmp.replace(args.out_env_peaks)

    # Sort Master QTL table
    tier_ord = {"Tier 1": 1, "Tier 2": 2, "Tier 3": 3}
    qtls.sort(key=lambda q: (tier_ord[q["Evidence_Tier"]], -(q["N_CampA"] + q["N_CampB"]), q["Min_P"] if q["Min_P"] is not None else 1.0))

    env_cols = [f"MinP_{tr}" for tr in sorted(env_traits.keys())]
    audit_cols = [*COUNT_FIELDS, *SIGNAL_FIELDS,
        "Rep_P", "Rep_P_Model", "Min_P_SNP", "Min_P_Model", "Rep_Nominations",
        "REMMAX_Fit", "REMMAX_BH_Exploratory",
        "SameChr_LD_Cluster", "SameChr_LD_Cluster_Size",
        "CampA_Bonf_Models", "CampA_Peff_Models",
        "Regional_Tier", "N_Linked_CampA_Bonf", "N_Linked_CampA_Peff", "N_Linked_CampB",
        "Model_Lead_r2", "Tier1_Min_Lead_r2", "StudyWide_Model", "Primary_Model_Min_P",
        "Model_Lead_r2_Pheno", "Model_Lead_N_Pheno", "Lead_LD_Sensitivity",
    ]
    m_tmp = Path(args.out_master + ".tmp")
    with m_tmp.open("w", encoding="utf-8") as fh:
        hdr = [
            "QTL_ID", "CHR", "Start", "End", "Length_kb", "Rep_SNP", "Rep_BP", "Min_P", "CampA_Min_P", "Pass_StudyWide_Bonf",
            "N_Hom_Minor", "Lead_F_MISS", "Miss_Audit_Note", "InterChr_LD_Status", "Max_InterChr_r2", "Max_InterChr_Anchor", "Max_SameChr_QTL_r2", "SameChr_HighLD_Partners", "QC_Flag",
            "N_CampA", "N_CampA_Bonf", "N_CampA_Peff", "CampA_Models", "N_CampB", "CampB_Models",
            "QEI_Hit", "REMMAX_Epi_Hit", "REMMAX_Exploratory_1e8", "Evidence_Tier", "Model_Lead_SNPs"
        ] + audit_cols + env_cols + list(source)
        fh.write("\t".join(hdr) + "\n")
        for q in qtls:
            base = [
                q["QTL_ID"], q["CHR"], q["Start"], q["End"], q["Length_kb"], q["Rep_SNP"], q["Rep_BP"],
                f"{q['Min_P']:.3e}" if q["Min_P"] is not None else "NA",
                f"{q['CampA_Min_P']:.3e}" if q["CampA_Min_P"] is not None else "NA",
                q["Pass_StudyWide_Bonf"],
                q["N_Hom_Minor"], f"{q['Lead_F_MISS']:.4f}" if q["Lead_F_MISS"] is not None else "NA", q["Miss_Audit_Note"],
                q["InterChr_LD_Status"], q["Max_InterChr_r2"], q["Max_InterChr_Anchor"], q["Max_SameChr_QTL_r2"], q["SameChr_HighLD_Partners"], q["QC_Flag"],
                q["N_CampA"], q["N_CampA_Bonf"], q["N_CampA_Peff"], q["CampA_Models"], q["N_CampB"], q["CampB_Models"],
                q["QEI_Hit"], q["REMMAX_Epi_Hit"], q["REMMAX_Exploratory_1e8"], q["Evidence_Tier"], q["Model_Lead_SNPs"]
            ] + [q[c] for c in audit_cols] + [f"{qtl_env_min[q['QTL_ID']][tr]:.3e}" for tr in sorted(env_traits.keys())]
            fh.write("\t".join(map(str, [*base, *source.values()])) + "\n")
    m_tmp.replace(args.out_master)

    # Epistasis pairs table linked to consensus QTLs
    epi_tmp = Path(args.out_epi_pairs + ".tmp")
    with epi_tmp.open("w", encoding="utf-8") as fh:
        fh.write("QTL_ID\tSNP1\tCHR1\tBP1\tSNP2\tCHR2\tBP2\tP\tBH_FDR_FullSet\tSIG_BONF\tSIG_BH_FDR\tEXPLORATORY_1E8\n")
        for q in qtls:
            for rp in q["Anchor_List"]:
                fh.write(f"{q['QTL_ID']}\t{rp['SNP1']}\t{rp['CHR1']}\t{rp['BP1']}\t{rp['SNP2']}\t{rp['CHR2']}\t{rp['BP2']}\t"
                         f"{rp['P']:.4e}\t{rp['FDR']:.4e}\t{rp['SIG_BONF']}\t{rp['SIG_BH_FDR']}\t{rp['EXP_1E8']}\n")
    epi_tmp.replace(args.out_epi_pairs)

    # Build <= 500kb / <= 8000-SNP fine-mapping windows and Tier 1/2 BED
    import bisect
    chrom_map = read_chrom_map(cfg.get("input", {}).get("chrom_map"))
    anchors_cfg = cfg.get("finemapping", {}).get("conditional_anchors", []) or []
    t12 = [q for q in qtls if q["Evidence_Tier"] in ("Tier 1", "Tier 2")]
    win_rows = []
    bed_rows = []
    for q in t12:
        ch = q["CHR"]
        positions = bim_pos_by_chr.get(ch, [])
        bed_rows.append((vcf_chrom(cfg, ch), max(0, q["Start"] - 1), q["End"], q["QTL_ID"]))
        if (q["End"] - q["Start"]) <= max_win_bp:
            cand_ivs = [(q["Start"], q["End"], "full_qtl")]
        else:
            # Only intervals overlapping this QTL can seed its windows.
            seeds = [(h["BP"], h["BP"]) for h in q["Hits"]]
            for anc in anchors_cfg:
                if parse_rice_chrom(anc["chrom"], chrom_map) == ch:
                    seeds.append((int(anc["start"]), int(anc["end"])))
            sub = sorted((max(q["Start"], s - seed_pad), min(q["End"], e + seed_pad))
                         for s, e in seeds if s <= q["End"] and e >= q["Start"])
            cand_ivs = []
            for s, e in sub:
                if not cand_ivs or s > cand_ivs[-1][1] or (max(cand_ivs[-1][1], e) - cand_ivs[-1][0]) > max_win_bp:
                    cand_ivs.append([s, e, "subpeak"])
                else:
                    cand_ivs[-1][1] = max(cand_ivs[-1][1], e)
        # Split any window > max_win_bp or > max_win_snps into tiles
        idx = 1
        for ws, we, src in cand_ivs:
            lo_i = bisect.bisect_left(positions, ws)
            hi_i = bisect.bisect_right(positions, we)
            if (we - ws) <= max_win_bp and (hi_i - lo_i) <= max_win_snps:
                win_rows.append((f"{q['QTL_ID']}_w{idx}", q["QTL_ID"], ch, ws, we, src))
                idx += 1
            else:
                # Tile cleanly enforcing BOTH max_win_bp AND max_win_snps caps
                cur_s = ws
                while cur_s <= we:
                    cur_e = min(we, cur_s + max_win_bp)
                    c_lo = bisect.bisect_left(positions, cur_s)
                    c_hi = bisect.bisect_right(positions, cur_e)
                    if (c_hi - c_lo) > max_win_snps:
                        cur_e = max(cur_s, positions[c_lo + max_win_snps - 1])
                    win_rows.append((f"{q['QTL_ID']}_w{idx}", q["QTL_ID"], ch, cur_s, cur_e, f"{src}_tiled"))
                    idx += 1
                    cur_s = cur_e + 1

    w_tmp = Path(args.out_windows + ".tmp")
    with w_tmp.open("w", encoding="utf-8") as fh:
        fh.write("name\tQTL_ID\tchrom\tstart\tend\tsource\n")
        for w in win_rows:
            fh.write("\t".join(map(str, w)) + "\n")
    w_tmp.replace(args.out_windows)

    b_tmp = Path(args.out_bed + ".tmp")
    with b_tmp.open("w", encoding="utf-8") as fh:
        for ch_s, bs, be, qid in bed_rows:
            fh.write(f"{ch_s}\t{bs}\t{be}\t{qid}\n")
    b_tmp.replace(args.out_bed)

    print(f"[Stage08 Consensus] Total={len(qtls)} T1={sum(q['Evidence_Tier']=='Tier 1' for q in qtls)} T2={sum(q['Evidence_Tier']=='Tier 2' for q in qtls)} Windows={len(win_rows)}")


if __name__ == "__main__":
    main()
