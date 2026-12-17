#!/usr/bin/env python3
"""Stage 09: Same-model (GEMMA LMM) local & chromosome-level Lead-SNP & anchor-gene conditional sensitivity check."""
from __future__ import annotations

import argparse
import csv
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import yaml

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from vcf_depth import has_format_dp, region_calls, call_group
else:
    from ..vcf_depth import has_format_dp, region_calls, call_group


def anchor_untyped(prefix, vcf, anc, fam_iids, pheno_ok_idx, has_dp, defaults):
    """Require known indicator values for every phenotyped sample in the same model."""
    miss_cut = float(anc.get("untyped_miss_cut", defaults.get("untyped_miss_cut", 0.2)))
    dp_cut = float(anc.get("untyped_dp_cut", defaults.get("untyped_dp_cut", 2.0)))
    if dp_cut > 0 and not has_dp:
        return "FORMAT_DP_ABSENT", {}
    reg = f"{anc['chrom']}:{anc['start']}-{anc['end']}"
    calls, depths, sites = region_calls(prefix, vcf, reg, fam_iids, has_dp)
    if not sites:
        return "NO_VARIANTS", {}
    groups = {s: call_group(calls[s], depths[s], miss_cut, dp_cut) for s in fam_iids}
    if any(groups[fam_iids[i]] == "Depth_Missing" for i in pheno_ok_idx):
        return "INCOMPLETE_ANCHOR_DP", {}
    values = {s: float(groups[s] == "Untyped") for s in fam_iids}
    if len({values[fam_iids[i]] for i in pheno_ok_idx}) < 2:
        return "SKIPPED_INVARIANT_ANCHOR", {}
    return "OK", values


def safe_float(v):
    try:
        x = float(v)
        return None if (math.isnan(x) or math.isinf(x)) else x
    except Exception:
        return None


def fmt_p(v):
    return f"{v:.4e}" if v is not None else "NA"


def extract_snp_dosage_plink(bfile: str, snp: str, fam_iids: list[str], tmpd: Path, sif: str, bind: str):
    """Extract clean genotype dosage (0/1/2) & missing indicator from PLINK bfile (guaranteed SNP ID alignment)."""
    outp = tmpd / "lead_dos"
    cmd = [
        "singularity", "exec", "-B", bind, sif, "plink",
        "--bfile", bfile, "--snp", snp, "--recode", "A",
        "--keep-allele-order", "--allow-no-sex", "--allow-extra-chr",
        "--out", str(outp),
    ]
    proc = subprocess.run(cmd, check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    raw_p = Path(str(outp) + ".raw")
    if proc.returncode != 0 or not raw_p.is_file():
        return None, None
    gt_dos, gt_miss = {}, {}
    with raw_p.open(encoding="utf-8") as fh:
        hdr = fh.readline().split()
        if len(hdr) < 7:
            return None, None
        for line in fh:
            ps = line.split()
            if len(ps) < 7:
                continue
            iid, val = ps[1], ps[6]
            if val == "NA":
                gt_dos[iid], gt_miss[iid] = 0.0, 1.0
            else:
                try:
                    gt_dos[iid], gt_miss[iid] = float(val), 0.0
                except Exception:
                    gt_dos[iid], gt_miss[iid] = 0.0, 1.0
    if not gt_dos:
        return None, None
    # Fill any fam sample absent from .raw as missing
    for iid in fam_iids:
        if iid not in gt_dos:
            gt_dos[iid], gt_miss[iid] = 0.0, 1.0
    return gt_dos, gt_miss


def load_gemma_baseline(gwas_path: str, target_qtls: list[dict], local_pad: int) -> dict[str, tuple[str, float | None]]:
    """Compute same-model (GEMMA) baseline minimum P inside each QTL's local window [Start-pad, End+pad]."""
    out: dict[str, tuple[str, float | None]] = {q["QTL_ID"]: ("NA", None) for q in target_qtls}
    if not target_qtls:
        return out
    by_chr: dict[str, list[tuple[str, int, int]]] = {}
    for q in target_qtls:
        ch = str(q["CHR"]).replace("Chr", "").replace("chr", "")
        st = max(1, int(float(q["Start"])) - local_pad)
        en = int(float(q["End"])) + local_pad
        by_chr.setdefault(ch, []).append((q["QTL_ID"], st, en))

    with open(gwas_path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if not {"SNP", "CHR", "BP", "P", "MODEL"} <= set(rd.fieldnames or []):
            raise ValueError("Incomplete gemma_lmm baseline table")
        for row in rd:
            if row["MODEL"] != "gemma_lmm":
                raise ValueError(f"Expected gemma_lmm baseline at line {rd.line_num}, got {row['MODEL']}")
            ch = str(row.get("CHR", "")).replace("Chr", "").replace("chr", "")
            if ch not in by_chr:
                continue
            bp = safe_float(row.get("BP"))
            pv = safe_float(row.get("P"))
            if bp is None or pv is None or pv <= 0:
                continue
            bp_i = int(bp)
            snp = row.get("SNP", "NA")
            for qid, st, en in by_chr[ch]:
                if st <= bp_i <= en:
                    cur_s, cur_p = out[qid]
                    if cur_p is None or pv < cur_p:
                        out[qid] = (snp, pv)
    return out


def parse_gemma_assoc(assoc: Path, exclude_snp: str, local_lo: int, local_hi: int):
    """Parse GEMMA cond.assoc.txt returning detailed counts & peaks AFTER excluding exclude_snp.

    Returns (n_total_snps, n_other_snps, n_local_snps, loc_top, loc_minp, chr_top, chr_minp).
    """
    if not assoc.is_file():
        return 0, 0, 0, "NA", None, "NA", None
    n_total = 0
    n_other = 0
    n_local = 0
    loc_top, loc_p = "NA", None
    chr_top, chr_p = "NA", None
    with assoc.open(encoding="utf-8") as af:
        for row in csv.DictReader(af, delimiter="\t"):
            rs = row.get("rs", "")
            pv = safe_float(row.get("p_wald"))
            ps = safe_float(row.get("ps"))
            if pv is None or pv <= 0:
                continue
            n_total += 1
            if rs == exclude_snp:
                continue
            n_other += 1
            if chr_p is None or pv < chr_p:
                chr_p, chr_top = pv, rs
            if ps is not None:
                bp_i = int(ps)
                if local_lo <= bp_i <= local_hi:
                    n_local += 1
                    if loc_p is None or pv < loc_p:
                        loc_p, loc_top = pv, rs
    return n_total, n_other, n_local, loc_top, loc_p, chr_top, chr_p


def run_gemma(bfile, args, cov, miss, n_observed, label):
    """Use the same response and observed samples as the Stage 04 baseline."""
    command = [
        "singularity", "exec", "-B", args.bind, args.sif, "gemma",
        "-bfile", str(bfile), "-p", args.gemma_pheno, "-k", args.kin, "-c", str(cov),
        "-lmm", "1", "-miss", str(miss), "-maf", "0.01", "-hwe", "0",
        "-outdir", str(bfile.parent), "-o", label,
    ]
    result = subprocess.run(command, text=True, capture_output=True)
    if result.returncode == 0:
        count = re.search(r"number of analyzed individuals\s*=\s*(\d+)", result.stdout)
        if not count or int(count.group(1)) != n_observed:
            raise ValueError(f"{label}: conditional GEMMA sample count differs from Stage 02")
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--bfile", required=True)
    p.add_argument("--kin", required=True)
    p.add_argument("--q-gemma", required=True)
    p.add_argument("--gemma-pheno", required=True)
    p.add_argument("--raw-vcf", required=True)
    p.add_argument("--gwas-gemma", default="", help="Baseline GEMMA summary stats for same-model local comparison")
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    fcfg = cfg.get("finemapping", {})
    enable = cfg.get("models", {}).get("conditional_lmm", fcfg.get("enable_conditional_lmm", True))
    cond_tiers = set(fcfg.get("conditional_tiers", ["Tier 1", "Tier 2"]))
    local_pad = int(fcfg.get("conditional_local_pad_bp", 500000))
    scan_pad = max(local_pad, int(fcfg.get("conditional_scan_pad_bp", 1000000)))
    gemma_miss = cfg["qc"]["gemma_miss"]
    anchors = fcfg.get("conditional_anchors", []) or []

    targets = []
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("Evidence_Tier") in cond_tiers:
                targets.append(r)

    hdr = (
        "Mode\tQTL_ID\tEvidence_Tier\tChrom\tCondition_Covariate\tBaseline_MinP\t"
        "Baseline_GEMMA_Local_MinP\tN_Local_SNPs_Tested\tLocal_Conditional_TopSNP\tLocal_Conditional_MinP\t"
        "Conditional_TopSNP\tConditional_MinP\tStatus\tInterpretation_Boundary\n"
    )
    rows = [hdr]
    if not enable or not targets:
        tmp = Path(args.out + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        tmp.write_text("".join(rows), encoding="utf-8")
        tmp.replace(args.out)
        print("[Stage09 cond_lmm] 0 eligible QTLs or disabled -> empty summary.")
        return

    fam_iids = [l.split()[1] for l in open(args.bfile + ".fam", encoding="utf-8") if l.strip()]
    base_cov = [l.strip().split() for l in open(args.q_gemma, encoding="utf-8") if l.strip()]
    values = Path(args.gemma_pheno).read_text().splitlines()
    if len(values) != len(fam_iids) or len(base_cov) != len(fam_iids):
        raise ValueError("GEMMA phenotype and covariates must match the full FAM")
    pheno_ok_idx = [i for i, value in enumerate(values) if value != "NA"]
    if any(safe_float(values[i]) is None for i in pheno_ok_idx):
        raise ValueError("Expected finite GEMMA measurements or NA")

    gemma_base = load_gemma_baseline(args.gwas_gemma, targets, local_pad)
    prefix = ["singularity", "exec", "-B", args.bind, args.sif]
    has_dp = has_format_dp(prefix, args.raw_vcf) if anchors else False

    chr_tmp_root = Path(tempfile.mkdtemp(prefix="cond_lmm_all_"))
    n_ok = n_fail = 0
    try:
        for q in targets:
            qid = q["QTL_ID"]
            tier = q["Evidence_Tier"]
            ch = str(q["CHR"]).replace("Chr", "").replace("chr", "")
            snp = q["Rep_SNP"]
            q_st = int(float(q["Start"]))
            q_en = int(float(q["End"]))
            local_lo = max(1, q_st - local_pad)
            local_hi = q_en + local_pad
            scan_lo = max(1, q_st - scan_pad)
            scan_hi = q_en + scan_pad
            _, base_gemma_p = gemma_base.get(qid, ("NA", None))

            tmpd = Path(tempfile.mkdtemp(prefix=f"cond_{qid}_", dir=chr_tmp_root))
            try:
                # Slice exact local window [Start - scan_pad, End + scan_pad] (same-locus conditional check, ~20x faster than whole-chr!)
                c_bfile = tmpd / "win_geno"
                p_win = subprocess.run(
                    ["singularity", "exec", "-B", args.bind, args.sif, "plink", "--bfile", args.bfile,
                     "--chr", ch, "--from-bp", str(scan_lo), "--to-bp", str(scan_hi),
                     "--make-bed", "--keep-allele-order", "--allow-no-sex", "--allow-extra-chr",
                     "--out", str(c_bfile)],
                    check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                )
                if p_win.returncode != 0 or not Path(str(c_bfile) + ".bed").is_file():
                    n_fail += 1
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tFAILED_PLINK_WIN\tConditional_Failed_DoNotInterpret\n"
                    )
                    continue
                # Keep the window FAM intact. The response, kinship and PCs are positional.
                window_fam = c_bfile.with_suffix(".fam").read_text().splitlines()
                if [line.split()[1] for line in window_fam] != fam_iids:
                    raise ValueError(f"{qid}: PLINK window sample order differs from the full FAM")

                # Extract clean genotype dosage from local window PLINK bfile (fallback to full bfile / raw VCF)
                gt_dos, gt_miss = extract_snp_dosage_plink(str(c_bfile), snp, fam_iids, tmpd, args.sif, args.bind)
                if gt_dos is None:
                    gt_dos, gt_miss = extract_snp_dosage_plink(args.bfile, snp, fam_iids, tmpd, args.sif, args.bind)
                if gt_dos is None:
                    s_csv = ",".join(fam_iids)
                    res = subprocess.run(
                        ["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
                         "-s", s_csv, "-r", f"Chr{ch}:{q['Rep_BP']}-{q['Rep_BP']}", "-f", "[%SAMPLE\t%GT\n]", args.raw_vcf],
                        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False,
                    )
                    gt_dos, gt_miss = {}, {}
                    for line in res.stdout.splitlines():
                        ps = line.split("\t")
                        if len(ps) < 2:
                            continue
                        gt = ps[1]
                        if gt in ("0/0", "0|0"): gt_dos[ps[0]], gt_miss[ps[0]] = 0.0, 0.0
                        elif gt in ("0/1", "1/0", "0|1", "1|0"): gt_dos[ps[0]], gt_miss[ps[0]] = 1.0, 0.0
                        elif gt in ("1/1", "1|1"): gt_dos[ps[0]], gt_miss[ps[0]] = 2.0, 0.0
                        else: gt_dos[ps[0]], gt_miss[ps[0]] = 0.0, 1.0

                dos_pheno = [gt_dos.get(fam_iids[i], 0.0) for i in pheno_ok_idx]
                miss_pheno = [gt_miss.get(fam_iids[i], 1.0) for i in pheno_ok_idx]
                if len(set(dos_pheno)) < 2:
                    n_fail += 1
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tSKIPPED_INVARIANT_SNP\tConditional_NotRun_InvariantCovariate\n"
                    )
                    continue

                # CRITICAL: only include missingness indicator when strictly polymorphic among phenotyped samples!
                # Including an all-0 missingness column for 0%-missing lead SNPs makes GEMMA's covariate matrix singular!
                include_miss_col = len(set(miss_pheno)) >= 2

                cov_p = tmpd / "cov_cond.txt"
                with cov_p.open("w", encoding="utf-8") as cf:
                    for i, iid in enumerate(fam_iids):
                        extra = [str(gt_dos.get(iid, 0.0))]
                        if include_miss_col:
                            extra.append(str(gt_miss.get(iid, 1.0)))
                        cf.write("\t".join(base_cov[i] + extra) + "\n")

                g_proc = run_gemma(c_bfile, args, cov_p, gemma_miss, len(pheno_ok_idx), "cond")
                assoc = tmpd / "cond.assoc.txt"
                n_total, n_other, n_local, loc_top, loc_p, chr_top, chr_p = parse_gemma_assoc(assoc, snp, local_lo, local_hi)
                if g_proc.returncode != 0 or n_total == 0:
                    n_fail += 1
                    err_lines = (g_proc.stderr or g_proc.stdout or "").strip().splitlines()
                    err_tail = " | ".join(err_lines[-2:]) if err_lines else f"rc={g_proc.returncode}"
                    print(f"[Stage09 cond_lmm WARN] {qid} ({snp}) GEMMA failed: {err_tail}")
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tFAILED_GEMMA\tConditional_Failed_DoNotInterpret\n"
                    )
                elif n_other == 0 or chr_p is None:
                    n_fail += 1
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tNO_VALID_CONDITIONAL_RESULT\tOnly_Conditioned_SNP_Present\n"
                    )
                elif n_local == 0 or loc_p is None:
                    n_fail += 1
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\t{chr_top}\t{fmt_p(chr_p)}\tNO_VALID_LOCAL_SNP\tNo_Other_SNP_In_Local500kb\n"
                    )
                elif args.gwas_gemma and base_gemma_p is None:
                    n_ok += 1
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"NA\t{n_local}\t{loc_top}\t{fmt_p(loc_p)}\t{chr_top}\t{fmt_p(chr_p)}\t"
                        f"BASELINE_MISSING\tConditional_Valid_But_Baseline_GEMMA_Missing\n"
                    )
                else:
                    n_ok += 1
                    rows.append(
                        f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t{n_local}\t{loc_top}\t{fmt_p(loc_p)}\t{chr_top}\t{fmt_p(chr_p)}\t"
                        f"OK\tSameModel_GEMMA_Local1Mb_Conditional_Diagnostic\n"
                    )

                # Anchor gene sensitivity check (raw Untyped indicator, only if polymorphic)
                for anc in anchors:
                    if anc.get("chrom") != f"Chr{ch}":
                        continue
                    anchor_status, untyped_map = anchor_untyped(
                        prefix, args.raw_vcf, anc, fam_iids, pheno_ok_idx, has_dp,
                        cfg.get("gene_prioritization", {}))
                    if anchor_status != "OK":
                        rows.append(
                            f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                            f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\t{anchor_status}\tAnchor_Not_Tested\n"
                        )
                        continue
                    anc_cov_p = tmpd / f"cov_{anc['name']}.txt"
                    with anc_cov_p.open("w", encoding="utf-8") as acf:
                        for i, iid in enumerate(fam_iids):
                            acf.write("\t".join(base_cov[i] + [str(untyped_map[iid])]) + "\n")
                    aproc = run_gemma(c_bfile, args, anc_cov_p, gemma_miss, len(pheno_ok_idx), f"cond_{anc['name']}")
                    a_assoc = tmpd / f"cond_{anc['name']}.assoc.txt"
                    an_tot, an_other, an_loc, aloc_top, aloc_p, achr_top, achr_p = parse_gemma_assoc(a_assoc, "", local_lo, local_hi)
                    if aproc.returncode != 0 or an_tot == 0:
                        rows.append(
                            f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                            f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tFAILED_GEMMA\tConditional_Failed_DoNotInterpret\n"
                        )
                    elif an_other == 0 or achr_p is None:
                        rows.append(
                            f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                            f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tNO_VALID_CONDITIONAL_RESULT\tNo_Valid_SNPs\n"
                        )
                    elif an_loc == 0 or aloc_p is None:
                        rows.append(
                            f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                            f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\t{achr_top}\t{fmt_p(achr_p)}\tNO_VALID_LOCAL_SNP\tNo_SNP_In_Local500kb\n"
                        )
                    else:
                        rows.append(
                            f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                            f"{fmt_p(base_gemma_p)}\t{an_loc}\t{aloc_top}\t{fmt_p(aloc_p)}\t{achr_top}\t{fmt_p(achr_p)}\t"
                            f"OK\tSensitivity_Linkage_vs_Independence_Open\n"
                        )
            finally:
                shutil.rmtree(tmpd, ignore_errors=True)
    finally:
        shutil.rmtree(chr_tmp_root, ignore_errors=True)

    tmp = Path(args.out + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(rows), encoding="utf-8")
    tmp.replace(args.out)
    print(f"[Stage09 cond_lmm] wrote {len(rows)-1} conditional checks (OK={n_ok}, Failed/Skipped={n_fail}).")


if __name__ == "__main__":
    main()
