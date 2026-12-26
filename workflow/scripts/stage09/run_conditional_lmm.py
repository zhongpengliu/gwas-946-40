#!/usr/bin/env python3
"""Stage 09: Same-model (GEMMA LMM) local & chromosome-level Lead-SNP & anchor-gene conditional sensitivity check."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import parse_rice_chrom, read_chrom_map, vcf_chrom
from workflow.scripts.stage04.standardize_gwas import coord, gemma_counts, read_bim
from workflow.scripts.stage09.split_checks import split_pairs, write_split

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


def read_leads(prefix, positions, ids):
    """Read A1 copies directly from SNP-major BED. A position alone never identifies a SNP."""
    with open(f"{prefix}.fam", encoding="utf-8") as stream:
        fam = [line.split() for line in stream]
    if (not ids or len(set(ids)) != len(ids) or any(len(r) != 6 for r in fam)
            or [r[1] for r in fam] != ids):
        raise ValueError(f"Invalid or reordered FAM: {prefix}")
    stride = (len(ids) + 3) // 4
    bed = Path(f"{prefix}.bed")
    found = {}
    count = 0
    with open(f"{prefix}.bim", encoding="utf-8") as bim, bed.open("rb") as data:
        if data.read(3) != bytes((108, 27, 1)):
            raise ValueError(f"Expected SNP-major PLINK BED: {bed}")
        for count, line in enumerate(bim, 1):
            chrom, snp, _, bp, a1, a2 = line.split()
            if snp not in positions:
                continue
            coordinate = (chrom.lower().removeprefix("chr"), int(bp))
            if snp in found or positions[snp] != coordinate or a1 == a2 or not {a1, a2} <= set("ACGT"):
                raise ValueError(f"Ambiguous or inconsistent lead: {snp} in {prefix}")
            data.seek(3 + (count - 1) * stride)
            block = data.read(stride)
            if len(block) != stride:
                raise ValueError(f"Truncated BED: {bed}")
            # PLINK codes 00=A1/A1, 01=missing, 10=heterozygous, 11=A2/A2.
            dosage = tuple((2, None, 1, 0)[(block[i // 4] >> (2 * (i % 4))) & 3] for i in range(len(ids)))
            found[snp] = (a1, a2, dosage)
    if bed.stat().st_size != 3 + stride * count or found.keys() != positions.keys():
        raise ValueError(f"Invalid BED dimensions or missing lead: {prefix}")
    return found


def window_dosage(prefix, snp, coordinate, ids, reference):
    record = read_leads(prefix, {snp: coordinate}, ids)[snp]
    if record != reference:
        raise ValueError(f"Window and full panel alleles or calls disagree for {snp}")
    return record[2]


def gemma_p(value):
    """Apply the same floor as Stage 04, excluding GEMMA's non-estimable rows."""
    if value.lower() in ("na", "nan", "-nan", "+nan"):
        return None
    p = float(value)
    if not 0 <= p <= 1:
        raise ValueError(f"Invalid GEMMA P: {value}")
    return max(p, 1e-300)


def load_gemma_baseline(gwas_path: str, target_qtls: list[dict], local_pad: int, markers=None) -> dict[str, tuple[str, float | None]]:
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

    expected = {q["Rep_SNP"]: (str(q["CHR"]).lower().removeprefix("chr"), int(q["Rep_BP"]))
                for q in target_qtls if markers and q["Rep_SNP"] in markers}
    seen = set()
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
            if None in row or None in row.values():
                raise ValueError(f"Malformed GEMMA baseline at line {rd.line_num}")
            pv = gemma_p(row["P"])
            if row["SNP"] in expected:
                if expected[row["SNP"]] != (ch, int(row["BP"])) or row["SNP"] in seen:
                    raise ValueError(f"Ambiguous GEMMA baseline for {row['SNP']}")
                seen.add(row["SNP"])
                markers[row["SNP"]] = pv
            if pv is None:
                continue
            bp_i = int(row["BP"])
            snp = row.get("SNP", "NA")
            for qid, st, en in by_chr[ch]:
                if st <= bp_i <= en:
                    cur_s, cur_p = out[qid]
                    if cur_p is None or pv < cur_p:
                        out[qid] = (snp, pv)
    return out


EMPTY_SCAN = (0, 0, 0, "NA", None, "NA", None)


def parse_gemma_assoc(label: Path, prefix: Path, observed: int, exclude_snp: str, local_lo: int, local_hi: int, markers=None):
    """Parse GEMMA cond.assoc.txt returning detailed counts & peaks AFTER excluding exclude_snp.

    Returns (n_total_snps, n_other_snps, n_local_snps, loc_top, loc_minp, chr_top, chr_minp).
    """
    assoc = Path(f"{label}.assoc.txt")
    if not assoc.is_file():
        return EMPTY_SCAN
    variants = read_bim(f"{prefix}.bim")
    total, tested, samples = gemma_counts(f"{label}.log.txt", None, chromosome=True)
    if total != len(variants) or samples != observed:
        raise ValueError(f"Inconsistent conditional GEMMA log: {label}")
    n_total = 0
    n_other = 0
    n_local = 0
    loc_top, loc_p = "NA", None
    chr_top, chr_p = "NA", None
    with assoc.open(encoding="utf-8") as af:
        reader = csv.DictReader(af, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not {"chr", "rs", "ps", "allele1", "allele0", "p_wald"} <= set(fields):
            raise ValueError(f"Incomplete conditional GEMMA header: {assoc}")
        for row in reader:
            if None in row or None in row.values() or not row["rs"].strip():
                raise ValueError(f"Malformed GEMMA result at line {reader.line_num}")
            rs, ps = row["rs"], int(row["ps"])
            variant = variants.pop(rs, None)
            if (variant is None or coord(row["chr"], row["ps"]) != variant[:2]
                    or {row["allele1"], row["allele0"]} != set(variant[2:])):
                raise ValueError(f"Duplicate or mismatched conditional marker {rs}: {assoc}")
            pv = gemma_p(row["p_wald"])
            if pv is None:
                continue
            n_total += 1
            if rs == exclude_snp:
                continue
            n_other += 1
            if markers is not None and rs in markers:
                markers[rs] = pv
            if chr_p is None or pv < chr_p:
                chr_p, chr_top = pv, rs
            if local_lo <= ps <= local_hi:
                n_local += 1
                if loc_p is None or pv < loc_p:
                    loc_p, loc_top = pv, rs
    if total - len(variants) != tested:
        raise ValueError(f"Conditional GEMMA row count differs from log: {assoc}")
    return n_total, n_other, n_local, loc_top, loc_p, chr_top, chr_p


def run_gemma(bfile, args, cov, miss, n_observed, label):
    """Use the same response and observed samples as the Stage 04 baseline."""
    command = [
        args.container, "exec", "-B", args.bind, args.sif, "gemma",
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
    p.add_argument("--container", choices=("singularity","apptainer"), default="singularity")
    p.add_argument("--out", required=True)
    p.add_argument("--out-split", help="Separate diagnostic table for reciprocal checks of split siblings")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    fcfg = cfg.get("finemapping", {})
    enable = cfg.get("models", {}).get("conditional_lmm", fcfg.get("enable_conditional_lmm", True))
    cond_tiers = set(fcfg.get("conditional_tiers", ["Tier 1", "Tier 2"]))
    local_pad = int(fcfg.get("conditional_local_pad_bp", 500000))
    scan_pad = max(local_pad, int(fcfg.get("conditional_scan_pad_bp", 1000000)))
    gemma_miss = cfg["qc"]["gemma_miss"]
    chrom_map = read_chrom_map(cfg.get("input", {}).get("chrom_map"))
    anchors = fcfg.get("conditional_anchors", []) or []

    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        qtls = list(csv.DictReader(fh, delimiter="\t"))
    peers = split_pairs(qtls, cond_tiers) if args.out_split and enable else {}
    targets = [q for q in qtls if q["Evidence_Tier"] in cond_tiers or q["QTL_ID"] in peers]
    # Workers update disjoint per-condition dictionaries. No extra fit for an existing lead.
    results = {qid: {r["Rep_SNP"]: None for r in group} for qid, group in peers.items()}
    baseline = {snp: None for group in results.values() for snp in group}

    hdr = (
        "Mode\tQTL_ID\tEvidence_Tier\tChrom\tCondition_Covariate\tBaseline_MinP\t"
        "Baseline_GEMMA_Local_MinP\tN_Local_SNPs_Tested\tLocal_Conditional_TopSNP\tLocal_Conditional_MinP\t"
        "Conditional_TopSNP\tConditional_MinP\tStatus\tInterpretation_Boundary\n"
    )
    rows = [hdr]
    if not enable or not targets:
        if args.out_split:
            write_split(args.out_split, [], {}, {}, {}, 0)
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

    positions = {q["Rep_SNP"]: (q["CHR"].lower().removeprefix("chr"), int(q["Rep_BP"])) for q in targets}
    if len(positions) != len(targets) or len({q["QTL_ID"] for q in targets}) != len(targets):
        raise ValueError("Duplicate conditional QTL or lead")
    panel = read_leads(args.bfile, positions, fam_iids)
    gemma_base = load_gemma_baseline(args.gwas_gemma, targets, local_pad, baseline)
    prefix = [args.container, "exec", "-B", args.bind, args.sif]
    has_dp = has_format_dp(prefix, args.raw_vcf) if anchors else False

    def fit_qtl(q):
        n_ok = n_fail = 0
        checks = []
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

        tmpd = Path(tempfile.mkdtemp(prefix="cond_"))
        try:
            # Slice exact local window [Start - scan_pad, End + scan_pad] (same-locus conditional check, ~20x faster than whole-chr!)
            c_bfile = tmpd / "win_geno"
            p_win = subprocess.run(
                [args.container, "exec", "-B", args.bind, args.sif, "plink", "--bfile", args.bfile,
                 "--threads", "1", "--chr", ch, "--from-bp", str(scan_lo), "--to-bp", str(scan_hi),
                 "--make-bed", "--keep-allele-order", "--allow-no-sex", "--allow-extra-chr",
                 "--out", str(c_bfile)],
                check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            )
            if p_win.returncode != 0 or not Path(str(c_bfile) + ".bed").is_file():
                n_fail += 1
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tFAILED_PLINK_WIN\tConditional_Failed_DoNotInterpret\n"
                )
                return checks, n_ok, n_fail
            # The window, K, covariates and response must refer to the same ordered samples.
            dosage = window_dosage(c_bfile, snp, positions[snp], fam_iids, panel[snp])
            called = {dosage[i] for i in pheno_ok_idx if dosage[i] is not None}
            if len(called) < 2:
                n_fail += 1
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tSKIPPED_INVARIANT_SNP\tConditional_NotRun_InvariantCovariate\n"
                )
                return checks, n_ok, n_fail

            # A constant missingness column would make the covariate matrix singular.
            include_missing = any(dosage[i] is None for i in pheno_ok_idx)
            cov_p = tmpd / "cov_cond.txt"
            with cov_p.open("w", encoding="utf-8") as cf:
                for covariates, value in zip(base_cov, dosage):
                    extra = [str(float(value or 0))]
                    if include_missing:
                        extra.append(str(float(value is None)))
                    cf.write("\t".join(covariates + extra) + "\n")

            g_proc = run_gemma(c_bfile, args, cov_p, gemma_miss, len(pheno_ok_idx), "cond")
            peaks = EMPTY_SCAN if g_proc.returncode else parse_gemma_assoc(
                tmpd / "cond", c_bfile, len(pheno_ok_idx), snp, local_lo, local_hi, results.get(qid))
            n_total, n_other, n_local, loc_top, loc_p, chr_top, chr_p = peaks
            if g_proc.returncode != 0 or n_total == 0:
                n_fail += 1
                err_lines = (g_proc.stderr or g_proc.stdout or "").strip().splitlines()
                err_tail = " | ".join(err_lines[-2:]) if err_lines else f"rc={g_proc.returncode}"
                print(f"[Stage09 cond_lmm WARN] {qid} ({snp}) GEMMA failed: {err_tail}")
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tFAILED_GEMMA\tConditional_Failed_DoNotInterpret\n"
                )
            elif n_other == 0 or chr_p is None:
                n_fail += 1
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tNO_VALID_CONDITIONAL_RESULT\tOnly_Conditioned_SNP_Present\n"
                )
            elif n_local == 0 or loc_p is None:
                n_fail += 1
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\t{chr_top}\t{fmt_p(chr_p)}\tNO_VALID_LOCAL_SNP\tNo_Other_SNP_In_Local500kb\n"
                )
            elif args.gwas_gemma and base_gemma_p is None:
                n_ok += 1
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"NA\t{n_local}\t{loc_top}\t{fmt_p(loc_p)}\t{chr_top}\t{fmt_p(chr_p)}\t"
                    f"BASELINE_MISSING\tConditional_Valid_But_Baseline_GEMMA_Missing\n"
                )
            else:
                n_ok += 1
                checks.append(
                    f"Lead_SNP_Conditional\t{qid}\t{tier}\tChr{ch}\t{snp}\t{q['Min_P']}\t"
                    f"{fmt_p(base_gemma_p)}\t{n_local}\t{loc_top}\t{fmt_p(loc_p)}\t{chr_top}\t{fmt_p(chr_p)}\t"
                    f"OK\tSameModel_GEMMA_Local1Mb_Conditional_Diagnostic\n"
                )

            if tier not in cond_tiers:
                return [], n_ok, n_fail

            # Anchor gene sensitivity check (raw Untyped indicator, only if polymorphic)
            for anc in anchors:
                if parse_rice_chrom(anc["chrom"], chrom_map) != int(ch):
                    continue
                anchor_status, untyped_map = anchor_untyped(
                    prefix, args.raw_vcf, dict(anc, chrom=vcf_chrom(cfg, ch, "keep")), fam_iids, pheno_ok_idx, has_dp,
                    cfg.get("gene_prioritization", {}))
                if anchor_status != "OK":
                    checks.append(
                        f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\t{anchor_status}\tAnchor_Not_Tested\n"
                    )
                    continue
                anc_cov_p = tmpd / f"cov_{anc['name']}.txt"
                with anc_cov_p.open("w", encoding="utf-8") as acf:
                    for i, iid in enumerate(fam_iids):
                        acf.write("\t".join(base_cov[i] + [str(untyped_map[iid])]) + "\n")
                aproc = run_gemma(c_bfile, args, anc_cov_p, gemma_miss, len(pheno_ok_idx), f"cond_{anc['name']}")
                peaks = EMPTY_SCAN if aproc.returncode else parse_gemma_assoc(
                    tmpd / f"cond_{anc['name']}", c_bfile, len(pheno_ok_idx), "", local_lo, local_hi)
                an_tot, an_other, an_loc, aloc_top, aloc_p, achr_top, achr_p = peaks
                if aproc.returncode != 0 or an_tot == 0:
                    checks.append(
                        f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tFAILED_GEMMA\tConditional_Failed_DoNotInterpret\n"
                    )
                elif an_other == 0 or achr_p is None:
                    checks.append(
                        f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\tNA\tNA\tNO_VALID_CONDITIONAL_RESULT\tNo_Valid_SNPs\n"
                    )
                elif an_loc == 0 or aloc_p is None:
                    checks.append(
                        f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t0\tNA\tNA\t{achr_top}\t{fmt_p(achr_p)}\tNO_VALID_LOCAL_SNP\tNo_SNP_In_Local500kb\n"
                    )
                else:
                    checks.append(
                        f"Anchor_Untyped_Sensitivity\t{qid}\t{tier}\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t"
                        f"{fmt_p(base_gemma_p)}\t{an_loc}\t{aloc_top}\t{fmt_p(aloc_p)}\t{achr_top}\t{fmt_p(achr_p)}\t"
                        f"OK\tSensitivity_Linkage_vs_Independence_Open\n"
                    )
        finally:
            shutil.rmtree(tmpd, ignore_errors=True)
        return checks, n_ok, n_fail

    n_ok = n_fail = 0
    with ThreadPoolExecutor(max_workers=min(args.workers, len(targets))) as pool:
        for q, (checks, success, failures) in zip(targets, pool.map(fit_qtl, targets)):
            if q["Evidence_Tier"] in cond_tiers:
                rows.extend(checks)
            n_ok += success
            n_fail += failures

    if args.out_split:
        write_split(args.out_split, targets, peers, baseline, results, len(pheno_ok_idx))
    tmp = Path(args.out + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(rows), encoding="utf-8")
    tmp.replace(args.out)
    print(f"[Stage09 cond_lmm] wrote {len(rows)-1} conditional checks (OK={n_ok}, Failed/Skipped={n_fail}).")


if __name__ == "__main__":
    main()
