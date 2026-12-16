#!/usr/bin/env python3
"""Stage 11: Candidate gene CDS + raw-VCF Untyped haplotype calling, ADMIXTURE subpop stratification & Q+K net contrast."""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path
import numpy as np
import yaml


def wald_hap_p(y: np.ndarray, X_cov: np.ndarray, X_hap: np.ndarray, K_mat: np.ndarray) -> float:
    if len(y) < 15 or X_hap.shape[1] < 1:
        return float("nan")
    try:
        from scipy import stats
        X = np.hstack([X_cov, X_hap])
        eigvals, U = np.linalg.eigh(K_mat)
        eigvals = np.maximum(eigvals, 1e-6)
        Uy = U.T @ y
        UX = U.T @ X
        best_ll = -1e18
        best_res = None
        n = len(y)
        for h2 in (0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95):
            w = 1.0 / (h2 * eigvals + (1.0 - h2))
            XtWX = UX.T @ (UX * w[:, None])
            pinv = np.linalg.pinv(XtWX)
            beta = pinv @ (UX.T @ (Uy * w))
            res = Uy - UX @ beta
            s2 = float(np.sum((res ** 2) * w) / max(1, n - X.shape[1]))
            ll = -0.5 * (np.sum(np.log(h2 * eigvals + (1.0 - h2))) + n * math.log(max(s2, 1e-12)))
            if ll > best_ll:
                best_ll = ll
                best_res = (beta, pinv * s2)
        if best_res is None:
            return float("nan")
        beta, cov = best_res
        k0 = X_cov.shape[1]
        b_h = beta[k0:]
        c_h = cov[k0:, k0:]
        stat = float(b_h.T @ np.linalg.pinv(c_h) @ b_h)
        return float(stats.chi2.sf(max(0.0, stat), df=X_hap.shape[1]))
    except Exception:
        return float("nan")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--top-genes", required=True)
    p.add_argument("--raw-vcf", required=True)
    p.add_argument("--clean-fam", required=True)
    p.add_argument("--pheno-tsv", required=True)
    p.add_argument("--subpop-tsv", required=True)
    p.add_argument("--q-uni", required=True)
    p.add_argument("--kin", required=True)
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--primary-trait", required=True)
    p.add_argument("--out-strat", required=True)
    p.add_argument("--out-contrasts", required=True)
    args = p.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    gcfg = cfg["gene_prioritization"]
    min_hap = int(gcfg["min_hap_samples"])
    miss_cut = float(gcfg["untyped_miss_cut"])
    dp_cut = float(gcfg["untyped_dp_cut"])
    up_bp = int(gcfg.get("gene_up_bp", 2000))
    down_bp = int(gcfg.get("gene_down_bp", 1000))

    fam_iids = [l.split()[1] for l in open(args.clean_fam, encoding="utf-8") if l.strip()]
    idx_map = {iid: i for i, iid in enumerate(fam_iids)}

    phe = {}
    with open(args.pheno_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            phe[r["Taxa"]] = r

    subpop = {}
    with open(args.subpop_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            subpop[r["Sample"]] = r["Subpop"]

    Q_rows = []
    with open(args.q_uni, newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        pc_cols = [c for c in r.fieldnames if c.startswith("PC")]
        for row in r:
            Q_rows.append([float(row[c]) for c in pc_cols])
    Q_mat = np.asarray(Q_rows, dtype=np.float64)
    K_mat = np.loadtxt(args.kin, dtype=np.float64)

    # Targets: Top 1 non-TE candidate per QTL + configured anchor genes
    targets = []
    seen_g = set()
    if Path(args.top_genes).is_file():
        for r in csv.DictReader(open(args.top_genes, newline="", encoding="utf-8"), delimiter="\t"):
            if r["Is_TE"] == "No" and r["QTL_ID"] not in {t["QTL_ID"] for t in targets}:
                st_g, en_g, strand = int(r["Start"]), int(r["End"]), r.get("Strand", "+")
                lo_p = max(1, st_g - down_bp) if strand == "-" else max(1, st_g - up_bp)
                hi_p = en_g + up_bp if strand == "-" else en_g + down_bp
                targets.append({"QTL_ID": r["QTL_ID"], "Gene_ID": r["Gene_ID"], "Symbol": r["Known_Symbol"],
                                "Chrom": f"Chr{r['CHR']}", "Start": st_g, "End": en_g,
                                "Prom_Start": lo_p, "Prom_End": hi_p})
                seen_g.add(r["Gene_ID"])
    for anc in (cfg.get("finemapping", {}).get("conditional_anchors", []) or []):
        if anc["gene_id"] not in seen_g:
            targets.append({"QTL_ID": f"Anchor_{anc['name']}", "Gene_ID": anc["gene_id"], "Symbol": anc["name"],
                            "Chrom": anc["chrom"], "Start": int(anc["start"]), "End": int(anc["end"]),
                            "Prom_Start": max(1, int(anc["start"]) - up_bp), "Prom_End": int(anc["end"]) + down_bp})

    strat_lines = ["QTL_ID\tGene_ID\tSymbol\tSubpop_Stratum\tHap_Group\tN\tMean_Trait\tSD_Trait\tTrait_Name\n"]
    con_hdr = (
        "QTL_ID\tGene_ID\tSymbol\tN_Typed_Haps\tN_Typed_Pheno\tHap_List\tOverall_Raw_P\t"
        "QK_Net_Contrast_P\tQK_FDR_Trait\tN_Untyped_Pheno\tUntyped_Sensitivity_QK_P\t"
        "Extraction_Region\tWithin_Subpop_Notes\n"
    )
    con_records = []

    pheno_sids = [
        s for s in fam_iids
        if s in phe and phe[s].get(args.primary_trait) not in (None, "", "NA", "NaN", "nan")
    ]
    EXCLUDED_FROM_TEST = {"Untyped", "Partial_Missing", "Other_Rare", "Heterozygous"}

    s_csv = ",".join(fam_iids)
    for t in targets:
        reg = f"{t['Chrom']}:{t['Start']}-{t['End']}"
        extract_region = "GeneBody"
        cmd = ["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
               "-s", s_csv, "-r", reg, "-f", "%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%DP]\n", args.raw_vcf]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False)
        # Fallback to strand-aware [up 2kb, down 1kb] promoter+gene window when gene body has 0 raw SNPs
        if not res.stdout.strip() and "Prom_Start" in t:
            extract_region = "PromoterFallback"
            reg_p = f"{t['Chrom']}:{t['Prom_Start']}-{t['Prom_End']}"
            cmd_p = ["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
                     "-s", s_csv, "-r", reg_p, "-f", "%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%DP]\n", args.raw_vcf]
            res = subprocess.run(cmd_p, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False)

        samp_calls = defaultdict(list)
        samp_miss = defaultdict(int)
        samp_tot = defaultdict(int)
        samp_dps = defaultdict(list)
        sites = []
        for line in res.stdout.splitlines():
            ps = line.split("\t")
            if len(ps) < 4:
                continue
            sites.append(ps[0])
            for cell in ps[3:]:
                sid, rest = cell.split("=", 1)
                gt, dp_s = rest.split(":", 1)
                samp_tot[sid] += 1
                try:
                    dp_v = float(dp_s)
                    if math.isfinite(dp_v):
                        samp_dps[sid].append(dp_v)
                except Exception:
                    pass
                if gt in ("0/0", "0|0"):
                    samp_calls[sid].append("0")
                elif gt in ("0/1", "1/0", "0|1", "1|0"):
                    samp_calls[sid].append("H")
                elif gt in ("1/1", "1|1"):
                    samp_calls[sid].append("2")
                else:
                    samp_miss[sid] += 1
                    samp_calls[sid].append(".")

        # Assign haplotype group: keep Untyped / Partial_Missing / Heterozygous strictly separate
        # from exact homozygous haplotypes, and threshold >= min_hap on phenotyped samples for this trait.
        raw_hap = {}
        for sid in fam_iids:
            tot = samp_tot[sid]
            mr = samp_miss[sid] / max(1, tot)
            mdp = sum(samp_dps[sid]) / len(samp_dps[sid]) if samp_dps[sid] else 0.0
            if tot == 0 or mr > miss_cut or mdp < dp_cut:
                raw_hap[sid] = "Untyped"
            elif "H" in samp_calls[sid]:
                raw_hap[sid] = "Heterozygous"
            elif "." in samp_calls[sid]:
                raw_hap[sid] = "Partial_Missing"
            else:
                seq = "".join(samp_calls[sid])
                raw_hap[sid] = f"Hap_{hashlib.md5(seq.encode('utf-8')).hexdigest()[:6]}" if len(seq) > 12 else f"Hap_{seq}"

        pheno_counts = defaultdict(int)
        for sid in pheno_sids:
            pheno_counts[raw_hap[sid]] += 1

        hap_grp = {
            sid: (
                raw_hap[sid]
                if (raw_hap[sid] in EXCLUDED_FROM_TEST or pheno_counts[raw_hap[sid]] >= min_hap)
                else "Other_Rare"
            )
            for sid in fam_iids
        }

        # Group by All + per-Subpop stratum (retains Untyped / Partial_Missing rows transparently for audit)
        strata = ["All"] + sorted({subpop.get(s, "Unknown") for s in fam_iids})
        for st in strata:
            sub_ids = fam_iids if st == "All" else [s for s in fam_iids if subpop.get(s, "Unknown") == st]
            by_h = defaultdict(list)
            for sid in sub_ids:
                by_h[hap_grp[sid]].append(sid)
            for hg, sids in sorted(by_h.items(), key=lambda x: (-len(x[1]), x[0])):
                if st != "All" and len(sids) < min_hap:
                    continue
                vals_blup = [float(phe[s][args.primary_trait]) for s in sids if s in phe and phe[s].get(args.primary_trait) not in (None, "", "NA", "NaN", "nan")]
                if not vals_blup:
                    continue
                m_b = statistics.mean(vals_blup)
                sd_b = statistics.stdev(vals_blup) if len(vals_blup) > 1 else 0.0
                strat_lines.append(f"{t['QTL_ID']}\t{t['Gene_ID']}\t{t['Symbol']}\t{st}\t{hg}\t{len(vals_blup)}\t{m_b:.4f}\t{sd_b:.4f}\t{args.primary_trait}\n")

        # Formal Q+K contrast STRICTLY among fully-typed homozygous common haplotypes (NEVER including Untyped/Partial_Missing!)
        major_groups = [
            g for g in sorted({hap_grp[s] for s in pheno_sids})
            if g not in EXCLUDED_FROM_TEST and pheno_counts[g] >= min_hap
        ]
        qk_p = float("nan")
        raw_p = float("nan")
        n_typed_pheno_used = 0
        if len(major_groups) >= 2:
            keep_idx = [idx_map[s] for s in pheno_sids if hap_grp[s] in major_groups]
            n_typed_pheno_used = len(keep_idx)
            if len(keep_idx) >= 15:
                y_v = np.asarray([float(phe[fam_iids[i]][args.primary_trait]) for i in keep_idx], dtype=np.float64)
                X_cov = np.hstack([np.ones((len(keep_idx), 1)), Q_mat[keep_idx, :]])
                ref_g = major_groups[0]
                X_hap = np.zeros((len(keep_idx), len(major_groups) - 1), dtype=np.float64)
                for r_i, s_i in enumerate(keep_idx):
                    hg = hap_grp[fam_iids[s_i]]
                    if hg != ref_g:
                        X_hap[r_i, major_groups.index(hg) - 1] = 1.0
                qk_p = wald_hap_p(y_v, X_cov, X_hap, K_mat[np.ix_(keep_idx, keep_idx)])
                try:
                    from scipy import stats
                    grps = [[float(phe[s][args.primary_trait]) for s in pheno_sids if hap_grp[s] == g] for g in major_groups]
                    if all(len(g_vals) >= 2 for g_vals in grps):
                        raw_p = float(stats.f_oneway(*grps).pvalue)
                except Exception:
                    pass
        elif len(major_groups) == 1:
            n_typed_pheno_used = sum(1 for s in pheno_sids if hap_grp[s] == major_groups[0])

        # Separate missingness sensitivity test: Untyped vs Typed under Q+K (never mixed into formal haplotype P)
        n_untyped_pheno = sum(1 for s in pheno_sids if hap_grp[s] == "Untyped")
        n_typed_pheno = len(pheno_sids) - n_untyped_pheno
        untyped_sens_p = float("nan")
        if n_untyped_pheno >= min_hap and n_typed_pheno >= min_hap and len(pheno_sids) >= 15:
            u_idx = [idx_map[s] for s in pheno_sids]
            y_u = np.asarray([float(phe[fam_iids[i]][args.primary_trait]) for i in u_idx], dtype=np.float64)
            X_cov_u = np.hstack([np.ones((len(u_idx), 1)), Q_mat[u_idx, :]])
            X_ut = np.asarray([[1.0 if hap_grp[fam_iids[i]] == "Untyped" else 0.0] for i in u_idx], dtype=np.float64)
            untyped_sens_p = wald_hap_p(y_u, X_cov_u, X_ut, K_mat[np.ix_(u_idx, u_idx)])

        con_records.append({
            "QTL_ID": t["QTL_ID"], "Gene_ID": t["Gene_ID"], "Symbol": t["Symbol"],
            "N_Typed_Haps": len(major_groups), "N_Typed_Pheno": n_typed_pheno_used,
            "Hap_List": ",".join(major_groups) or "None",
            "Overall_Raw_P": raw_p, "QK_Net_Contrast_P": qk_p,
            "N_Untyped_Pheno": n_untyped_pheno, "Untyped_Sensitivity_QK_P": untyped_sens_p,
            "Extraction_Region": extract_region,
        })

    # Benjamini-Hochberg FDR across all valid Q+K haplotype contrasts within this trait
    valid_qk = [(i, r["QK_Net_Contrast_P"]) for i, r in enumerate(con_records) if math.isfinite(r["QK_Net_Contrast_P"])]
    fdr_trait = [float("nan")] * len(con_records)
    if valid_qk:
        m_v = len(valid_qk)
        ordered = sorted(valid_qk, key=lambda x: x[1])
        prev = 1.0
        for rank_rev in range(m_v - 1, -1, -1):
            orig_i, pv = ordered[rank_rev]
            val = min(prev, (pv * m_v) / (rank_rev + 1))
            prev = val
            fdr_trait[orig_i] = val

    con_lines = [con_hdr]
    for i, r in enumerate(con_records):
        raw_p_s = f"{r['Overall_Raw_P']:.4e}" if math.isfinite(r["Overall_Raw_P"]) else "NA"
        qk_p_s = f"{r['QK_Net_Contrast_P']:.4e}" if math.isfinite(r["QK_Net_Contrast_P"]) else "NA"
        fdr_s = f"{fdr_trait[i]:.4e}" if math.isfinite(fdr_trait[i]) else "NA"
        ut_p_s = f"{r['Untyped_Sensitivity_QK_P']:.4e}" if math.isfinite(r["Untyped_Sensitivity_QK_P"]) else "NA"
        con_lines.append(
            f"{r['QTL_ID']}\t{r['Gene_ID']}\t{r['Symbol']}\t{r['N_Typed_Haps']}\t{r['N_Typed_Pheno']}\t{r['Hap_List']}\t"
            f"{raw_p_s}\t{qk_p_s}\t{fdr_s}\t{r['N_Untyped_Pheno']}\t{ut_p_s}\t{r['Extraction_Region']}\t"
            f"Typed_Hom_Only_Untyped_and_PartialMissing_Excluded\n"
        )

    for path, content in ((args.out_strat, strat_lines), (args.out_contrasts, con_lines)):
        tmp = Path(path + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        tmp.write_text("".join(content), encoding="utf-8")
        tmp.replace(path)
    print(f"[Stage11 haps] validated {len(targets)} candidate/anchor genes.")


if __name__ == "__main__":
    main()
