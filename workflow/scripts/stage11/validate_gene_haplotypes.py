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
from typing import NamedTuple

import numpy as np
from scipy import stats
import yaml


class HapTest(NamedTuple):
    status: str
    p: float = math.nan
    df: int | None = None
    condition: float = math.nan


def test_contrast(y: np.ndarray, X_cov: np.ndarray, X_hap: np.ndarray, K_mat: np.ndarray) -> HapTest:
    """Full-block Q+K Wald F test. Estimated covariance makes the F reference approximate."""
    n = len(y)
    k = X_hap.shape[1]
    if n < 15 or not k:
        return HapTest("INSUFFICIENT_DATA")
    if X_hap.shape[0] != n or X_cov.shape[0] != n or K_mat.shape != (n, n):
        raise ValueError("Q+K sample counts disagree")
    if not all(np.isfinite(a).all() for a in (y, X_cov, X_hap, K_mat)):
        return HapTest("NONFINITE_INPUT")
    if not np.allclose(K_mat, K_mat.T, atol=1e-8, rtol=1e-6):
        return HapTest("INVALID_KINSHIP")
    try:
        # Orthonormal nuisance basis preserves its column space when a PC is
        # constant on this subset. Do not silently redefine the haplotype test
        # if even one requested contrast is aliased with that space.
        eps = np.finfo(float).eps
        basis, s, _ = np.linalg.svd(X_cov, full_matrices=False)
        rank_q = int(np.count_nonzero(s > s.max(initial=0) * max(X_cov.shape) * eps))
        hap_norm = np.linalg.norm(X_hap, axis=0)
        X = np.column_stack((basis[:, :rank_q], X_hap / np.where(hap_norm > 0, hap_norm, 1)))
        sx = np.linalg.svd(X, compute_uv=False)
        rank_x = int(np.count_nonzero(sx > sx[0] * max(X.shape) * eps))
        df = rank_x - rank_q
        if df < k:
            return HapTest("NOT_ESTIMABLE" if df == 0 else "PARTIAL_ALIAS", df=df)
        condition = float(sx[0] / sx[-1])
        if condition > 1 / math.sqrt(eps):
            return HapTest("ILL_CONDITIONED", df=df, condition=condition)
        df_res = n - rank_x
        if df_res <= 0:
            return HapTest("NO_RESIDUAL_DF", df=df, condition=condition)

        eigvals, U = np.linalg.eigh(K_mat)
        # Allow only small negative eigenvalues from rounding GEMMA's text matrix.
        if eigvals[0] < -1e-6 * max(1.0, eigvals[-1]):
            return HapTest("INVALID_KINSHIP", df=df, condition=condition)
        eigvals = np.maximum(eigvals, 0)
        Uy, UX = U.T @ y, U.T @ X
        best_ll, best_f = -math.inf, math.nan
        for h2 in (0.0, 0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95):
            variance = h2 * eigvals + (1 - h2)
            scale = 1 / np.sqrt(variance)
            yw = Uy * scale
            # Unpivoted QR of whitened [Q, H] gives the extra sum of
            # squares for H after Q, with no generalized-inverse Wald test.
            q, _ = np.linalg.qr(UX * scale[:, None], mode="reduced")
            projections = q.T @ yw
            residual = yw - q @ projections
            rss = float(residual @ residual)
            if rss <= (max(X.shape) * eps) ** 2 * float(yw @ yw):
                return HapTest("ZERO_RESIDUAL_VARIANCE", df=df, condition=condition)
            ll = -0.5 * (np.log(variance).sum() + n * math.log(rss / n))
            if ll > best_ll:
                best_ll = ll
                extra = projections[rank_q:]
                best_f = float(extra @ extra) / df / (rss / df_res)
        p = float(stats.f.sf(best_f, df, df_res))
        if math.isfinite(p):
            return HapTest("OK", p, df, condition)
        return HapTest("NUMERICAL_FAILURE", df=df, condition=condition)
    except np.linalg.LinAlgError:
        return HapTest("NUMERICAL_FAILURE")


def wald_hap_p(y: np.ndarray, X_cov: np.ndarray, X_hap: np.ndarray, K_mat: np.ndarray) -> float:
    """Compatibility wrapper for callers expecting just the P value."""
    return test_contrast(y, X_cov, X_hap, K_mat).p


def aligned_pcs(path: str, fam_iids: list[str]) -> np.ndarray:
    """Match Stage 03 PCs by IID to the FAM order used by the unlabeled GEMMA matrix."""
    by_iid = {}
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = [c for c in reader.fieldnames or [] if c.startswith("PC")]
        if not cols or "IID" not in reader.fieldnames:
            raise ValueError("Expected IID and PC columns in Stage 03 covariates")
        for row in reader:
            iid = row["IID"]
            if not iid or iid in by_iid:
                raise ValueError(f"Missing or duplicate IID in Stage 03 covariates: {iid!r}")
            by_iid[iid] = [float(row[c]) for c in cols]
    if len(set(fam_iids)) != len(fam_iids) or set(by_iid) != set(fam_iids):
        raise ValueError("Expected unique matching FAM and Stage 03 covariate IIDs")
    pcs = np.asarray([by_iid[i] for i in fam_iids])
    if not np.isfinite(pcs).all():
        raise ValueError("Nonfinite PC in Stage 03 covariates")
    return pcs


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

    with open(args.clean_fam, encoding="utf-8") as fh:
        fam_iids = [line.split()[1] for line in fh if line.strip()]
    idx_map = {iid: i for i, iid in enumerate(fam_iids)}

    phe = {}
    with open(args.pheno_tsv, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if args.primary_trait not in (reader.fieldnames or []):
            raise ValueError(f"Missing phenotype column: {args.primary_trait}")
        for r in reader:
            if r["Taxa"] in phe:
                raise ValueError(f"Duplicate phenotype ID: {r['Taxa']}")
            value = r[args.primary_trait]
            phe[r["Taxa"]] = float(value) if value not in (None, "", "NA", ".") else math.nan

    subpop = {}
    with open(args.subpop_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            subpop[r["Sample"]] = r["Subpop"]

    Q_mat = aligned_pcs(args.q_uni, fam_iids)
    K_mat = np.loadtxt(args.kin, dtype=np.float64)
    if K_mat.shape != (len(fam_iids), len(fam_iids)) or not np.isfinite(K_mat).all():
        raise ValueError("Expected one finite kinship row and column per FAM sample")

    # Targets: Top 1 non-TE candidate per QTL + configured anchor genes
    targets = []
    seen_g = set()
    with open(args.top_genes, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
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
        "Extraction_Region\tWithin_Subpop_Notes\tHap_Test_Status\tEffective_Hap_DF\t"
        "Design_Condition_Number\tUntyped_Test_Status\n"
    )
    con_records = []

    pheno_sids = [s for s in fam_iids if s in phe and math.isfinite(phe[s])]
    EXCLUDED_FROM_TEST = {"Untyped", "Partial_Missing", "Other_Rare", "Heterozygous"}

    s_csv = ",".join(fam_iids)
    for t in targets:
        reg = f"{t['Chrom']}:{t['Start']}-{t['End']}"
        extract_region = "GeneBody"
        cmd = ["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
               "-s", s_csv, "-r", reg, "-f", "%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%DP]\n", args.raw_vcf]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, text=True, check=True)
        # Fallback to strand-aware [up 2kb, down 1kb] promoter+gene window when gene body has 0 raw SNPs
        if not res.stdout.strip() and "Prom_Start" in t:
            extract_region = "PromoterFallback"
            reg_p = f"{t['Chrom']}:{t['Prom_Start']}-{t['Prom_End']}"
            cmd_p = ["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
                     "-s", s_csv, "-r", reg_p, "-f", "%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%DP]\n", args.raw_vcf]
            res = subprocess.run(cmd_p, stdout=subprocess.PIPE, text=True, check=True)

        samp_calls = defaultdict(list)
        samp_miss = defaultdict(int)
        samp_tot = defaultdict(int)
        samp_dps = defaultdict(list)
        for line in res.stdout.splitlines():
            ps = line.split("\t")
            if len(ps) != 3 + len(fam_iids):
                raise ValueError(f"Incomplete bcftools sample list for {reg}")
            seen = set()
            for cell in ps[3:]:
                sid, rest = cell.split("=", 1)
                if sid not in idx_map or sid in seen:
                    raise ValueError(f"Unknown or duplicate bcftools sample {sid!r} for {reg}")
                seen.add(sid)
                gt, dp_s = rest.split(":", 1)
                samp_tot[sid] += 1
                try:
                    dp_v = float(dp_s)
                    if math.isfinite(dp_v):
                        samp_dps[sid].append(dp_v)
                except ValueError:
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
                vals_blup = [phe[s] for s in sids if s in phe and math.isfinite(phe[s])]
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
        hap_test = HapTest("INSUFFICIENT_GROUPS" if len(major_groups) < 2 else "INSUFFICIENT_DATA")
        raw_p = float("nan")
        n_typed_pheno_used = 0
        if len(major_groups) >= 2:
            keep_idx = [idx_map[s] for s in pheno_sids if hap_grp[s] in major_groups]
            n_typed_pheno_used = len(keep_idx)
            if len(keep_idx) >= 15:
                y_v = np.asarray([phe[fam_iids[i]] for i in keep_idx], dtype=np.float64)
                X_cov = np.hstack([np.ones((len(keep_idx), 1)), Q_mat[keep_idx, :]])
                ref_g = major_groups[0]
                X_hap = np.zeros((len(keep_idx), len(major_groups) - 1), dtype=np.float64)
                for r_i, s_i in enumerate(keep_idx):
                    hg = hap_grp[fam_iids[s_i]]
                    if hg != ref_g:
                        X_hap[r_i, major_groups.index(hg) - 1] = 1.0
                hap_test = test_contrast(y_v, X_cov, X_hap, K_mat[np.ix_(keep_idx, keep_idx)])
                grps = [[phe[s] for s in pheno_sids if hap_grp[s] == g] for g in major_groups]
                if all(len(group) >= 2 for group in grps) and any(np.ptp(group) > 0 for group in grps):
                    raw_p = float(stats.f_oneway(*grps).pvalue)
        elif len(major_groups) == 1:
            n_typed_pheno_used = sum(1 for s in pheno_sids if hap_grp[s] == major_groups[0])

        # Separate missingness sensitivity test: Untyped vs Typed under Q+K (never mixed into formal haplotype P)
        n_untyped_pheno = sum(1 for s in pheno_sids if hap_grp[s] == "Untyped")
        n_typed_pheno = len(pheno_sids) - n_untyped_pheno
        ut_test = HapTest("INSUFFICIENT_DATA")
        if n_untyped_pheno >= min_hap and n_typed_pheno >= min_hap and len(pheno_sids) >= 15:
            u_idx = [idx_map[s] for s in pheno_sids]
            y_u = np.asarray([phe[fam_iids[i]] for i in u_idx], dtype=np.float64)
            X_cov_u = np.hstack([np.ones((len(u_idx), 1)), Q_mat[u_idx, :]])
            X_ut = np.asarray([[1.0 if hap_grp[fam_iids[i]] == "Untyped" else 0.0] for i in u_idx], dtype=np.float64)
            ut_test = test_contrast(y_u, X_cov_u, X_ut, K_mat[np.ix_(u_idx, u_idx)])

        con_records.append({
            "QTL_ID": t["QTL_ID"], "Gene_ID": t["Gene_ID"], "Symbol": t["Symbol"],
            "N_Typed_Haps": len(major_groups), "N_Typed_Pheno": n_typed_pheno_used,
            "Hap_List": ",".join(major_groups) or "None",
            "Overall_Raw_P": raw_p, "QK_Net_Contrast_P": hap_test.p,
            "N_Untyped_Pheno": n_untyped_pheno, "Untyped_Sensitivity_QK_P": ut_test.p,
            "hap_test": hap_test, "Untyped_Test_Status": ut_test.status,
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
        qk_p_s = f"{r['QK_Net_Contrast_P']:.16e}" if math.isfinite(r["QK_Net_Contrast_P"]) else "NA"
        fdr_s = f"{fdr_trait[i]:.16e}" if math.isfinite(fdr_trait[i]) else "NA"
        ut_p_s = f"{r['Untyped_Sensitivity_QK_P']:.4e}" if math.isfinite(r["Untyped_Sensitivity_QK_P"]) else "NA"
        test = r["hap_test"]
        df_s = str(test.df) if test.df is not None else "NA"
        condition_s = f"{test.condition:.6g}" if math.isfinite(test.condition) else "NA"
        con_lines.append(
            f"{r['QTL_ID']}\t{r['Gene_ID']}\t{r['Symbol']}\t{r['N_Typed_Haps']}\t{r['N_Typed_Pheno']}\t{r['Hap_List']}\t"
            f"{raw_p_s}\t{qk_p_s}\t{fdr_s}\t{r['N_Untyped_Pheno']}\t{ut_p_s}\t{r['Extraction_Region']}\t"
            f"Typed_Hom_Only_Untyped_and_PartialMissing_Excluded\t{test.status}\t{df_s}\t"
            f"{condition_s}\t{r['Untyped_Test_Status']}\n"
        )

    for path, content in ((args.out_strat, strat_lines), (args.out_contrasts, con_lines)):
        tmp = Path(path + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        tmp.write_text("".join(content), encoding="utf-8")
        tmp.replace(path)
    print(f"[Stage11 haps] validated {len(targets)} candidate/anchor genes.")


if __name__ == "__main__":
    main()
