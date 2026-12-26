import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import normalize_subspecies
"""Descriptive allele scores. Select directions explicitly for this set of traits."""
import subprocess
from scipy import stats
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import csv
import math
import re
from pathlib import Path
from typing import NamedTuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml


if __package__:
    from .table_io import parse_float, read_rows
else:
    from table_io import parse_float, read_rows


def short_symbol(raw):
    if not raw or raw == "-":
        return ""
    return str(raw).split("|")[0].split(";")[0].strip()


def extract_plink_genotypes(plink_bin, bfile_prefix, snp_list, work_dir, workers=1):
    """Extract dosage matrix (0, 1, 2 copies of counted allele) for snp_list via PLINK --recode A."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    snps_file = work_dir / "extract_snps.list"
    out_pref = work_dir / "extracted_geno"
    uniq_snps = sorted(set(s for s in snp_list if s))
    if not uniq_snps:
        # An empty Tier 1/2 list is a valid outcome. Keep panel IDs for coverage reporting.
        fam = pd.read_csv(str(bfile_prefix) + ".fam", sep=r"\s+", header=None, usecols=[1], dtype=str, keep_default_na=False)
        return pd.DataFrame(index=pd.Index(fam[1], name="IID")), {}, {}
    snps_file.write_text("\n".join(uniq_snps) + "\n", encoding="utf-8")
    subprocess.run(
        [plink_bin, "--bfile", str(bfile_prefix), "--extract", str(snps_file),
         "--recode", "A", "--threads", str(workers), "--out", str(out_pref), "--allow-extra-chr"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    raw_df = pd.read_csv(str(out_pref) + ".raw", sep=r"\s+", low_memory=False, dtype={"IID": str})
    # Build mapping snp_id -> (col_name, counted_allele)
    snp_col_map = {}
    for col in raw_df.columns[6:]:
        if "_" in col:
            snp_id, allele = col.rsplit("_", 1)
            snp_col_map[snp_id] = (col, allele)
    raw_df = raw_df.set_index("IID")
    # Also read bim for both alleles
    bim_alleles = {}
    with open(str(bfile_prefix) + ".bim", "r", encoding="utf-8") as fh:
        snp_set = set(uniq_snps)
        for line in fh:
            parts = line.split()
            if parts[1] in snp_set:
                bim_alleles[parts[1]] = (parts[4], parts[5])  # (A1_minor, A2_major)
    return raw_df, snp_col_map, bim_alleles


def _standardize_sample_meta(meta_df):
    df = meta_df.copy()
    for cn_col, en_col in (("亚种", "Subspecies"), ("品种名", "Name"), ("Z编号", "Code")):
        if cn_col not in df.columns and en_col in df.columns:
            df[cn_col] = df[en_col]
        elif cn_col not in df.columns:
            df[cn_col] = ""
    df["亚种"] = [normalize_subspecies(v) for v in df["亚种"].fillna("")]
    return df


def allele_frequencies(tier12_qtls, novel_rows, known_hits, meta_df, geno_df, snp_col_map):
    """Calculate differentiation once for both the standalone tool and Stage 15."""
    meta_std = _standardize_sample_meta(meta_df)
    indexed = meta_std.set_index("Taxa", verify_integrity=True).reindex(geno_df.index)
    labels = indexed["亚种"].fillna("").str.strip()
    missing = {"", "unknown", "unassigned", "na", "n/a", "nan", "-"}
    grouping = "Subspecies"
    if labels.str.lower().isin(missing).all() and "Subpop" in indexed:
        grouping = "Subpop"
        labels = indexed["Subpop"].fillna("").astype(str).str.strip()
    by_group = {}
    for sid, group in labels.items():
        if group.lower() not in missing | {"admixed", "intermediate"}:
            by_group.setdefault(group, []).append(sid)
    names = sorted((k for k in by_group if len(by_group[k]) >= 20),
                   key=lambda k: ({"Indica": 0, "Japonica": 1}.get(k, 2), -len(by_group[k]), k))
    is_ij = grouping == "Subspecies" and names == ["Indica", "Japonica"]

    # Map (Trait, QTL_ID) -> known label / novel TierA label
    qtl_known_sym = {}
    for kh in known_hits:
        k = (kh["Trait"], kh["QTL_ID"])
        if k not in qtl_known_sym or kh["Trait_Category_Match"] == "Yes":
            qtl_known_sym[k] = short_symbol(kh["Known_Symbol"])
    qtl_novel_gid = {}
    for nr in novel_rows:
        if nr["Priority_Class"] == "Novel_Star_TierA":
            k = (nr["Trait"], nr["QTL_ID"])
            if k not in qtl_novel_gid:
                qtl_novel_gid[k] = nr["Gene_ID"]

    # 4A. Subspecies allele frequency & Fst for all Tier 1/2 QTLs
    diff_rows = []
    for q in tier12_qtls:
        t = q["Trait"]
        qid = q["QTL_ID"]
        snp = q["Rep_SNP"]
        if snp not in snp_col_map:
            continue
        col_name, al = snp_col_map[snp]
        # Compute each frequency once. Enforce the call-count minimum at each marker.
        calls = geno_df[col_name]
        observed = {}
        for group in names:
            typed = calls.loc[by_group[group]].dropna()
            if len(typed) >= 20:
                observed[group] = (len(typed), float(typed.mean()) / 2.0)
        if len(observed) < 2:
            continue
        f_all = float(calls.mean()) / 2.0
        for grp_a, grp_b in combinations(observed, 2):
            n_a, f_ind = observed[grp_a]
            n_b, f_jap = observed[grp_b]
            dfreq = f_ind - f_jap
            denom = (f_ind + f_jap) * (2.0 - f_ind - f_jap)
            fst = ((f_ind - f_jap) ** 2) / denom if denom > 1e-9 else 0.0
            fst = max(0.0, min(1.0, fst))

            if abs(dfreq) >= 0.40 or fst >= 0.25:
                cls = "Indica_Japonica_Divergent"
            elif abs(dfreq) >= 0.20:
                cls = "Moderate_Subpop_Shift"
            elif min(f_ind, 1.0 - f_ind) >= 0.05 and min(f_jap, 1.0 - f_jap) >= 0.05:
                cls = "Within_Subpop_Polymorphic"
            else:
                cls = "Rare_or_Subpop_Specific"

            rec = {
                "Trait": t,
                "QTL_ID": qid,
                "Evidence_Tier": q["Evidence_Tier"],
                "CHR": q["CHR"],
                "Rep_SNP": snp,
                "Counted_Allele": al,
                "Min_P": q["Min_P"],
                "Freq_All": "{:.4f}".format(f_all),
                "Wright_Fst": "{:.4f}".format(fst),
                "Differentiation_Class": cls if is_ij or cls != "Indica_Japonica_Divergent" else "Subgroup_Divergent",
                "Known_Gene_In_QTL": qtl_known_sym.get((t, qid), "-"),
                "Novel_TierA_Gene": qtl_novel_gid.get((t, qid), "-"),
                "_f_ind": f_ind,
                "_f_jap": f_jap,
                "_fst": fst,
                "_group_a": grp_a,
                "_group_b": grp_b,
                "Grouping": grouping, "N_A": n_a, "N_B": n_b,
                "_total_a": len(by_group[grp_a]), "_total_b": len(by_group[grp_b]),
            }
            if is_ij:
                rec.update({
                    "Freq_Indica": "{:.4f}".format(f_ind),
                    "Freq_Japonica": "{:.4f}".format(f_jap),
                    "Delta_Ind_minus_Jap": "{:+.4f}".format(dfreq),
                })
            else:
                rec.update({
                    "Group_A": grp_a,
                    "Group_B": grp_b,
                    "Freq_GroupA": "{:.4f}".format(f_ind),
                    "Freq_GroupB": "{:.4f}".format(f_jap),
                    "Delta_GroupA_minus_GroupB": "{:+.4f}".format(dfreq),
                })
            diff_rows.append(rec)

    diff_rows.sort(key=lambda x: (-x["_fst"], x["Trait"]))
    if is_ij:
        cols_diff = [
            "Trait", "QTL_ID", "Evidence_Tier", "CHR", "Rep_SNP", "Counted_Allele", "Min_P",
            "Freq_All", "Freq_Indica", "Freq_Japonica", "Delta_Ind_minus_Jap", "Wright_Fst",
            "Differentiation_Class", "Known_Gene_In_QTL", "Novel_TierA_Gene"
        ]
    else:
        cols_diff = [
            "Trait", "QTL_ID", "Evidence_Tier", "CHR", "Rep_SNP", "Counted_Allele", "Min_P",
            "Group_A", "Group_B", "Freq_All", "Freq_GroupA", "Freq_GroupB",
            "Delta_GroupA_minus_GroupB", "Wright_Fst",
            "Differentiation_Class", "Known_Gene_In_QTL", "Novel_TierA_Gene"
        ]
    cols_diff += ["Grouping", "N_A", "N_B"]
    first, second = (names + [None, None])[:2]
    return cols_diff, diff_rows, by_group.get(first, []), by_group.get(second, [])


def frequency_panels(rows):
    """One frequency scatter per actual pair. User labels never become filenames."""
    pairs = {}
    for row in rows:
        pairs.setdefault((row["_group_a"], row["_group_b"]), []).append(row)
    if not pairs:
        yield "Subgroup_Allele_Frequency", []
    for i, pair in enumerate(sorted(pairs), 1):
        stem = "Indica_Japonica_Allele_Frequency" if pair == ("Indica", "Japonica") else f"Subgroup_Allele_Frequency_{i:02d}"
        yield stem, pairs[pair]


class ScorePanel(NamedTuple):
    observations: pd.DataFrame
    slope: float
    intercept: float
    correlation: float
    cv_r2: float
    n_loci: int


def score_tables(tier12_qtls, phe_df, meta_df, geno_df, snp_col_map, breed_targets, seed, workers, trait_order=None, *, declared=None):
    """Shared full-panel selection and five-fold direction/slope evaluation, without plotting."""
    # Each requested trait has its own direction and panel of eligible loci.
    phe_idx = phe_df.set_index("Taxa")
    meta_idx = _standardize_sample_meta(meta_df).set_index("Taxa")

    # Collect columns together so a wide phenotype table keeps a compact layout.
    score_columns = {}
    score_columns["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in geno_df.index]
    score_columns["亚种"] = [meta_idx.loc[i, "亚种"] if i in meta_idx.index else "" for i in geno_df.index]
    score_columns["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in geno_df.index]

    top_parents_rows = []
    cv_audit_rows = []
    panels = {}
    for idx_t, (t, title_en, direction) in enumerate(breed_targets):
        audit = {
            "Trait": t, "N_Selected_Loci": 0, "N_Valid_Pheno_70pctCalled": 0,
            "InSample_R2": "NA", "InSample_P": "NA", "CV5_N_Evaluated": 0,
            "CV5_Coverage": "NA", "CV5_Signed_R2": "NA", "CV5_RMSE": "NA",
            "Scope_Note": "Direction_and_Slope_CV_Only_FullPanel_QTL_Discovery",
            "Status": "NO_USABLE_LOCI", "CV5_Status": "NOT_RUN",
        }
        cv_audit_rows.append(audit)
        if t not in phe_idx:
            audit["Status"] = "MISSING_PHENOTYPE_COLUMN"
            continue
        # Pick physically spaced Tier 1/2 QTL lead SNPs (>= 1 Mb apart on same chr, sorted by Min_P)
        t_qtls = [q for q in tier12_qtls if q["Trait"] == t and q["Rep_SNP"] in snp_col_map]
        t_qtls.sort(key=lambda q: parse_float(q["Min_P"], default=1.0))
        sel_qtls = []
        for q in t_qtls:
            c, bp = int(q["CHR"]), int(q["Rep_BP"])
            if any(int(s["CHR"]) == c and abs(int(s["Rep_BP"]) - bp) < 1_000_000 for s in sel_qtls):
                continue
            sel_qtls.append(q)
            if len(sel_qtls) >= 10:
                break

        y_all = pd.to_numeric(phe_idx[t].reindex(geno_df.index), errors="coerce").replace([np.inf, -np.inf], np.nan)
        fav_sum = pd.Series(0.0, index=geno_df.index)
        called_cnt = pd.Series(0.0, index=geno_df.index)
        used_locus_cols = []
        for q in sel_qtls:
            snp = q["Rep_SNP"]
            col_name, _ = snp_col_map[snp]
            g = geno_df[col_name]
            common = pd.concat([g, y_all], axis=1).dropna()
            if len(common) < 50:
                continue
            # Determine which homozygous state (0 vs 2) is favorable empirically (in-sample descriptive)
            m0 = common[common[col_name] == 0.0][t].mean()
            m2 = common[common[col_name] == 2.0][t].mean()
            if math.isnan(m0) or math.isnan(m2):
                continue
            valid_g = g.notna()
            if (direction == +1 and m2 >= m0) or (direction == -1 and m2 <= m0):
                fav_sum = fav_sum + (g / 2.0).where(valid_g, 0.0)
            else:
                fav_sum = fav_sum + ((2.0 - g) / 2.0).where(valid_g, 0.0)
            called_cnt = called_cnt + valid_g.astype(float)
            used_locus_cols.append(col_name)

        n_used_loci = len(used_locus_cols)
        audit["N_Selected_Loci"] = n_used_loci
        if n_used_loci == 0:
            continue

        # Require >=70% non-missing genotypes across selected loci (NEVER fabricate missing as het 1.0)
        min_called = max(1, math.ceil(0.70 * n_used_loci))
        fav_prop = pd.Series(np.where(called_cnt >= min_called, fav_sum / np.maximum(called_cnt, 1.0), np.nan), index=geno_df.index)
        fav_scaled = fav_prop * float(n_used_loci)
        fav_int = fav_scaled.round()
        df_p = pd.DataFrame({"n_fav": fav_int, "fav_scaled": fav_scaled, "y": y_all}).dropna()
        audit["N_Valid_Pheno_70pctCalled"] = len(df_p)
        if len(df_p) < 3 or df_p["fav_scaled"].nunique() < 2 or df_p["y"].nunique() < 2:
            audit["Status"] = "INSUFFICIENT_DATA" if len(df_p) < 3 else "CONSTANT_SCORE_OR_PHENOTYPE"
            continue
        audit["Status"] = "OK"
        score_columns["{}_EliteN(/{})".format(t, n_used_loci)] = fav_int
        score_columns["{}_CalledLoci".format(t)] = called_cnt.astype(int)
        score_columns["{}_Continuous_Score".format(t)] = fav_scaled
        score_columns["{}_Pheno".format(t)] = y_all

        slope, intercept, r_val, p_val, _ = stats.linregress(df_p["fav_scaled"], df_p["y"])

        # 5-fold out-of-fold cross-validation of favorable allele direction & linear slope
        # (Note: QTL discovery itself was performed on the full panel; CV evaluates direction/slope stability,
        #  NOT independent out-of-sample breeding accuracy. Signed R2 is preserved without clamping negative values!)
        cv_r2 = float("nan")
        cv_rmse = float("nan")
        cv_n_valid = 0
        valid_ids = df_p.index.to_numpy()
        if len(valid_ids) >= 50:
            # Keep the folds for this trait fixed when Stage 15 draws a subset or changes order.
            seed_index = trait_order.index(t) if trait_order is not None else idx_t
            rng = np.random.default_rng(seed + seed_index)
            perm = rng.permutation(len(valid_ids))
            folds = np.array_split(perm, 5)
            oof_pred = np.full(len(valid_ids), np.nan, dtype=float)
            y_vec = y_all.loc[valid_ids].to_numpy(dtype=float)
            G_sub = geno_df.loc[valid_ids, used_locus_cols].to_numpy(dtype=float)

            def predict_fold(f_idx):
                te = folds[f_idx]
                tr = np.concatenate([folds[j] for j in range(5) if j != f_idx])
                tr_score = np.zeros(len(tr), dtype=float)
                tr_cnt = np.zeros(len(tr), dtype=float)
                te_score = np.zeros(len(te), dtype=float)
                te_cnt = np.zeros(len(te), dtype=float)
                for col_j in range(n_used_loci):
                    g_tr = G_sub[tr, col_j]
                    g_te = G_sub[te, col_j]
                    ok0 = (~np.isnan(g_tr)) & (g_tr == 0.0)
                    ok2 = (~np.isnan(g_tr)) & (g_tr == 2.0)
                    if ok0.sum() < 5 or ok2.sum() < 5:
                        continue
                    m0_tr = float(np.mean(y_vec[tr][ok0]))
                    m2_tr = float(np.mean(y_vec[tr][ok2]))
                    two_is_fav = (direction == +1 and m2_tr >= m0_tr) or (direction == -1 and m2_tr <= m0_tr)
                    ok_tr = ~np.isnan(g_tr)
                    ok_te = ~np.isnan(g_te)
                    if two_is_fav:
                        tr_score[ok_tr] += g_tr[ok_tr] / 2.0
                        te_score[ok_te] += g_te[ok_te] / 2.0
                    else:
                        tr_score[ok_tr] += (2.0 - g_tr[ok_tr]) / 2.0
                        te_score[ok_te] += (2.0 - g_te[ok_te]) / 2.0
                    tr_cnt[ok_tr] += 1.0
                    te_cnt[ok_te] += 1.0
                ok_fit = tr_cnt >= min_called
                ok_eval = te_cnt >= min_called
                if ok_fit.sum() >= 20 and ok_eval.sum() >= 1:
                    x_tr = (tr_score[ok_fit] / tr_cnt[ok_fit]) * float(n_used_loci)
                    x_te = (te_score[ok_eval] / te_cnt[ok_eval]) * float(n_used_loci)
                    y_tr = y_vec[tr][ok_fit]
                    if np.ptp(x_tr) > 0 and np.ptp(y_tr) > 0:
                        sl_f, ic_f, _, _, _ = stats.linregress(x_tr, y_tr)
                        return te[ok_eval], ic_f + sl_f * x_te
                return [], []

            # Partition once above. Only the caller writes the ordered out-of-fold estimates.
            with ThreadPoolExecutor(max_workers=min(workers, len(folds))) as pool:
                for indices, predictions in pool.map(predict_fold, range(len(folds))):
                    oof_pred[indices] = predictions
            ok_oof = np.isfinite(oof_pred)
            cv_n_valid = int(ok_oof.sum())
            if cv_n_valid >= 30:
                resid = y_vec[ok_oof] - oof_pred[ok_oof]
                ss_res = float(np.sum(resid ** 2))
                ss_tot = float(np.sum((y_vec[ok_oof] - np.mean(y_vec[ok_oof])) ** 2))
                cv_r2 = (1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
                cv_rmse = float(np.sqrt(np.mean(resid ** 2)))
        audit.update({
            "CV5_Status": ("INSUFFICIENT_DATA" if len(valid_ids) < 50 else
                           "INSUFFICIENT_PREDICTIONS" if cv_n_valid < 30 else
                           "CONSTANT_EVALUATED_PHENOTYPE" if not math.isfinite(cv_r2) else "OK"),
            "InSample_R2": "{:.4f}".format(r_val ** 2),
            "InSample_P": "{:.3e}".format(p_val),
            "CV5_N_Evaluated": cv_n_valid,
            "CV5_Coverage": "{:.3f}".format(cv_n_valid / max(1, len(df_p))),
            "CV5_Signed_R2": "{:.4f}".format(cv_r2) if not math.isnan(cv_r2) else "NA",
            "CV5_RMSE": "{:.4f}".format(cv_rmse) if not math.isnan(cv_rmse) else "NA",
        })

        panels[t] = ScorePanel(df_p, slope, intercept, r_val, cv_r2, n_used_loci)

        # Top 20 elite accessions for this trait (excluding accessions with <70% called loci)
        if declared is not None and t not in declared:
            continue
        df_top = pd.DataFrame({
            "Taxa": geno_df.index,
            "品种名": score_columns["品种名"],
            "亚种": score_columns["亚种"],
            "Z编号": score_columns["Z编号"],
            "Elite_Alleles": fav_int.values,
            "Continuous_Score": fav_scaled.values,
            "Called_Loci": called_cnt.astype(int).values,
            "Total_Loci": n_used_loci,
            "Phenotype": y_all.values,
        }).dropna(subset=["Phenotype", "Elite_Alleles"])
        df_top = df_top.sort_values(
            by=["Elite_Alleles", "Called_Loci", "Phenotype"],
            ascending=[False, False, direction == -1]
        ).head(20)
        for rank_i, (_, rr) in enumerate(df_top.iterrows(), start=1):
            top_parents_rows.append({
                "Breeding_Trait": t,
                "Target_Direction": "Higher" if direction == +1 else "Lower",
                "Rank": rank_i,
                "Taxa": rr["Taxa"],
                "品种名": rr["品种名"],
                "亚种": rr["亚种"],
                "Z编号": rr["Z编号"],
                "Elite_Alleles_Carried": int(rr["Elite_Alleles"]),
                "Continuous_Score": float(rr["Continuous_Score"]),
                "Total_Independent_QTLs": int(rr["Total_Loci"]),
                "Phenotype_Value": "{:.3f}".format(float(rr["Phenotype"])),
            })

    # Composite multi-trait elite ratio across selected traits (averaged over non-missing traits)
    pyramiding_scores = pd.DataFrame(score_columns, index=geno_df.index)
    ratio_cols = [c for c in pyramiding_scores.columns if "_EliteN(/" in c
                  and (declared is None or c.split("_EliteN(/")[0] in declared)]
    comp_sum = np.zeros(len(pyramiding_scores), dtype=float)
    comp_cnt = np.zeros(len(pyramiding_scores), dtype=float)
    for rc in ratio_cols:
        tot = int(rc.split("(/")[1].rstrip(")"))
        if tot > 0:
            vals = pyramiding_scores[rc].to_numpy(dtype=float) / float(tot)
            ok = ~np.isnan(vals)
            comp_sum[ok] += vals[ok]
            comp_cnt[ok] += 1.0
    pyramiding_scores["Composite_N_Traits"] = comp_cnt.astype(int)
    pyramiding_scores["Composite_Elite_Index"] = np.where(
        comp_cnt > 0, np.round(comp_sum / np.maximum(comp_cnt, 1.0), 4), np.nan
    )
    if ratio_cols:
        pyramiding_scores = pyramiding_scores.sort_values("Composite_Elite_Index", ascending=False, kind="stable")
    pyramiding_scores.index.name = "Taxa"
    cols_tp = [
        "Breeding_Trait", "Target_Direction", "Rank", "Taxa", "品种名", "亚种", "Z编号",
        "Elite_Alleles_Carried", "Continuous_Score", "Total_Independent_QTLs", "Phenotype_Value"
    ]
    return pyramiding_scores, cols_tp, top_parents_rows, cv_audit_rows, panels


def plot_pair(diff_rows, out_m4, stem):
    a, b = (diff_rows[0]["_group_a"], diff_rows[0]["_group_b"]) if diff_rows else ("Group A", "Group B")
    fig, ax = plt.subplots(figsize=(7.8, 7.2), dpi=300)
    cmap_cls = {
        "Indica_Japonica_Divergent": ("#C62828", "Divergent (Fst>=0.25 or |df|>=0.4)"),
        "Subgroup_Divergent": ("#C62828", "Divergent (Fst>=0.25 or |df|>=0.4)"),
        "Moderate_Subpop_Shift": ("#FB8C00", "Moderate Subspecies Shift (0.2<=|df|<0.4)"),
        "Within_Subpop_Polymorphic": ("#1565C0", "Within-Subpop Polymorphic (both MAF>=5%)"),
        "Rare_or_Subpop_Specific": ("#78909C", "Rare / Subspecies-Specific"),
    }
    ax.plot([0, 1], [0, 1], color="#B0BEC5", ls="--", lw=1.0, zorder=1)
    ax.fill_between([0, 1], np.clip(np.array([0, 1]) - 0.2, 0, 1), np.clip(np.array([0, 1]) + 0.2, 0, 1),
                    color="#E3F2FD", alpha=0.35, zorder=0)
    for cls, (col, lbl) in cmap_cls.items():
        sub = [r for r in diff_rows if r["Differentiation_Class"] == cls]
        if sub:
            ax.scatter([r["_f_ind"] for r in sub], [r["_f_jap"] for r in sub],
                       s=34, color=col, alpha=0.80, edgecolor="white", lw=0.4, label="{} (n={})".format(lbl, len(sub)), zorder=3)
    # Label the most differentiated known loci in this run.
    labeled_syms = set()
    for r in diff_rows:
        sym = r["Known_Gene_In_QTL"]
        if sym not in ("", "-") and sym not in labeled_syms and len(labeled_syms) < 10:
            labeled_syms.add(sym)
            ax.annotate(sym, xy=(r["_f_ind"], r["_f_jap"]),
                        xytext=(min(0.95, r["_f_ind"] + 0.04), max(0.05, r["_f_jap"] - 0.05)),
                        fontsize=8.5, fontweight="bold", fontstyle="italic", color="#263238",
                        arrowprops=dict(arrowstyle="-", color="#455A64", lw=0.6))
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel(f"Allele frequency in {a}", fontsize=10.5, fontweight="bold")
    ax.set_ylabel(f"Allele frequency in {b}", fontsize=10.5, fontweight="bold")
    ax.set_title("Differentiation of {} Tier 1/2 QTL lead alleles".format(len(diff_rows)), fontsize=11.5, fontweight="bold", pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if diff_rows:
        ax.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white")
    plt.tight_layout()
    fig.savefig(str(out_m4 / f"Fig_{stem}.png"), dpi=300)
    fig.savefig(str(out_m4 / f"Fig_{stem}.pdf"))
    plt.close(fig)


def score_traits(tier12_qtls, novel_rows, known_hits, phe_df, meta_df, geno_df, snp_col_map,
                 out_m4, breed_targets, seed=2026, workers=1):
    """Compare all eligible groups, then score user-specified trait directions."""
    cols_diff, diff_rows, _, _ = allele_frequencies(
        tier12_qtls, novel_rows, known_hits, meta_df, geno_df, snp_col_map)
    file = ("Subpop_Allele_Differentiation_Indica_vs_Japonica.tsv" if "Freq_Indica" in cols_diff
            else "Subpop_Allele_Differentiation.tsv")
    with (out_m4 / file).open("x", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols_diff, delimiter="\t")
        w.writeheader()
        for r in diff_rows:
            w.writerow({k: r[k] for k in cols_diff})

    for stem, rows in frequency_panels(diff_rows):
        plot_pair(rows, out_m4, stem)

    pyramiding_scores, cols_tp, top_parents_rows, cv_audit_rows, panels = score_tables(
        tier12_qtls, phe_df, meta_df, geno_df, snp_col_map, breed_targets, seed, workers)
    cols = min(3, len(breed_targets))
    rows = math.ceil(len(breed_targets) / cols)
    fig, axes = plt.subplots(rows, cols, squeeze=False, figsize=(5.2*cols, 4.6*rows), dpi=300)
    for empty in list(axes.flat)[len(breed_targets):]:
        empty.axis("off")

    for idx_t, (t, title_en, direction) in enumerate(breed_targets):
        ax = axes.flat[idx_t]
        if t not in panels:
            ax.set_axis_off()
            ax.text(.5, .5, cv_audit_rows[idx_t]["Status"], ha="center", transform=ax.transAxes)
            continue
        df_p, slope, intercept, r_val, cv_r2, n_used_loci = panels[t]
        grp = df_p.groupby("n_fav")["y"].agg(["count", "mean", "sem"]).reset_index()
        grp_plot = grp[grp["count"] >= 5]
        if grp_plot.empty:
            ax.text(0.5, 0.5, "No groups with n >= 5", ha="center", transform=ax.transAxes)
        else:
            ax.errorbar(grp_plot["n_fav"], grp_plot["mean"], yerr=grp_plot["sem"],
                    fmt="o-", color="#1565C0" if direction == +1 else "#C62828",
                    ecolor="#546E7A", elinewidth=1.2, capsize=3.5, markersize=6, lw=1.8, zorder=3)
            x_line = np.linspace(grp_plot["n_fav"].min(), grp_plot["n_fav"].max(), 50)
            ax.plot(x_line, intercept + slope * x_line, color="#263238", ls="--", lw=1.1, alpha=0.8)
        for _, gr in grp_plot.iterrows():
            ax.text(gr["n_fav"], gr["mean"] + (gr["sem"] if not math.isnan(gr["sem"]) else 0) + (df_p["y"].std() * 0.06),
                    "n={}".format(int(gr["count"])), ha="center", va="bottom", fontsize=7.0, color="#455A64")
        cv_txt = " | 5-fold direction/slope CV R2={:.3f}".format(cv_r2) if not math.isnan(cv_r2) else ""
        ax.set_title("{}\n({} Tier1/2 loci | In-sample R2={:.3f}{})".format(
            title_en, n_used_loci, r_val ** 2, cv_txt), fontsize=8.8, fontweight="bold")
        ax.set_xlabel("Favorable Alleles (Called >=70% Loci, Scaled)", fontsize=8.5)
        ax.set_ylabel("Phenotype Mean +/- SE", fontsize=8.8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", ls=":", alpha=0.35)

    fig.suptitle("In-Sample Descriptive Allele Pyramiding Across Selected Traits (Called Genotypes, 5-Fold Direction/Slope CV)",
                 fontsize=12.0, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(str(out_m4 / "Fig_Elite_Allele_Pyramiding_Accumulation.png"), dpi=300)
    fig.savefig(str(out_m4 / "Fig_Elite_Allele_Pyramiding_Accumulation.pdf"))
    plt.close(fig)

    pyramiding_scores.to_csv(out_m4 / "Elite_Allele_Pyramiding_Accessions.tsv", sep="\t")

    with (out_m4 / "Top20_Elite_Breeding_Parents_Per_Trait.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols_tp, delimiter="\t")
        w.writeheader()
        for r in top_parents_rows:
            w.writerow(r)

    # Always refresh all audit rows, including skipped traits.
    with (out_m4 / "Pyramiding_5Fold_CV_Audit.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cv_audit_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(cv_audit_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-dir", type=Path, required=True, help="runs/NAME")
    parser.add_argument("--downstream-tag", default="no_bpea")
    parser.add_argument("--sample-meta", type=Path, required=True, help="TSV with Taxa, 亚种, 品种名, Z编号")
    parser.add_argument("--higher", nargs="+", default=[])
    parser.add_argument("--lower", nargs="+", default=[])
    parser.add_argument("--workers", type=int, default=1, help="Maximum parallel workers (default 1)")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    root, tag = args.pipeline_dir, args.downstream_tag
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", tag):
        raise ValueError("Invalid downstream tag")
    out = root / "output"
    catalog = out / "Downstream_Integration" / tag
    qtls = [row for row in read_rows(out / f"AllTraits_Master_QTL_Summary.{tag}.tsv")
            if row["Evidence_Tier"] in ("Tier 1", "Tier 2")]
    cfg = yaml.safe_load((root / "config/config.yaml").read_text())
    chosen = args.higher + args.lower
    if not chosen or len(set(chosen)) != len(chosen) or set(chosen) - set(cfg["traits"]["gwas_traits"]):
        parser.error("Choose distinct batch traits using --higher and/or --lower")
    targets = [(t, t, 1 if t in args.higher else -1) for t in chosen]
    meta = pd.read_csv(args.sample_meta, sep="\t", dtype=str, keep_default_na=False)
    phe = pd.read_csv(out / "Stage02_Phenotype/traits.clean.tsv", sep="\t", dtype={"Taxa": str})
    meta = _standardize_sample_meta(meta)
    if ("Taxa" not in set(meta) or meta.Taxa.duplicated().any()
            or set(phe.Taxa) - set(meta.Taxa)):
        raise ValueError("Missing sample metadata or duplicate IDs")
    novel = read_rows(catalog / "03_Novel_Star_Candidates_Ranked.tsv")
    known = read_rows(catalog / "01_Tier12_QTL_KnownGene_Hits.tsv")
    panel = Path(cfg.get("panel_dir", out))
    prefix = panel / "Stage01_GenotypeQC" / f"{cfg['prefix']}.final_clean"
    dest = catalog / "pyramiding"
    dest.mkdir()
    g, mapping, _ = extract_plink_genotypes(cfg["runtime"]["host_plink"], prefix,
                                            [q["Rep_SNP"] for q in qtls], dest, workers=args.workers)
    if list(phe.Taxa) != list(g.index):
        raise ValueError("Pyramiding sample order differs from Stage 02")
    score_traits(qtls, novel, known, phe, meta, g, mapping, dest, targets, cfg["random_seed"], workers=args.workers)


if __name__ == "__main__":
    main()
