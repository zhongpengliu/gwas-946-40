"""Compare aligned effect signs at shared regions and plot pairwise correlations."""
from collections import defaultdict
from copy import copy
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import math
import re
from pathlib import Path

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


def read_anchor_references(pipe, snps):
    """Use the final panel's allele coding. Ambiguous IDs have no reference."""
    refs = {}
    if not snps:
        return refs
    cfg = yaml.safe_load((pipe / "config/config.yaml").read_text())
    panel = Path(cfg.get("panel_dir", pipe / "output"))
    path = panel / "Stage01_GenotypeQC" / f"{cfg['prefix']}.final_clean.bim"
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            fields = line.split()
            if len(fields) < 6 or fields[1] not in snps:
                continue
            chrom, sid, _, bp, a1, a2 = fields[:6]
            pair = (a1.upper(), a2.upper())
            if sid in refs or pair[0] == pair[1] or not set(pair) <= set("ACGT"):
                refs[sid] = None
            else:
                refs[sid] = (chrom.lower().replace("chr", "", 1), bp, pair)
    return refs


def harmonize_effect(row, ref):
    """Return (status, (beta, SE, P, Z)) oriented to BIM A1 on the same panel strand."""
    if ref is None:
        return "INVALID_BIM_REFERENCE", None
    chrom, bp, pair = ref
    if row["CHR"] != chrom or row["BP"] != bp:
        return "COORDINATE_MISMATCH", None
    alleles = (row["A1"].upper(), row["A2"].upper())
    if alleles not in (pair, pair[::-1]):
        return "ALLELE_MISMATCH", None
    beta, se, p = (parse_float(row[k]) for k in ("BETA", "SE", "P"))
    if beta is None or se is None or se <= 0 or p is None or not 0 <= p <= 1:
        return "INVALID_STATISTIC", None
    if alleles != pair:
        beta = -beta
    if not math.isfinite(beta / se):
        return "INVALID_STATISTIC", None
    return ("ALIGNED" if alleles == pair else "FLIPPED"), (beta, se, p, beta / se)


def read_trait_effects(pipe, t, snps, refs):
    results = {}
    path = pipe / "output" / "Stage04_SingleLocus_LMM" / "std" / f"rmvp_mlm.{t}.gwas.tsv"
    if not path.is_file():
        return results
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if not {"SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"}.issubset(header):
            for sid in snps:
                results[t, sid] = ("INVALID_HEADER", None)
            return results
        idx_snp = header.index("SNP")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= idx_snp or fields[idx_snp] not in snps:
                continue
            sid = fields[idx_snp]
            if (t, sid) in results:
                results[t, sid] = ("DUPLICATE_SNP", None)
            elif len(fields) != len(header):
                results[t, sid] = ("INVALID_ROW", None)
            else:
                results[t, sid] = harmonize_effect(dict(zip(header, fields)), refs.get(sid))
    return results


def read_anchor_effects(pipe, needed, refs, workers=1):
    # Each process scans a different full GWAS table, returning only the requested markers.
    if workers == 1 or len(needed) < 2:
        return {k: v for t, snps in needed.items() for k, v in read_trait_effects(pipe, t, snps, refs).items()}
    results = {}
    with ProcessPoolExecutor(max_workers=min(workers, len(needed))) as pool:
        scans = [pool.submit(read_trait_effects, pipe, t, snps, {s: refs.get(s) for s in snps})
                 for t, snps in needed.items()]
        for scan in scans:
            results.update(scan.result())
    return results


def summarize_anchor(h, traits, sid, ref, effects, n_tests):
    # The denominator includes missing tests. Discovery and this screen share the panel.
    cutoff = 0.05 / max(1, n_tests)
    positive, negative, details = [], [], []
    n_valid = 0
    for t in traits:
        status, stats = effects.get((t, sid), ("MISSING", None))
        if ref is None:
            status, stats = ("NO_ANCHOR" if not sid else "INVALID_BIM_REFERENCE"), None
        if stats is None:
            details.append(f"{t}:{status}")
            continue
        b, se, p, z = stats
        n_valid += 1
        supported = p <= cutoff and b != 0
        if supported:
            (positive if b > 0 else negative).append(f"{t}({b:+.5g})")
        details.append(f"{t}:{status},BETA={b:+.6g},SE={se:.6g},Z={z:+.3g},P={p:.6g},"
                       f"P_Bonf={min(1.0, p * n_tests):.6g},Supported={int(supported)}")

    n_supported = len(positive) + len(negative)
    n_families = parse_float(h.get("N_Trait_Families"))
    pattern = "Unresolved"
    if (n_supported >= 2 and n_supported == len(traits) == int(h["N_Traits"])
            and (n_families is None or n_families >= 2)):
        pattern = "Opposite_Signs" if positive and negative else "Same_Sign"
    return {
        "Hotspot_ID": h["Hotspot_ID"], "CHR": h["CHR"], "Anchor_SNP": sid or "NA",
        "Effect_Allele_A1": ref[2][0] if ref else "NA",
        "N_Traits": h["N_Traits"], "N_Valid_Traits": n_valid, "N_Supported_Traits": n_supported,
        "N_Trait_Families": h.get("N_Trait_Families", "NA"), "Trait_Families": h.get("Trait_Families", "NA"),
        "N_Planned_Tests": n_tests, "Bonferroni_Cutoff": f"{cutoff:.8g}",
        "Pleiotropy_Pattern": pattern, "Scope": "Descriptive_anchor_signs_after_selection",
        "Positive_BETA_Traits": "; ".join(positive) or "-",
        "Negative_BETA_Traits": "; ".join(negative) or "-",
        "Known_Genes_In_Hotspot": h["Known_Genes_In_Hotspot"],
        "Novel_Star_TierA_In_Hotspot": h["Novel_Star_TierA_In_Hotspot"],
        "Full_Effect_Details": " | ".join(details),
    }


def build_pleiotropy_synergy_and_corr(pipe, hotspots, tier12_qtls, overview_rows, out_dir_m2, workers=1):
    """Plot pairwise correlations and descriptive anchor directions for shared regions."""
    phe_df = pd.read_csv(pipe / "output" / "Stage02_Phenotype" / "traits.clean.tsv", sep="\t")
    trait_cols = [r["Trait"] for r in overview_rows if r["Trait"] in phe_df.columns]
    data = phe_df[trait_cols].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    present = data.notna().astype(int)
    (present.T @ present).to_csv(out_dir_m2 / "Phenotype_Pearson_N.tsv", sep="\t")
    corr = data.corr(method="pearson")
    corr.to_csv(out_dir_m2 / "Phenotype_Pearson_Corr.tsv", sep="\t", float_format="%.4f", na_rep="NA")

    fig, ax = plt.subplots(figsize=(14, 12.5), dpi=300)
    im = ax.imshow(corr.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(trait_cols)))
    ax.set_yticks(range(len(trait_cols)))
    ax.set_xticklabels(trait_cols, rotation=90, fontsize=7.5)
    ax.set_yticklabels(trait_cols, fontsize=7.5)
    cbar = plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("Pearson r", fontsize=10)
    ax.set_title("Phenotypic Correlation Matrix (pairwise complete observations)", fontsize=12.5, fontweight="bold", pad=12)
    plt.tight_layout()
    fig.savefig(str(out_dir_m2 / "Fig_Pheno_Correlation_Heatmap.png"), dpi=300)
    fig.savefig(str(out_dir_m2 / "Fig_Pheno_Correlation_Heatmap.pdf"))
    plt.close(fig)

    flag_traits = trait_cols
    # One anchor per shared region. The additional heatmap traits are descriptive only.
    anchors = []
    needed = defaultdict(set)
    for h in hotspots:
        c, st, en = int(h["CHR"]), int(h["Start"]), int(h["End"])
        traits = list(dict.fromkeys(x.strip() for x in h["Traits_Raw"].split(";") if x.strip()))
        candidates = []
        for q in tier12_qtls:
            if int(q["CHR"]) == c and int(q["Start"]) <= en and int(q["End"]) >= st and q["Trait"] in traits:
                p = parse_float(q["Min_P"])
                if p is not None and 0 <= p <= 1:
                    candidates.append((p, q["Rep_SNP"], int(q["Rep_BP"])))
        _, sid, bp = min(candidates, default=(None, None, None))
        anchors.append((h, traits, sid, bp))
        if sid:
            for t in traits + flag_traits:
                needed[t].add(sid)

    refs = read_anchor_references(pipe, {sid for _, _, sid, _ in anchors if sid})
    effects = read_anchor_effects(pipe, needed, refs, workers)
    n_tests = sum(len(traits) for _, traits, _, _ in anchors)
    syn_rows = []
    for h, traits, sid, bp in anchors:
        ref = refs.get(sid)
        if ref and ref[:2] != (str(h["CHR"]), str(bp)):
            ref = None
        syn_rows.append(summarize_anchor(h, traits, sid, ref, effects, n_tests))

    cols_syn = [
        "Hotspot_ID", "CHR", "Anchor_SNP", "Effect_Allele_A1", "N_Traits",
        "Pleiotropy_Pattern", "Positive_BETA_Traits", "Negative_BETA_Traits",
        "Known_Genes_In_Hotspot", "Novel_Star_TierA_In_Hotspot", "Full_Effect_Details",
        "N_Valid_Traits", "N_Supported_Traits", "N_Trait_Families", "Trait_Families",
        "N_Planned_Tests", "Bonferroni_Cutoff", "Scope",
    ]
    with (out_dir_m2 / "Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols_syn, delimiter="\t")
        w.writeheader()
        for r in syn_rows:
            w.writerow(r)

    # Heatmap of Top 18 hotspots x selected traits (signed Z-score, capped at [-12, 12])
    top_hs_rows = syn_rows[:18]
    mat = np.full((max(1, len(top_hs_rows)), len(flag_traits)), np.nan)
    ylabels = []
    for i, sr in enumerate(top_hs_rows):
        snp = sr["Anchor_SNP"]
        kstr = sr["Known_Genes_In_Hotspot"]
        tag_g = kstr.split("(")[0].split(";")[0].strip() if (kstr and kstr != "-") else "Unmatched"
        ylabels.append("{} [{}]".format(sr["Hotspot_ID"], tag_g))
        for j, t in enumerate(flag_traits):
            _, stats = effects.get((t, snp), (None, None))
            if stats is not None and sr["Effect_Allele_A1"] != "NA":
                mat[i, j] = np.clip(stats[3], -12.0, 12.0)

    fig, ax = plt.subplots(figsize=(13.5, 8.2), dpi=300)
    cmap = copy(plt.get_cmap("RdBu_r"))
    cmap.set_bad("#BDBDBD")
    im = ax.imshow(mat, cmap=cmap, vmin=-12, vmax=12, aspect="auto")
    if not top_hs_rows:
        ax.text(0.5, 0.5, "No shared regions", transform=ax.transAxes, ha="center")
    ax.set_xticks(range(len(flag_traits)))
    ax.set_xticklabels(flag_traits, rotation=42, ha="right", fontsize=8.8)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=8.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if abs(v) >= 3.0:
                ax.text(j, i, "{:+.1f}".format(v), ha="center", va="center",
                        fontsize=6.8, color="white" if abs(v) > 6.5 else "black", fontweight="bold")
    cbar = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("Signed Effect Z-score (BETA / SE, capped at +/-12)", fontsize=9.5)
    ax.set_title("Shared Region Anchors: Descriptive Z Scores for BIM A1 (gray = unavailable)",
                 fontsize=12, fontweight="bold", pad=10)
    plt.tight_layout()
    fig.savefig(str(out_dir_m2 / "Fig_Pleiotropy_Effect_Direction_Heatmap.png"), dpi=300)
    fig.savefig(str(out_dir_m2 / "Fig_Pleiotropy_Effect_Direction_Heatmap.pdf"))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-dir", type=Path, required=True, help="runs/NAME")
    parser.add_argument("--downstream-tag", default="no_bpea")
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
    traits = read_rows(catalog / "00_Traits_Overview.tsv")
    hotspots = read_rows(catalog / "04_Pleiotropic_QTL_Hotspots.tsv")
    dest = catalog / "shared_regions"
    dest.mkdir()
    build_pleiotropy_synergy_and_corr(root, hotspots, qtls, traits, dest, args.workers)


if __name__ == "__main__":
    main()
