#!/usr/bin/env python3
"""Stage 11: Strand-aware [up 2kb, down 1kb] 4-dimensional unweighted candidate gene prioritization."""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import re
import urllib.parse
from collections import defaultdict
from pathlib import Path
import yaml


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--windows-tsv", required=True)
    p.add_argument("--gff3", required=True)
    p.add_argument("--susie-pips", required=True)
    p.add_argument("--magma-fdr", required=True)
    p.add_argument("--ann-vcf", required=True)
    p.add_argument("--gwas-mlm", required=True)
    p.add_argument("--ricepilaf-dir", required=True)
    p.add_argument("--out-all", required=True)
    p.add_argument("--out-top", required=True)
    args = p.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    gcfg = cfg["gene_prioritization"]
    up_bp = int(gcfg["gene_up_bp"])
    down_bp = int(gcfg["gene_down_bp"])
    d1_pip = float(gcfg["dim1_pip_min"])
    d2_mag = float(gcfg["dim2_magma_p_max"])
    d3_mlm = float(gcfg["dim3_mlm_p_max"])
    d4_top = int(gcfg["dim4_ricepilaf_top_n"])
    d4_sc = float(gcfg["dim4_ricepilaf_min_score"])
    top_n = int(gcfg["top_genes_per_qtl"])
    known = gcfg.get("known_hd_genes", {}) or {}

    windows = list(csv.DictReader(open(args.windows_tsv, newline="", encoding="utf-8"), delimiter="\t"))
    hdr_all = "QTL_ID\tWindow\tCHR\tGene_ID\tKnown_Symbol\tStart\tEnd\tStrand\tIs_TE\tSuSiE_Converged\tMax_PIP\tIn_95CS\tMAGMA_P\tMAGMA_FDR\tMAGMA_FDR_Sig\tN_High_Mod\tN_Func_P\tFunc_Var_Status\tFunc_Var_MLM_P\tRicePilaf_Rank\tRicePilaf_Score\tDim1\tDim2\tDim2_Strict_FDR\tDim3\tDim4\tEvidence_Dimensions_Met\tMSU7_Note\n"
    if not windows:
        for op in (args.out_all, args.out_top):
            t = Path(op + ".tmp"); t.parent.mkdir(parents=True, exist_ok=True); t.write_text(hdr_all, encoding="utf-8"); t.replace(op)
        print("[Stage11 gene_triang] 0 Tier 1/2 windows -> graceful empty tables.")
        return

    # Deduplicate QTL scan intervals from windows
    qtl_intervals = defaultdict(list)
    win_to_qtl = {}
    for w in windows:
        qtl_intervals[w["QTL_ID"]].append((int(w["chrom"]), int(w["start"]), int(w["end"]), w["name"]))
        win_to_qtl[w["name"]] = w["QTL_ID"]

    # Parse MSU7 genes cleanly with strand
    genes_by_chr = defaultdict(list)
    for line in open(args.gff3, encoding="utf-8"):
        if not line or line.startswith("#"):
            continue
        ps = line.rstrip("\n").split("\t")
        if len(ps) < 9 or ps[2] != "gene":
            continue
        ch_s = ps[0].replace("Chr", "").replace("chr", "")
        if not ch_s.isdigit():
            continue
        ch = int(ch_s)
        m = re.search(r"ID=([^;\s]+)", ps[8])
        if not m:
            continue
        gid = m.group(1)
        m_n = re.search(r"Note=([^;\n]+)", ps[8])
        note = urllib.parse.unquote(m_n.group(1)) if m_n else ""
        is_te = "Yes" if any(k in note.lower() for k in ("transposon", "retrotransposon", "ty1-copia", "ty3-gypsy")) else "No"
        genes_by_chr[ch].append({"Gene_ID": gid, "CHR": ch, "Start": int(ps[3]), "End": int(ps[4]), "Strand": ps[6], "Is_TE": is_te, "Note": note})

    # Target genes inside any Tier 1/2 window
    target_genes = {}
    win_gene_map = defaultdict(set)
    for qid, wlist in qtl_intervals.items():
        for ch, ws, we, wname in wlist:
            for g in genes_by_chr.get(ch, []):
                if not (g["End"] < ws or g["Start"] > we):
                    target_genes[(qid, g["Gene_ID"])] = (g, wname)
                    win_gene_map[g["Gene_ID"]].add(qid)

    # A SNP may occur in overlapping windows. Evidence belongs to its own QTL.
    summary = json.loads(Path(args.susie_pips).with_name("susie_summary.json").read_text(encoding="utf-8"))
    win_conv_map = {item["window"]: item.get("status") == "OK" and item.get("converged") is True
                    for item in summary}
    if len(win_conv_map) != len(summary) or set(win_conv_map) != set(win_to_qtl):
        raise ValueError("SuSiE summary windows disagree with Stage 08")
    pips_by_qtl = defaultdict(list)
    with open(args.susie_pips, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            wn, qid = r["window"], r["QTL_ID"]
            if win_to_qtl.get(wn) != qid:
                raise ValueError(f"Unexpected SuSiE window/QTL {wn}/{qid}")
            pip = float(r["PIP"])
            if not 0 <= pip <= 1:
                raise ValueError(f"Invalid PIP for {wn}")
            in_cs = r["cs_id"].strip().startswith("CS")
            is_conv = win_conv_map[wn] and r.get("converged", "").strip().lower() in ("yes", "true", "1")
            pips_by_qtl[qid].append((int(r["POS"]), pip, in_cs, is_conv))
    for values in pips_by_qtl.values():
        values.sort(key=lambda x: x[0])
    pos_index = {qid: [x[0] for x in values] for qid, values in pips_by_qtl.items()}

    # Index MAGMA (both raw P and BH_FDR for full transparency)
    magma_p = {}
    magma_fdr = {}
    if Path(args.magma_fdr).is_file():
        with open(args.magma_fdr, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    magma_p[r["GENE"]] = float(r["P"])
                except Exception:
                    pass
                try:
                    fdr_v = r.get("BH_FDR", r.get("FDR", ""))
                    if fdr_v not in ("", "NA"):
                        magma_fdr[r["GENE"]] = float(fdr_v)
                except Exception:
                    pass

    # Index SnpEff HIGH/MODERATE -> gene -> SNP IDs, then map Q+K MLM P
    func_snps_by_gene = defaultdict(set)
    wanted_func_snps = set()
    if Path(args.ann_vcf).is_file():
        with open(args.ann_vcf, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                ps = line.split("\t", 8)
                if len(ps) < 8:
                    continue
                sid = ps[2]
                m = re.search(r"ANN=([^;\s]+)", ps[7])
                if not m:
                    continue
                for entry in m.group(1).split(","):
                    ep = entry.split("|")
                    if len(ep) >= 5 and ep[2] in ("HIGH", "MODERATE"):
                        gid = ep[4]
                        func_snps_by_gene[gid].add(sid)
                        wanted_func_snps.add(sid)

    mlm_p_map = {}
    if wanted_func_snps:
        with open(args.gwas_mlm, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                snp = r["SNP"]
                if snp not in wanted_func_snps:
                    continue
                if snp in mlm_p_map:
                    raise ValueError(f"Duplicate functional SNP in GWAS: {snp}")
                value = r["P"].strip()
                pval = None if value in ("", "NA", ".") else float(value)
                if pval is not None and not 0 <= pval <= 1:
                    raise ValueError(f"Invalid functional SNP P for {snp}: {value}")
                mlm_p_map[snp] = pval

    # Only the declared Stage 10 output is current. The cache can contain obsolete windows.
    rp_best = {}
    with (Path(args.ricepilaf_dir) / "ricepilaf_top_genes.tsv").open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if win_to_qtl.get(r["name"]) != r["QTL_ID"]:
                raise ValueError("RicePilaf and Stage 08 windows disagree")
            key = (r["QTL_ID"], r["Gene"])
            rk, sc = int(r["rank"]), float(r["combined_score"])
            prev = rp_best.get(key)
            if math.isfinite(sc) and (prev is None or (sc, -rk) > (prev[1], -prev[0])):
                rp_best[key] = (rk, sc)

    all_rows = []
    for (qid, gid), (g, wname) in target_genes.items():
        ch = g["CHR"]
        # Strand-aware window: + -> [start-up, end+down]; - -> [start-down, end+up]
        if g["Strand"] == "-":
            lo, hi = max(1, g["Start"] - down_bp), g["End"] + up_bp
        else:
            lo, hi = max(1, g["Start"] - up_bp), g["End"] + down_bp

        idxs = pos_index.get(qid, [])
        i0, i1 = bisect.bisect_left(idxs, lo), bisect.bisect_right(idxs, hi)
        max_pip_conv, in_cs_conv = 0.0, "No"
        saw_conv, saw_unconv = False, False
        for _, pv, cs_flag, is_conv in pips_by_qtl.get(qid, [])[i0:i1]:
            if is_conv:
                saw_conv = True
                if pv > max_pip_conv:
                    max_pip_conv = pv
                if cs_flag:
                    in_cs_conv = "Yes"
            else:
                saw_unconv = True

        # Non-converged SuSiE windows NEVER earn Dim1 formal PIP/CS points!
        if saw_conv:
            susie_conv_lbl = "Yes"
            max_pip = max_pip_conv
            in_cs = in_cs_conv
        elif saw_unconv or (wname in win_conv_map and not win_conv_map[wname]):
            susie_conv_lbl = "No"
            max_pip = 0.0
            in_cs = "NA"
        else:
            susie_conv_lbl = "NA"
            max_pip = 0.0
            in_cs = "No"

        mp = magma_p.get(gid, 1.0)
        mfdr = magma_fdr.get(gid, 1.0)
        magma_fdr_sig = ("Yes" if mfdr < 0.05 else "No") if gid in magma_fdr else "NA"
        fsnps = func_snps_by_gene.get(gid, set())
        n_hm = len(fsnps)
        observed = [mlm_p_map[s] for s in fsnps if mlm_p_map.get(s) is not None]
        f_mlm_p = min(observed, default=None)
        if not n_hm:
            func_status = "NO_VARIANTS"
        elif not observed:
            func_status = "NO_VALID_P"
        else:
            func_status = "OK" if len(observed) == n_hm else "PARTIAL"
        rp_rk, rp_sc = rp_best.get((qid, gid), (999999, 0.0))

        is_te = g["Is_TE"]
        d1 = 1 if (is_te == "No" and susie_conv_lbl == "Yes" and (in_cs == "Yes" or max_pip >= d1_pip)) else 0
        d2 = 1 if (is_te == "No" and mp < d2_mag) else 0
        d2_strict = 1 if (is_te == "No" and mfdr < 0.05) else 0
        d3 = 1 if (is_te == "No" and f_mlm_p is not None and f_mlm_p < d3_mlm) else 0
        d4 = 1 if (is_te == "No" and rp_rk <= d4_top and rp_sc >= d4_sc) else 0
        dims = d1 + d2 + d3 + d4

        all_rows.append({
            "QTL_ID": qid, "Window": wname, "CHR": ch, "Gene_ID": gid, "Known_Symbol": known.get(gid, "-"),
            "Start": g["Start"], "End": g["End"], "Strand": g["Strand"], "Is_TE": is_te,
            "SuSiE_Converged": susie_conv_lbl, "Max_PIP": max_pip, "In_95CS": in_cs,
            "MAGMA_P": mp, "MAGMA_FDR": mfdr, "MAGMA_FDR_Sig": magma_fdr_sig,
            "N_High_Mod": n_hm, "N_Func_P": len(observed), "Func_Var_Status": func_status,
            "Func_Var_MLM_P": "NA" if f_mlm_p is None else f"{f_mlm_p:.4e}",
            "RicePilaf_Rank": rp_rk if rp_rk < 999999 else "NA", "RicePilaf_Score": rp_sc,
            "Dim1": d1, "Dim2": d2, "Dim2_Strict_FDR": d2_strict, "Dim3": d3, "Dim4": d4,
            "Evidence_Dimensions_Met": dims, "MSU7_Note": g["Note"],
        })

    all_rows.sort(key=lambda r: (r["QTL_ID"], 0 if r["Is_TE"] == "No" else 1, -r["Evidence_Dimensions_Met"], -(r["Max_PIP"] if r["SuSiE_Converged"] == "Yes" else 0.0), r["MAGMA_P"], -r["RicePilaf_Score"]))

    def dump_rows(path: str, recs: list[dict]):
        tmp = Path(path + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        with tmp.open("w", encoding="utf-8") as fh:
            fh.write(hdr_all)
            for r in recs:
                fh.write("\t".join(map(str, [
                    r["QTL_ID"], r["Window"], r["CHR"], r["Gene_ID"], r["Known_Symbol"],
                    r["Start"], r["End"], r["Strand"], r["Is_TE"], r["SuSiE_Converged"],
                    f"{r['Max_PIP']:.4f}" if r["SuSiE_Converged"] == "Yes" else "NA", r["In_95CS"],
                    f"{r['MAGMA_P']:.4e}" if r["Gene_ID"] in magma_p else "NA",
                    f"{r['MAGMA_FDR']:.4e}" if r["Gene_ID"] in magma_fdr else "NA", r["MAGMA_FDR_Sig"],
                    r["N_High_Mod"], r["N_Func_P"], r["Func_Var_Status"], r["Func_Var_MLM_P"],
                    r["RicePilaf_Rank"], f"{r['RicePilaf_Score']:.3f}",
                    r["Dim1"], r["Dim2"], r["Dim2_Strict_FDR"], r["Dim3"], r["Dim4"],
                    r["Evidence_Dimensions_Met"], r["MSU7_Note"]
                ])) + "\n")
        tmp.replace(path)

    dump_rows(args.out_all, all_rows)
    by_qtl = defaultdict(list)
    for r in all_rows:
        if r["Is_TE"] == "No" and len(by_qtl[r["QTL_ID"]]) < top_n:
            by_qtl[r["QTL_ID"]].append(r)
    top_recs = [r for qid in sorted(by_qtl) for r in by_qtl[qid]]
    dump_rows(args.out_top, top_recs)
    print(f"[Stage11 gene_triang] total_genes={len(all_rows)} top_exported={len(top_recs)}")


if __name__ == "__main__":
    main()
