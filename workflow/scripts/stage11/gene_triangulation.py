#!/usr/bin/env python3
"""Stage 11: Strand-aware [up 2kb, down 1kb] multi-dimensional unweighted candidate gene prioritization."""
from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import json
import math
import re
import sys
import urllib.parse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import canonical_gene_id, load_ricepilaf_id_aliases, parse_rice_chrom, read_chrom_map
from workflow.models import VERSION
from workflow.scripts.stage10.ricepilaf_audit import interval_map
from workflow.tables import gene_labels, source_labels


def interval_genes(gff3, qtl_intervals, up_bp=2000, down_bp=1000, chrom_map=None):
    """Parse genes with strand and assign all windows overlapping each gene's strand-aware regulatory span [lo, hi]."""
    genes_by_chr = defaultdict(list)
    with open(gff3, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[2] != "gene":
                continue
            ch = parse_rice_chrom(ps[0], chrom_map)
            if ch is None:
                continue
            m = re.search(r"ID=([^;\s]+)", ps[8])
            if not m:
                continue
            raw_gid = m.group(1)
            gid = canonical_gene_id(raw_gid)
            m_n = re.search(r"Note=([^;\n]+)", ps[8])
            if not m_n:
                m_n = re.search(r"Description=([^;\n]+)", ps[8])
            note = urllib.parse.unquote(m_n.group(1)) if m_n else ""
            is_te = "Yes" if any(k in note.lower() for k in ("transposon", "retrotransposon", "ty1-copia", "ty3-gypsy")) else "No"
            gstart, gend, strand = int(ps[3]), int(ps[4]), ps[6]
            if strand == "-":
                lo, hi = max(1, gstart - down_bp), gend + up_bp
            else:
                lo, hi = max(1, gstart - up_bp), gend + down_bp
            genes_by_chr[ch].append({
                "Gene_ID": gid, "Raw_ID": raw_gid, "CHR": ch,
                "Start": gstart, "End": gend, "Lo": lo, "Hi": hi,
                "Strand": strand, "Is_TE": is_te, "Note": note,
            })

    target_genes = {}
    for qid, wlist in qtl_intervals.items():
        # Include any gene whose body overlaps a QTL window, and record every window overlapping its [Lo, Hi] scoring span.
        body_genes = {}
        for ch, ws, we, _wname in wlist:
            for g in genes_by_chr.get(ch, []):
                if not (g["End"] < ws or g["Start"] > we):
                    body_genes[g["Gene_ID"]] = g
        for gid, g in body_genes.items():
            covering = []
            for ch, ws, we, wname in wlist:
                if ch == g["CHR"] and not (g["Hi"] < ws or g["Lo"] > we):
                    if wname not in covering:
                        covering.append((ws, we, wname))
            target_genes[(qid, gid)] = (g, covering)
    return target_genes


def read_susie(pip_file, win_to_qtl, source=None):
    summary = json.loads(Path(pip_file).with_name("susie_summary.json").read_text(encoding="utf-8"))
    win_conv_map = {item["window"]: item.get("status") == "OK" and item.get("converged") is True
                    for item in summary}
    if len(win_conv_map) != len(summary) or set(win_conv_map) != set(win_to_qtl):
        raise ValueError("SuSiE summary windows disagree with Stage 08")
    expected, seen, checks = {}, {}, {}
    if source:
        trait, mode = source["Source_Trait"], source["SuSiE_Input"]
        for item in summary:
            name = item["window"]
            if (item.get("input_mode") != mode or item.get("QTL_ID") != win_to_qtl[name]
                    or item.get("source_batch") != source["Source_Batch"]
                    or item.get("phenotype_file") != f"trait.{trait}.txt"):
                raise ValueError(f"Wrong SuSiE input mode, batch, QTL or phenotype for {name}")
            expected[name] = item["n_snps"] if win_conv_map[name] else 0
            seen[name] = set()
    pips_by_qtl = defaultdict(list)
    with open(pip_file, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        if source:
            if fields[:2] != ["window", "QTL_ID"] or len(fields) != len(set(fields)) or "SuSiE_Input" not in fields:
                raise ValueError(f"Invalid SuSiE PIP header for {trait}")
            header = ("\t".join(fields[2:]) + "\n").encode()
            checks = {w: hashlib.sha256(header) for w in expected}
        for r in reader:
            wn, qid = r["window"], r["QTL_ID"]
            if win_to_qtl.get(wn) != qid:
                raise ValueError(f"Unexpected SuSiE window/QTL {wn}/{qid}")
            if source:
                snp = r.get("SNP")
                if (None in r or None in r.values() or r.get("SuSiE_Input") != mode or not snp or snp in seen[wn]
                        or r.get("converged") != "Yes" or not win_conv_map[wn]):
                    raise ValueError(f"Invalid SuSiE input or duplicate marker for {wn}")
                seen[wn].add(snp)
                checks[wn].update(("\t".join(r[k] for k in fields[2:]) + "\n").encode())
            pip = float(r["PIP"])
            if not 0 <= pip <= 1:
                raise ValueError(f"Invalid PIP for {wn}")
            in_cs = r["cs_id"].strip().startswith("CS")
            is_conv = win_conv_map[wn] and r.get("converged", "").strip().lower() in ("yes", "true", "1")
            pips_by_qtl[qid].append((int(r["POS"]), pip, in_cs, is_conv, wn))
    if source:
        for item in summary:
            name = item["window"]
            if (len(seen[name]) != expected[name] or
                    (win_conv_map[name] and checks[name].hexdigest() != item.get("pip_sha256"))):
                raise ValueError(f"Incomplete or mismatched SuSiE PIP table for {trait} {name}")
    for values in pips_by_qtl.values():
        values.sort(key=lambda x: x[0])
    pos_by_qtl = {qid: [x[0] for x in values] for qid, values in pips_by_qtl.items()}
    return win_conv_map, pips_by_qtl, pos_by_qtl


def read_magma(path):
    magma_p = {}
    magma_fdr = {}
    if Path(path).is_file():
        with open(path, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                gene = canonical_gene_id(r["GENE"])
                p, fdr = float(r["P"]), float(r["BH_FDR"])
                if gene in magma_p or not (0 <= p <= 1 and 0 <= fdr <= 1):
                    raise ValueError(f"Duplicate or invalid MAGMA record: {gene}")
                magma_p[gene] = p
                magma_fdr[gene] = fdr
    return magma_p, magma_fdr


def read_functional(ann_vcf, gwas_mlm):
    func_snps_by_gene = defaultdict(set)
    wanted_func_snps = set()
    if Path(ann_vcf).is_file():
        with open(ann_vcf, encoding="utf-8", errors="replace") as fh:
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
                        gid = canonical_gene_id(ep[4])
                        if gid:
                            func_snps_by_gene[gid].add(sid)
                            wanted_func_snps.add(sid)

    mlm_p_map = {}
    if wanted_func_snps:
        with open(gwas_mlm, newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader)
            snp_col, p_col = header.index("SNP"), header.index("P")
            for row in reader:
                if not row:
                    continue
                snp = row[snp_col]
                if snp not in wanted_func_snps:
                    continue
                if snp in mlm_p_map:
                    raise ValueError(f"Duplicate functional SNP in GWAS: {snp}")
                value = row[p_col].strip()
                pval = None if value in ("", "NA", ".") else float(value)
                if pval is not None and not 0 <= pval <= 1:
                    raise ValueError(f"Invalid functional SNP P for {snp}: {value}")
                mlm_p_map[snp] = pval
    return func_snps_by_gene, mlm_p_map


def read_ricepilaf(directory, win_to_qtl, install_dir=None, intervals=None, top_n=None, require_qc=False):
    if not directory:
        return {}
    from workflow.scripts.stage10.ricepilaf_audit import window_qc
    audit_file = Path(directory)/"ricepilaf_window_qc.tsv"
    if require_qc and not audit_file.is_file():
        raise ValueError("Missing RicePilaf window QC")
    audit = window_qc(audit_file, win_to_qtl, intervals, top_n) if audit_file.is_file() else None
    aliases = load_ricepilaf_id_aliases(install_dir)
    rp_best = {}
    ranks, genes = defaultdict(set), defaultdict(set)
    with (Path(directory)/"ricepilaf_top_genes.tsv").open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not {"name", "QTL_ID", "rank", "Gene", "combined_score"}.issubset(reader.fieldnames or []):
            raise ValueError("Incomplete RicePilaf rank header")
        for r in reader:
            name = r["name"]
            if (win_to_qtl.get(name) != r["QTL_ID"] or
                    (audit is not None and r.get("interval") != audit[name]["interval"])):
                raise ValueError("RicePilaf and Stage 08 windows disagree")
            gid = canonical_gene_id(r["Gene"])
            rk, sc = int(r["rank"]), float(r["combined_score"])
            if not gid or not math.isfinite(sc) or rk < 1 or rk in ranks[name] or gid in genes[name]:
                raise ValueError(f"Invalid RicePilaf rank, score or gene in {name}")
            ranks[name].add(rk)
            genes[name].add(gid)
            for cand_id in (gid, aliases.get(gid)):
                if not cand_id:
                    continue
                key = (r["QTL_ID"], cand_id)
                prev = rp_best.get(key)
                if prev is None or (sc, -rk) > (prev[1], -prev[0]):
                    rp_best[key] = (rk, sc)
    for name in win_to_qtl:
        expected = int(audit[name]["Top_Genes"]) if audit is not None else len(ranks[name])
        # Each rank is a unique positive integer. Check the full 1..N range without allocating it.
        if ((not expected and audit is None) or len(ranks[name]) != expected
                or max(ranks[name], default=0) != expected):
            raise ValueError(f"Incomplete or unexplained empty RicePilaf ranks for {name}")
    return rp_best


def format_pip(row):
    return f"{row['Max_PIP']:.6g}" if row["SuSiE_Converged"] == "Yes" else "NA"


def primary_converged_window(lo, hi, conv_windows, qtl_bounds):
    """Assign a gene deterministically to the single converged window with maximum clearance from artificial interior cuts.

    This geometric rule is completely blind to PIPs, preventing boundary-truncation artifacts from outvoting
    a full-peak window.
    """
    mid = 0.5 * (lo + hi)
    q_lo, q_hi = qtl_bounds
    best = None
    best_key = None
    for order_idx, (ws, we, wname) in enumerate(conv_windows):
        left_clear = (mid - ws) if ws > q_lo else float("inf")
        right_clear = (we - mid) if we < q_hi else float("inf")
        clearance = min(left_clear, right_clear)
        center_dist = abs(mid - 0.5 * (ws + we))
        key = (clearance, -center_dist, -order_idx)
        if best_key is None or key > best_key:
            best_key = key
            best = wname
    return best


def select_candidates(ranked, top_n):
    by_qtl = defaultdict(list)
    for row in ranked:
        if row["Is_TE"] == "No":
            by_qtl[row["QTL_ID"]].append(row)
    selected = []
    for rows in by_qtl.values():
        chosen = rows[:top_n]
        if chosen and len(rows) > top_n and rows[top_n]["Evidence_Dimensions_Met"] == chosen[-1]["Evidence_Dimensions_Met"]:
            nxt = rows[top_n]
            chosen[-1]["Next_Same_Score_Gene"] = nxt["Gene_ID"]
            chosen[-1]["Next_Same_Score_PIP"] = format_pip(nxt)
        selected.extend(chosen)
    return selected


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--trait", default="")
    p.add_argument("--windows-tsv", required=True)
    p.add_argument("--gff3", required=True)
    p.add_argument("--susie-pips", required=True)
    p.add_argument("--magma-fdr", required=True)
    p.add_argument("--ann-vcf", required=True)
    p.add_argument("--gwas-mlm", required=True)
    p.add_argument("--ricepilaf-dir", default="")
    p.add_argument("--out-all", required=True)
    p.add_argument("--out-top", required=True)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    use_rp = cfg.get("models", {}).get("ricepilaf", True)
    if use_rp and not args.ricepilaf_dir:
        p.error("--ricepilaf-dir is required when models.ricepilaf is true")
    if not use_rp and args.ricepilaf_dir:
        p.error("Disabled models.ricepilaf cannot accept --ricepilaf-dir")
    rp_install = (cfg.get("runtime") or {}).get("ricepilaf_dir") if use_rp else None

    raw_source = source_labels(cfg, args.trait) if args.trait else {}
    source = gene_labels(raw_source, cfg["finemapping"]["input_mode"])
    gcfg = cfg["gene_prioritization"]
    up_bp = int(gcfg["gene_up_bp"])
    down_bp = int(gcfg["gene_down_bp"])
    d1_pip = float(gcfg["dim1_pip_min"])
    d2_mag = float(gcfg["dim2_magma_p_max"])
    d3_mlm = float(gcfg["dim3_mlm_p_max"])
    d4_top = int(gcfg.get("dim4_ricepilaf_top_n", 3))
    d4_sc = float(gcfg.get("dim4_ricepilaf_min_score", 10.0))
    top_n = int(gcfg["top_genes_per_qtl"])
    known = {canonical_gene_id(k): v for k, v in (gcfg.get("known_genes") or {}).items()}

    with open(args.windows_tsv, newline="", encoding="utf-8") as fh:
        windows = list(csv.DictReader(fh, delimiter="\t"))
    hdr_all = (
        "QTL_ID\tWindow\tCHR\tGene_ID\tKnown_Symbol\tStart\tEnd\tStrand\tIs_TE\tSuSiE_Converged\t"
        "Max_PIP\tIn_CS\tCS_Coverage\tMAGMA_P\tMAGMA_FDR\tMAGMA_FDR_Sig\tN_High_Mod\tN_Func_P\t"
        "Func_Var_Status\tFunc_Var_MLM_P\tRicePilaf_Rank\tRicePilaf_Score\tDim1\tDim2\tDim2_Strict_FDR\t"
        "Dim3\tDim4\tEvidence_Dimensions_Met\tMSU7_Note\tNext_Same_Score_Gene\tNext_Same_Score_PIP\t"
        "Covering_Windows\tEvidence_Window\tSuSiE_Window_Status\tCross_Window_PIP_Note"
    )
    hdr_all += "".join("\t" + field for field in source) + "\n"
    if not windows:
        if source:
            read_susie(args.susie_pips, {}, source)
        for op in (args.out_all, args.out_top):
            t = Path(op + ".tmp")
            t.parent.mkdir(parents=True, exist_ok=True)
            t.write_text(hdr_all, encoding="utf-8")
            t.replace(op)
        print("[Stage11 gene_triang] 0 Tier 1/2 windows -> graceful empty tables.")
        return

    qtl_intervals = defaultdict(list)
    win_to_qtl = {}
    for w in windows:
        qtl_intervals[w["QTL_ID"]].append((int(w["chrom"]), int(w["start"]), int(w["end"]), w["name"]))
        win_to_qtl[w["name"]] = w["QTL_ID"]
    qtl_bounds = {
        qid: (min(ws for _, ws, _, _ in wlist), max(we for _, _, we, _ in wlist))
        for qid, wlist in qtl_intervals.items()
    }

    tasks = [
        (read_functional, args.ann_vcf, args.gwas_mlm),
        (interval_genes, args.gff3, qtl_intervals, up_bp, down_bp,
         read_chrom_map(cfg.get("input", {}).get("chrom_map"))),
        (read_magma, args.magma_fdr),
        (read_susie, args.susie_pips, win_to_qtl, source),
        (read_ricepilaf, args.ricepilaf_dir, win_to_qtl, rp_install, interval_map(windows),
         (cfg.get("ricepilaf") or {}).get("top_n"), cfg.get("pipeline_version") == VERSION),
    ]
    if args.workers == 1:
        results = [fn(*inputs) for fn, *inputs in tasks]
    else:
        with ProcessPoolExecutor(max_workers=min(len(tasks), args.workers)) as pool:
            futures = [pool.submit(fn, *inputs) for fn, *inputs in tasks]
            results = [job.result() for job in futures]
    (func_snps_by_gene, mlm_p_map), target_genes, (magma_p, magma_fdr), susie, rp_best = results
    win_conv_map, pips_by_qtl, _ = susie
    pips_by_win = defaultdict(list)
    for values in pips_by_qtl.values():
        for pos, pv, cs_flag, is_conv, wn in values:
            pips_by_win[wn].append((pos, pv, cs_flag, is_conv))
    for values in pips_by_win.values():
        values.sort(key=lambda x: x[0])
    pos_by_win = {wn: [x[0] for x in values] for wn, values in pips_by_win.items()}

    def window_gene_stats(wn, lo, hi):
        idxs = pos_by_win.get(wn, [])
        i0, i1 = bisect.bisect_left(idxs, lo), bisect.bisect_right(idxs, hi)
        if i0 >= i1:
            return False, 0.0, False
        w_pip = 0.0
        w_cs = False
        has_conv = False
        for _, pv, cs_flag, is_conv in pips_by_win[wn][i0:i1]:
            if is_conv:
                has_conv = True
                if pv > w_pip:
                    w_pip = pv
                if cs_flag:
                    w_cs = True
        return has_conv, w_pip, w_cs

    all_rows = []
    for (qid, gid), (g, covering_tuples) in target_genes.items():
        ch = g["CHR"]
        lo, hi = g["Lo"], g["Hi"]
        covering_wins = [wname for _, _, wname in covering_tuples]
        conv_tuples = [(ws, we, wname) for ws, we, wname in covering_tuples if win_conv_map.get(wname) is True]
        any_cov_unconv = any(win_conv_map.get(wname) is False for wname in covering_wins)

        if conv_tuples:
            prim_wn = primary_converged_window(lo, hi, conv_tuples, qtl_bounds[qid])
            has_snps, prim_pip, prim_cs = window_gene_stats(prim_wn, lo, hi)
            win_status = "PARTIAL_UNCONVERGED" if any_cov_unconv else "ALL_CONVERGED"
            if has_snps:
                susie_conv_lbl = "Yes"
                max_pip = prim_pip
                in_cs = "Yes" if prim_cs else "No"
                wname = prim_wn
                ev_window = prim_wn
            else:
                susie_conv_lbl = "NA"
                max_pip = 0.0
                in_cs = "No"
                wname = prim_wn
                ev_window = "NA"
                if not any_cov_unconv:
                    win_status = "NO_SNPS"

            if len(conv_tuples) == 1:
                cross_note = "SINGLE_WINDOW"
            else:
                prim_d1 = bool(has_snps and (prim_cs or prim_pip >= d1_pip))
                discord = []
                for _, _, other_wn in conv_tuples:
                    if other_wn == prim_wn:
                        continue
                    o_has, o_pip, o_cs = window_gene_stats(other_wn, lo, hi)
                    o_d1 = bool(o_has and (o_cs or o_pip >= d1_pip))
                    if o_d1 != prim_d1:
                        discord.append(f"{other_wn}:PIP={o_pip:.4g},CS={'Yes' if o_cs else 'No'}")
                cross_note = f"DISCORDANT_DIM1({';'.join(discord)})" if discord else "CONSISTENT"
        elif any_cov_unconv:
            susie_conv_lbl = "No"
            max_pip = 0.0
            in_cs = "NA"
            wname = covering_wins[0]
            ev_window = "NA"
            win_status = "NOT_CONVERGED"
            cross_note = "NO_CONVERGED_WINDOW"
        else:
            susie_conv_lbl = "NA"
            max_pip = 0.0
            in_cs = "No"
            wname = covering_wins[0]
            ev_window = "NA"
            win_status = "NO_SNPS"
            cross_note = "SINGLE_WINDOW"

        cov_windows_str = ";".join(covering_wins)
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
        rp_rk, rp_sc = rp_best.get((qid, gid), (999999, 0.0)) if use_rp else (999999, 0.0)

        is_te = g["Is_TE"]
        d1 = 1 if (is_te == "No" and susie_conv_lbl == "Yes" and (in_cs == "Yes" or max_pip >= d1_pip)) else 0
        d2 = 1 if (is_te == "No" and mp < d2_mag) else 0
        d2_strict = 1 if (is_te == "No" and mfdr < 0.05) else 0
        d3 = 1 if (is_te == "No" and f_mlm_p is not None and f_mlm_p < d3_mlm) else 0
        d4 = 1 if (use_rp and is_te == "No" and rp_rk <= d4_top and rp_sc >= d4_sc) else 0
        dims = d1 + d2 + d3 + d4

        all_rows.append({
            "QTL_ID": qid, "Window": wname, "CHR": ch, "Gene_ID": gid,
            "Known_Symbol": known.get(gid, "-"),
            "Start": g["Start"], "End": g["End"], "Strand": g["Strand"], "Is_TE": is_te,
            "SuSiE_Converged": susie_conv_lbl, "Max_PIP": max_pip, "In_CS": in_cs,
            "MAGMA_P": mp, "MAGMA_FDR": mfdr, "MAGMA_FDR_Sig": magma_fdr_sig,
            "N_High_Mod": n_hm, "N_Func_P": len(observed), "Func_Var_Status": func_status,
            "Func_Var_MLM_P": "NA" if f_mlm_p is None else f"{f_mlm_p:.4e}",
            "RicePilaf_Rank": (rp_rk if rp_rk < 999999 else "NA") if use_rp else "DISABLED",
            "RicePilaf_Score": rp_sc,
            "Dim1": d1, "Dim2": d2, "Dim2_Strict_FDR": d2_strict, "Dim3": d3, "Dim4": d4,
            "Evidence_Dimensions_Met": dims, "MSU7_Note": g["Note"],
            "Covering_Windows": cov_windows_str, "Evidence_Window": ev_window,
            "SuSiE_Window_Status": win_status, "Cross_Window_PIP_Note": cross_note,
        })

    all_rows.sort(key=lambda r: (
        r["QTL_ID"],
        0 if r["Is_TE"] == "No" else 1,
        -r["Evidence_Dimensions_Met"],
        -(r["Max_PIP"] if r["SuSiE_Converged"] == "Yes" else 0.0),
        r["MAGMA_P"],
        -r["RicePilaf_Score"],
        r["Gene_ID"],
    ))

    def dump_rows(path: str, recs: list[dict]):
        tmp = Path(path + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        with tmp.open("w", encoding="utf-8") as fh:
            fh.write(hdr_all)
            for r in recs:
                rp_sc_str = f"{r['RicePilaf_Score']:.3f}" if use_rp else "NA"
                fh.write("\t".join(map(str, [
                    r["QTL_ID"], r["Window"], r["CHR"], r["Gene_ID"], r["Known_Symbol"],
                    r["Start"], r["End"], r["Strand"], r["Is_TE"], r["SuSiE_Converged"],
                    format_pip(r), r["In_CS"], cfg["finemapping"]["coverage"],
                    r["MAGMA_P"] if r["Gene_ID"] in magma_p else "NA",
                    r["MAGMA_FDR"] if r["Gene_ID"] in magma_fdr else "NA", r["MAGMA_FDR_Sig"],
                    r["N_High_Mod"], r["N_Func_P"], r["Func_Var_Status"], r["Func_Var_MLM_P"],
                    r["RicePilaf_Rank"], rp_sc_str,
                    r["Dim1"], r["Dim2"], r["Dim2_Strict_FDR"], r["Dim3"], r["Dim4"],
                    r["Evidence_Dimensions_Met"], r["MSU7_Note"],
                    r.get("Next_Same_Score_Gene", "NA"), r.get("Next_Same_Score_PIP", "NA"),
                    r["Covering_Windows"], r["Evidence_Window"],
                    r["SuSiE_Window_Status"], r["Cross_Window_PIP_Note"],
                    *source.values(),
                ])) + "\n")
        tmp.replace(path)

    top_recs = select_candidates(all_rows, top_n)
    dump_rows(args.out_all, all_rows)
    dump_rows(args.out_top, top_recs)
    print(f"[Stage11 gene_triang] total_genes={len(all_rows)} top_exported={len(top_recs)} ricepilaf={'ON' if use_rp else 'OFF'}")


if __name__ == "__main__":
    main()
