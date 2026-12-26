#!/usr/bin/env python3
"""Stage 12: Aggregate Master_QTL_Consensus_with_Genes.tsv and pipeline status across all traits."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.scripts.stage12.delivery import (
    batch_settings, delivery_counts, finemapping_counts, read_finemapping, read_single_locus, validate_counts,
)
from workflow.gapit import summary as gapit_summary
from workflow.models import hub_diagnostics, scan_qc_path
from workflow.tables import gene_labels, source_labels, table
from workflow.scripts.stage12.finalize_master_and_manifest import read_preflight


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--traits-dir", required=True)
    p.add_argument("--config", type=Path)
    p.add_argument("--traits-csv", required=True)
    p.add_argument("--downstream-tag", default="")
    p.add_argument("--out-qtl", required=True)
    p.add_argument("--out-summary", required=True)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")
    return args


def main():
    args = parse_args()
    traits = [t.strip() for t in args.traits_csv.split(",") if t.strip()]
    if not traits or len(set(traits)) != len(traits):
        raise ValueError("Expected a nonempty list of unique traits")
    tdir = Path(args.traits_dir).resolve()
    cfg, identity = batch_settings(args.config or tdir.parent.parent / "config/config.yaml")
    if (traits != identity["batch_traits"] or args.downstream_tag != identity["downstream_tag"]
            or Path(cfg.get("output_dir", tdir.parent)).resolve() != tdir.parent):
        raise ValueError("Stage 12 paths, traits or tag do not match the selected batch")
    preflight = read_preflight(cfg.get("env_versions_file"), identity["config_sha256"], identity["use_bpea"])
    metrics = scan_qc_path(cfg) if "output_dir" in cfg else tdir.parent / "Stage01_GenotypeQC/qc_metrics.json"
    qc = json.loads(metrics.read_text())
    scans = read_single_locus(tdir.parent / "Stage04_SingleLocus_LMM/gwas_lambda_qc.tsv", cfg, qc["n_snps_M"])
    identity.update(qc_metrics=qc, env_versions=preflight)
    if "output_dir" in cfg:
        identity["phenotype_audit"] = json.loads((tdir.parent / "Stage02_Phenotype/phenotype_audit.json").read_text())

    all_qtl_rows = []
    qtl_hdr = None
    summary_rows = []

    def read_trait(tr):
        s12 = tdir / tr / args.downstream_tag / "Stage12_Final_Delivery"
        m_file = s12 / "Master_QTL_Consensus_with_Genes.tsv"
        g_file = s12 / "Top_Candidate_Genes_Per_QTL.tsv"
        r_file = s12 / "Final_Integrated_GWAS_Report.md"
        manifest = json.loads((s12 / "run_manifest.json").read_text(encoding="utf-8"))
        if not r_file.is_file() or r_file.stat().st_size == 0:
            raise ValueError(f"Missing or empty report: {r_file}")
        source = source_labels(cfg, tr)
        fields, master = table(m_file, ["QTL_ID", "N_Pheno", "Regional_Tier", "Model_Lead_r2", "Evidence_Tier",
                                        "N_Hom_Minor_Pheno", "N_Called_Pheno", "F_MISS_Pheno"], source)
        if "Trait" in fields:
            raise ValueError(f"Unexpected pre-merged master: {m_file}")
        gene_source = gene_labels(source, identity["susie_input"])
        _, genes = table(g_file, ["QTL_ID", "Gene_ID"], gene_source)
        validate_counts(qc, manifest["phenotype_audit"], tr, master, scans[tr])
        counts = delivery_counts(master, genes)
        observed = manifest["phenotype_audit"]["phenotype_qc_by_trait"][tr]["n_valid"]
        fine = read_finemapping(s12.parent / "Stage08_Consensus/tier12_windows.tsv",
                                s12.parent / "Stage09_FineMapping_Audit/susie_inf/susie_summary.json",
                                tr, observed, cfg["finemapping"], master, source.get("Source_Batch"))
        expected = dict(identity, trait=tr, single_locus_qc=scans[tr], finemapping_qc=fine, **counts)
        for key, value in expected.items():
            if key not in manifest or manifest[key] != value:
                raise ValueError(f"Stage 12 {key} mismatch: {s12}")
        t1, t2, t3 = counts["qtl_tier_counts"].values()
        header = ["Trait", *fields]
        rows = [{"Trait": tr, **row} for row in master]
        warnings, model_values = [], {}
        for model, record in scans[tr].items():
            flags = []
            if record["Count_Match"] != "PASS":
                flags.append(f"WARN_COUNT(invalid={record['N_Invalid']})")
            if record["Lambda_Gate"] != "PASS":
                flags.append(f"WARN_LAMBDA(lambda={record['Lambda_GC']})")
            if flags:
                warnings.append(f"{model} {','.join(flags)}")
            for key in ("N_SNPs_Tested", "N_Invalid", "Lambda_GC", "Count_Match", "Lambda_Gate"):
                model_values[f"{model}_{key}"] = record[key]

        summary = {
            "Trait": tr,
            "Tier1_QTLs": t1,
            "Tier2_QTLs": t2,
            "Tier3_QTLs": t3,
            "Total_QTLs": t1 + t2 + t3,
            "Unique_LD_Clusters": len({r.get("SameChr_LD_Cluster") for r in master if r.get("SameChr_LD_Cluster") not in (None, "", "NA", "LD_CALC_FAILED")}),
            "Tier12_LD_Clusters": len({r.get("SameChr_LD_Cluster") for r in master if r.get("Evidence_Tier") in ("Tier 1", "Tier 2") and r.get("SameChr_LD_Cluster") not in (None, "", "NA", "LD_CALC_FAILED")}),
            "Top_Candidate_Genes": len(genes),
            "Single_Locus_Warnings": " | ".join(warnings) or "NONE",
            **model_values, **gapit_summary(manifest["gapit"]),
            "SuSiE_Input": manifest["susie_input"],
            "SuSiE_Solver": manifest["susie_solver"],
            "Fast3_Calibration": manifest["fast3_calibration"],
            "Fast3_Screen": manifest.get("fast3_screen", {}).get("screen_method", "NA"),
            "Fast3_Screen_Total": manifest.get("fast3_screen", {}).get("n_midresult", "NA"),
            "Fast3_Screen_Tested": manifest.get("fast3_screen", {}).get("n_manht", "NA"),
            "Fast3_Screen_Filtered": manifest.get("fast3_screen", {}).get("n_screen_filtered", "NA"),
            "Fast3_Pilot_Notes": ",".join(manifest["fast3_pilot_notes"]) or "NONE_REPORTED",
            **finemapping_counts(fine),
            "Fast3_Result": manifest["fast3_result"],
            "Fast3_Evidence": manifest["fast3_evidence"],
            "Fast3_Null": manifest["fast3_null_fit"]["decision"],
            "Fast3_AI_Rounds": manifest["fast3_null_fit"].get("rounds", "NA"),
            "Fast3_AI_Change": manifest["fast3_null_fit"].get("change", "NA"),
            "Fast3_N_Sig": manifest["fast3_n_sig"],
            "Fast3_Withheld_LOD": manifest["fast3_n_withheld_lod"],
            "RicePilaf_Tied_Windows": len({r["name"] for r in manifest["ricepilaf_boundary_ties"]}),
            "REMMAX_Fit": manifest["remmax_variance_fit"],
            "REMMAX_Approx_Pairs": manifest.get("remmax_approx_screened_pairs", "NA") if manifest.get("remmax_approx_screened_pairs") is not None else "NA",
            "REMMAX_Exact_Pairs": manifest.get("remmax_reported_pairs", "NA"),
            "REMMAX_Sig_Bonf": manifest.get("remmax_sig_bonf", "NA") if manifest.get("remmax_sig_bonf") is not None else "NA",
            "REMMAX_Hub_Warn": hub_diagnostics(manifest)["REMMAX_Hub_Warn"],
            "BLUPmrMLM_Fit": manifest["blup_variance_fit"],
            "Fast3_Notes": ",".join(manifest["fast3_fit_notes"]) or "NONE_REPORTED",
            "Report_Exists": "Yes",
            "Delivery_Dir": str(s12),
        }
        return header, rows, summary

    with ThreadPoolExecutor(max_workers=min(args.workers, len(traits))) as pool:
        for header, rows, summary in pool.map(read_trait, traits):
            if qtl_hdr is not None and qtl_hdr != header:
                raise ValueError(f"Inconsistent QTL schema for {summary['Trait']}")
            qtl_hdr = header
            all_qtl_rows.extend(rows)
            summary_rows.append(summary)

    out_q = Path(args.out_qtl)
    out_q.parent.mkdir(parents=True, exist_ok=True)
    tmp_q = Path(str(out_q) + ".tmp")
    with tmp_q.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=qtl_hdr, delimiter="\t")
        w.writeheader()
        w.writerows(all_qtl_rows)
    tmp_q.replace(out_q)

    out_s = Path(args.out_summary)
    tmp_s = Path(str(out_s) + ".tmp")
    with tmp_s.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)
    tmp_s.replace(out_s)

    # Emit Tier x InterChr_LD_Status cross-tabulation for transparent QC auditing
    ld_statuses = ["PASS", "WARN_InterChrLD", "LD_NOT_TESTED", "LD_CALC_FAILED", "LD_PARTIAL_MISSING", "SNP_NOT_FOUND"]
    ct_rows = []
    for tier in ("Tier 1", "Tier 2", "Tier 3"):
        sub = [r for r in all_qtl_rows if r.get("Evidence_Tier") == tier]
        rec = {"Evidence_Tier": tier, "Total": len(sub)}
        for st in ld_statuses:
            rec[st] = sum(1 for r in sub if r.get("InterChr_LD_Status") == st)
        rec["Other"] = len(sub) - sum(rec[st] for st in ld_statuses)
        ct_rows.append(rec)
    ct_path = out_q.parent / (out_q.stem.replace("Master_QTL_Summary", "Tier_x_LD_CrossTab") + ".tsv")
    if ct_path == out_q:
        ct_path = out_q.with_suffix(".tier_ld.tsv")
    tmp_ct = Path(str(ct_path) + ".tmp")
    with tmp_ct.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Evidence_Tier", "Total"] + ld_statuses + ["Other"], delimiter="\t")
        w.writeheader()
        w.writerows(ct_rows)
    tmp_ct.replace(ct_path)

    print(f"[Stage12 all traits] traits={len(traits)} total_qtls={len(all_qtl_rows)} tier_x_ld={ct_path}")


if __name__ == "__main__":
    main()
