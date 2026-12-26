#!/usr/bin/env python3
"""Stage 12: Backfill Top 3 prioritized genes into Master_QTL_Consensus_with_Genes.tsv & compile run_manifest.json."""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.scripts.stage10.ricepilaf_audit import interval_map, window_qc
from workflow.gapit import collect_audits
from workflow.fast3 import NOTICES, validate_evidence
from workflow.models import VERSION, hub_diagnostics, remmax_audit_summary
from workflow.scripts.stage12.delivery import (
    batch_settings, delivery_counts, prioritized_labels, read_finemapping, read_single_locus, validate_counts,
)
from workflow.tables import gene_labels, source_labels, table


def read_preflight(path, cfg_sha, use_bpea):
    if not path:
        return "Not_Recorded_Before_Run"
    snapshot = json.loads(Path(path).read_text(encoding="utf-8"))
    if snapshot.get("status") != "PASS" or snapshot.get("config_sha256") != cfg_sha:
        raise ValueError("Preflight failed or its configuration differs from this run")
    if use_bpea is not None and snapshot.get("use_bpea") is not use_bpea:
        raise ValueError("Preflight and workflow BPEA modes differ")
    return snapshot


def model_diagnostics(args, models):
    for model, path in (("fast3_qtn", args.fast3_audit), ("blupmrllm", args.blup_audit),
                        ("remmax", args.remmax_audit)):
        if models[model] != bool(path):
            raise ValueError(f"Model switch and fit audit disagree: {model}")
    remmax_info = remmax_audit_summary(args.remmax_audit)
    remmax = remmax_info["variance_fit"]
    pair_count = remmax_info["n_exact_lt_pcut_pairs"]
    blup, notes = "DISABLED", ["DISABLED"]
    if args.blup_audit:
        audit = json.loads(Path(args.blup_audit).read_text())
        blup = audit["variance_fit"]
        if audit["model"] != "blupmrllm" or blup not in ("CONVERGED", "NOT_CONVERGED", "UNVERIFIED"):
            raise ValueError("Invalid BLUPmrMLM fit audit")
    result, mode, pilot, rows = "DISABLED", "DISABLED", [], []
    evidence, n_sig, withheld = "DISABLED", 0, 0
    null_fit = {"decision": "DISABLED"}
    screen = {}
    if args.fast3_audit:
        audit = json.loads(Path(args.fast3_audit).read_text())
        notes = audit["fit_notes"]
        screen = {key: audit[key] for key in ("screen_method", "n_midresult", "n_manht", "n_screen_filtered") if key in audit}
        validate_evidence(audit)
        null_fit = audit.get("null_fit", {"decision": "NATIVE_CONTROL"})
        evidence, n_sig, withheld = audit["evidence"], audit["n_sig"], audit["n_withheld_lod"]
        mode = audit.get("calibration", "original")
        pilot = audit.get("pilot_notes", [])
        rows = audit.get("calibration_rows", [])
        if (mode not in ("original", "full") or (mode == "full") != bool(rows)
                or not isinstance(pilot, list) or set(pilot) - NOTICES.keys()
                or (mode == "original" and pilot)):
            raise ValueError("Invalid Fast3 calibration audit")
        result = audit["result_status"]
        if result not in ("NO_QTN", "TABLE") or (result == "NO_QTN" and audit["n_sig"] != 0):
            raise ValueError("Inconsistent Fast3 result status")
    return {"fast3_null_fit": null_fit, "fast3_screen": screen,
            "fast3_evidence": evidence, "fast3_n_sig": n_sig, "fast3_n_withheld_lod": withheld,
            "fast3_calibration": mode, "fast3_pilot_notes": pilot, "fast3_calibration_rows": rows,
            "fast3_result": result, "remmax_variance_fit": remmax, "remmax_reported_pairs": pair_count,
            "remmax_approx_screened_pairs": remmax_info["n_approx_screened_pairs"],
            "remmax_sig_bonf": remmax_info["n_sig_bonf"],
            "remmax_sig_bh_fdr": remmax_info["n_sig_bh_fdr"],
            "remmax_top_hub_snp": remmax_info["top_hub_snp"],
            "remmax_top_hub_share": remmax_info["top_hub_snp_share"],
            "remmax_hub_warning": remmax_info["hub_inflation_warning"],
            "blup_variance_fit": blup, "fast3_fit_notes": notes}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--windows", required=True)
    p.add_argument("--susie-summary", required=True)
    p.add_argument("--top-genes", required=True)
    p.add_argument("--strat-haps", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--pheno-json", required=True)
    p.add_argument("--remmax-audit", default="")
    p.add_argument("--blink-audit", default="")
    p.add_argument("--mlmm-audit", default="")
    p.add_argument("--fast3-audit", default="")
    p.add_argument("--blup-audit", default="")
    p.add_argument("--lambda-qc", required=True)
    p.add_argument("--ricepilaf-ties", default="")
    p.add_argument("--ricepilaf-qc", default="")
    p.add_argument("--env-json", nargs="?", const="", default="")
    p.add_argument("--trait", required=True)
    p.add_argument("--downstream-tag", required=True)
    p.add_argument("--use-bpea", choices=["true", "false"], required=True)
    p.add_argument("--effective-config-sha256")
    p.add_argument("--out-master", required=True)
    p.add_argument("--out-top", required=True)
    p.add_argument("--out-strat", required=True)
    p.add_argument("--out-manifest", required=True)
    args = p.parse_args()
    cfg, identity = batch_settings(args.config)
    if (args.trait not in identity["batch_traits"] or args.downstream_tag != identity["downstream_tag"]
            or (args.use_bpea == "true") != identity["use_bpea"]
            or (args.effective_config_sha256 and args.effective_config_sha256 != identity["effective_config_sha256"])):
        raise ValueError("Stage 12 inputs do not match this batch configuration")
    if cfg.get("env_versions_file") and args.env_json != cfg["env_versions_file"]:
        raise ValueError("Stage 00 record does not belong to this batch")
    preflight = read_preflight(args.env_json, identity["config_sha256"], identity["use_bpea"])
    fits = model_diagnostics(args, cfg["models"])
    if cfg["models"]["fast3_qtn"] and fits["fast3_calibration"] != cfg["fast3"]["calibration"]:
        raise ValueError("Fast3 calibration differs from the selected mode")
    qc = json.loads(Path(args.qc_json).read_text(encoding="utf-8"))
    fits["gapit"] = collect_audits(cfg, args.trait, qc, {"blink": args.blink_audit, "mlmm": args.mlmm_audit})
    ph = json.loads(Path(args.pheno_json).read_text(encoding="utf-8"))
    if set(ph["phenotype_qc_by_trait"]) != set(identity["batch_traits"]):
        raise ValueError("Stage 02 and delivery traits differ")
    scans = read_single_locus(args.lambda_qc, cfg, qc["n_snps_M"])
    source = source_labels(cfg, args.trait)
    gene_source = gene_labels(source, identity["susie_input"])
    _, genes = table(args.top_genes, ["QTL_ID", "Gene_ID", "Known_Symbol", "Evidence_Dimensions_Met", "Max_PIP"], gene_source)
    hdr, rows = table(args.master_qtl, ["QTL_ID", "Evidence_Tier", "REMMAX_Fit", "N_Pheno", "N_Called_Pheno"], source)
    if fits["fast3_evidence"] != "ELIGIBLE" and any(
            "fast3_qtn" in r.get("CampB_Models", "").split(",") for r in rows):
        raise ValueError("Ineligible Fast3 evidence in consensus")
    validate_counts(qc, ph, args.trait, rows, scans[args.trait])
    counts = delivery_counts(rows, genes)
    observed = ph["phenotype_qc_by_trait"][args.trait]["n_valid"]
    fine = read_finemapping(args.windows, args.susie_summary, args.trait, observed, cfg["finemapping"], rows,
                            source.get("Source_Batch"))
    rp_qc = {}
    if cfg["models"].get("ricepilaf", True):
        if args.ricepilaf_qc:
            _, windows = table(args.windows, ["name", "QTL_ID", "chrom", "start", "end"])
            rp_qc = window_qc(args.ricepilaf_qc, {w["name"]: w["QTL_ID"] for w in windows},
                              interval_map(windows), cfg["ricepilaf"]["top_n"])
        elif cfg.get("pipeline_version") == VERSION:
            raise ValueError("Missing RicePilaf window QC")
        if not args.ricepilaf_ties:
            raise ValueError("Missing --ricepilaf-ties while ricepilaf is enabled")
        _, ties = table(args.ricepilaf_ties, ["name", "QTL_ID", "interval", "rank", "Gene",
                                             "combined_score", "Cutoff", "Selected"])
        if {r["QTL_ID"] for r in ties} - {r["QTL_ID"] for r in rows}:
            raise ValueError("Unmatched RicePilaf boundary tie")
    else:
        if args.ricepilaf_ties or args.ricepilaf_qc:
            raise ValueError("Disabled ricepilaf supplied boundary ties")
        ties = []
    hdr.append("Top_Prioritized_Genes")
    for row, label in zip(rows, prioritized_labels(rows, genes)):
        if row["REMMAX_Fit"] != fits["remmax_variance_fit"]:
            raise ValueError("Stage08 and Stage06 REMMAX fit states disagree")
        row["Top_Prioritized_Genes"] = label
    manifest = {
        **identity, **fits, **counts,
        "trait": args.trait,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "qc_metrics": qc,
        "single_locus_qc": scans[args.trait],
        "finemapping_qc": fine,
        "ricepilaf_boundary_ties": ties,
        "ricepilaf_window_qc": list(rp_qc.values()),
        "phenotype_audit": ph,
        "env_versions": preflight,
    }
    hub_diagnostics(manifest)  # Reject conflicting Stage06 fields before publishing any tables.

    tmp_m = Path(args.out_master + ".tmp")
    tmp_m.parent.mkdir(parents=True, exist_ok=True)
    with tmp_m.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    tmp_m.replace(args.out_master)

    # Atomic copy of Top genes & Stratified haps into Stage 12 delivery directory
    for src, dst in ((args.top_genes, args.out_top), (args.strat_haps, args.out_strat)):
        t = Path(dst + ".tmp")
        t.write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")
        t.replace(dst)

    tmp_mf = Path(args.out_manifest + ".tmp")
    tmp_mf.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp_mf.replace(args.out_manifest)
    print(f"[Stage12 finalize] wrote {args.out_master} and {args.out_manifest}")


if __name__ == "__main__":
    main()
