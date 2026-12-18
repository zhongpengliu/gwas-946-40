#!/usr/bin/env python3
"""Stage 12: Backfill Top 3 prioritized genes into Master_QTL_Consensus_with_Genes.tsv & compile run_manifest.json."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import yaml


sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.fast3 import NOTICES, usable
from workflow.models import validate_models, remmax_fit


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
    remmax, pair_count = remmax_fit(args.remmax_audit)
    blup, notes = "DISABLED", ["DISABLED"]
    if args.blup_audit:
        audit = json.loads(Path(args.blup_audit).read_text())
        blup = audit["variance_fit"]
        if audit["model"] != "blupmrllm" or blup not in ("CONVERGED", "NOT_CONVERGED", "UNVERIFIED"):
            raise ValueError("Invalid BLUPmrMLM fit audit")
    if args.fast3_audit:
        audit = json.loads(Path(args.fast3_audit).read_text())
        notes = audit["fit_notes"]
        if audit["model"] != "fast3_qtn" or not isinstance(notes, list) or set(notes) - NOTICES.keys():
            raise ValueError("Invalid Fast3 fit audit")
        if not usable(notes) and audit.get("n_sig") != 0:
            raise ValueError("Fast3 diagnostic-only fit cannot contribute hits")
    return {"remmax_variance_fit": remmax, "remmax_reported_pairs": pair_count,
            "blup_variance_fit": blup, "fast3_fit_notes": notes}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--top-genes", required=True)
    p.add_argument("--strat-haps", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--pheno-json", required=True)
    p.add_argument("--remmax-audit", default="")
    p.add_argument("--fast3-audit", default="")
    p.add_argument("--blup-audit", default="")
    p.add_argument("--lambda-qc", required=True)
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
    cfg_sha = hashlib.sha256(Path(args.config).read_bytes()).hexdigest()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    validate_models(cfg)
    use_bpea = args.use_bpea == "true"
    effective_sha = args.effective_config_sha256
    if effective_sha is None:
        # Standalone invocation with the base YAML and explicit mode/tag.
        cfg.update(downstream_tag=args.downstream_tag, use_bpea=use_bpea)
        cfg.pop("env_versions_file", None)
        effective_sha = hashlib.sha256(json.dumps(cfg, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if not re.fullmatch(r"[0-9a-f]{64}", effective_sha):
        raise ValueError("Malformed effective configuration SHA256")
    preflight = read_preflight(args.env_json, cfg_sha, use_bpea)
    fits = model_diagnostics(args, cfg["models"])

    by_qtl = defaultdict(list)
    if Path(args.top_genes).is_file():
        with open(args.top_genes, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sym = f" ({r['Known_Symbol']})" if r["Known_Symbol"] != "-" else ""
                by_qtl[r["QTL_ID"]].append(f"{r['Gene_ID']}{sym} [{r['Evidence_Dimensions_Met']}*/PIP={r['Max_PIP']}]")

    rows = []
    hdr = []
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        hdr = list(rd.fieldnames or []) + ["Top_Prioritized_Genes"]
        for r in rd:
            if r["REMMAX_Fit"] != fits["remmax_variance_fit"]:
                raise ValueError("Stage08 and Stage06 REMMAX fit states disagree")
            r["Top_Prioritized_Genes"] = "; ".join(by_qtl.get(r["QTL_ID"], [])) or (
                "Tier3_NotFinemapped" if r["Evidence_Tier"] == "Tier 3" else "No_Prioritized_Gene"
            )
            rows.append(r)

    manifest = {
        **fits,
        "pipeline_version": "4.3.0",
        "magma_mode": cfg["magma"]["mode"],
        "gemma_mode": cfg["gemma"]["mode"],
        "magma_source_model": cfg["magma"]["source_model"],
        "random_seed": cfg["random_seed"],
        "susie_coverage": cfg["finemapping"]["coverage"],
        "enabled_models": sorted(name for name, enabled in dict(cfg["models"], bpea=use_bpea).items()
                                 if enabled),
        "susie_source_model": cfg["finemapping"]["susie_source_model"],
        "study_wide_n_traits": cfg["consensus"].get("study_wide_n_traits", len(cfg["traits"]["gwas_traits"])),
        "study_wide_primary_model": cfg["consensus"]["study_wide_primary_model"],
        "tier1_min_lead_r2": cfg["consensus"]["tier1_min_lead_r2"],
        "trait": args.trait,
        "downstream_tag": args.downstream_tag,
        "use_bpea": use_bpea,
        "effective_config_sha256": effective_sha,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "config_path": str(Path(args.config).resolve()),
        "config_sha256": cfg_sha,
        "qc_metrics": json.loads(Path(args.qc_json).read_text(encoding="utf-8")),
        "phenotype_audit": json.loads(Path(args.pheno_json).read_text(encoding="utf-8")),
        "env_versions": preflight,
        "qtl_tier_counts": {t: sum(1 for r in rows if r.get("Evidence_Tier") == t) for t in ("Tier 1", "Tier 2", "Tier 3")},
    }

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
