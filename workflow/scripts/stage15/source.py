"""Read the declared source in place. Never import scripts from a previous checkout."""
import hashlib
import json
from pathlib import Path

import yaml

from workflow.gapit import collect_audits, summary as gapit_summary
from workflow.models import VERSION, REVIEW_SOURCES, V46_SOURCES, V48_SOURCES, V49_SOURCES, scan_qc_path, analysis_tag, validate_models
from workflow.scripts.stage02.align_curated_phenotypes import validate_traits
from workflow.scripts.stage12.finalize_master_and_manifest import read_preflight
from workflow.scripts.stage12.delivery import (
    manifest_identity, read_single_locus, validate_counts, delivery_counts, read_finemapping,
    finemapping_counts, prioritized_labels,
)
from workflow.scripts.stage13.candidate_review import FIELDS, LEGACY_FIELDS, COVERAGE, read_batch, summarize
from workflow.scripts.stage13.combine import verify_table
from workflow.fast3 import validate_evidence
from workflow.scripts.stage14.audit_robustness import AUDIT_COLUMNS
from workflow.scripts.stage08.sensitivity import read_sensitivity
from workflow.tables import table, source_labels, gene_labels


def configuration(run):
    file = run/"config/config.yaml"
    cfg = yaml.safe_load(file.read_bytes())
    if not isinstance(cfg, dict) or cfg.get("pipeline_version") not in ("4.4.0", "4.5.0", *V46_SOURCES):
        raise ValueError("Unsupported source version. Provide a complete 4.4.0, 4.5.0, 4.6.0, 4.6.0-rc.2, 4.7.0 or current batch.")
    if (run.parent.name != "runs" or cfg["project_dir"] != str(run.parent.parent)
            or cfg["output_dir"] != str(run/"output") or file.is_symlink()):
        raise ValueError("Source paths disagree with the original batch")
    env = run/"Stage00/env_versions.json"
    if not env.is_file() or env.is_symlink() or cfg.get("env_versions_file") != str(env):
        raise ValueError(f"Missing or foreign Stage00 record: {env}")
    digest = hashlib.sha256(file.read_bytes()).hexdigest()
    preflight = read_preflight(env, digest, cfg["models"]["bpea"])
    names = cfg["traits"]["gwas_traits"]
    validate_traits(names)
    if not names or len(set(names)) != len(names):
        raise ValueError("Missing or duplicate source traits")
    validate_models(cfg)
    return cfg, digest, preflight


def phenotype_values(phe, samples, observed):
    import numpy as np
    import pandas as pd

    _, rows = table(phe/"traits.clean.tsv", ["Taxa", *observed])
    if [r["Taxa"] for r in rows] != samples:
        raise ValueError("Stage02 and FAM differ in sample order")
    values = {}
    for t, stats in observed.items():
        lines = (phe/f"traits_by_name/trait.{t}.txt").read_text().splitlines()
        if lines != [r["Taxa"] + "\t" + r[t] for r in rows]:
            raise ValueError(f"Stage02 split phenotype differs from the matrix: {t}")
        data = [float(r[t]) for r in rows if r[t] != "NA"]
        if not np.isfinite(data).all() or len(data) != stats["n_valid"]:
            raise ValueError(f"Unexpected values or sample count: {t}")
        values[t] = [float(r[t]) if r[t] != "NA" else np.nan for r in rows]
    return pd.DataFrame(values, index=pd.Index(samples, name="Taxa"))


def verify_gene_labels(delivered, genes):
    for qtl, expected in zip(delivered, prioritized_labels(delivered, genes)):
        if qtl["Top_Prioritized_Genes"] != expected:
            raise ValueError(f"Stage12 prioritized genes disagree for {qtl['QTL_ID']}")


def read_audit(path):
    fields, rows = table(path, AUDIT_COLUMNS)
    if fields != AUDIT_COLUMNS:
        raise ValueError("Unexpected Stage14 columns")
    return fields, rows


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def fast3_summary(manifest):
    result = manifest["fast3_result"]
    mode = manifest.get("fast3_calibration", "original" if result != "DISABLED" else result)
    fallback = "DISABLED" if result == "DISABLED" else "NOT_RECORDED"
    null = manifest.get("fast3_null_fit", {"decision": fallback})
    return dict(Fast3=result, Fast3_Calibration=mode,
                Fast3_Null=null["decision"], Fast3_AI_Rounds=null.get("rounds", "NA"),
                Fast3_AI_Change=null.get("change", "NA"), Fast3_AI_Status=null.get("status", "NA"),
                Fast3_Evidence=manifest.get("fast3_evidence", fallback),
                Fast3_Screen=manifest.get("fast3_screen", {}).get("screen_method", "NA"),
                Fast3_Screen_Total=manifest.get("fast3_screen", {}).get("n_midresult", "NA"),
                Fast3_Screen_Tested=manifest.get("fast3_screen", {}).get("n_manht", "NA"),
                Fast3_Screen_Filtered=manifest.get("fast3_screen", {}).get("n_screen_filtered", "NA"),
                Fast3_N_Sig=manifest.get("fast3_n_sig", "NA"),
                Fast3_Withheld_LOD=manifest.get("fast3_n_withheld_lod", "NA"),
                Fast3_Notes=",".join(manifest["fast3_fit_notes"]) or "NONE_REPORTED",
                Fast3_Pilot_Notes=",".join(manifest.get("fast3_pilot_notes", [])) or "NONE_REPORTED")


class Batch:
    """Small validated tables and locations. Large scans are read only inside workers."""

    def __init__(self, run, cfg, digest, preflight, workers):
        from workflow.scripts.downstream.supplement import verify_sensitivity
        self.run = run
        self.preflight = preflight
        self.summaries = {}
        self.fast3_regions = {}
        self.cfg = cfg
        self.out = run/"output"
        self.tag = analysis_tag(cfg)
        self.panel = Path(cfg.get("panel_dir", self.out))
        self.prefix = self.panel/"Stage01_GenotypeQC"/(cfg["prefix"] + ".final_clean")
        self.qc = read_json(scan_qc_path(cfg))
        self.phe = self.out/"Stage02_Phenotype"
        self.audit = read_json(self.phe/"phenotype_audit.json")
        self.scans = read_single_locus(self.out/"Stage04_SingleLocus_LMM/gwas_lambda_qc.tsv",
                                       cfg, self.qc["n_snps_M"])
        self.identity = manifest_identity(cfg, run/"config/config.yaml", digest)
        self.names = self.identity["batch_traits"]
        self.mode = self.identity["susie_input"]
        observed = self.audit["phenotype_qc_by_trait"]
        if set(self.names) != set(observed):
            raise ValueError("Stage02 trait set differs from source batch")
        fam = [r.split() for r in Path(str(self.prefix)+".fam").read_text().splitlines()]
        self.samples = [r[1] for r in fam]
        if len(set(self.samples)) != len(fam) or len(fam) != self.qc["n_samples"]:
            raise ValueError("Inconsistent FAM identifiers or sample count")
        self.values = phenotype_values(self.phe, self.samples, observed)
        self.groups = self.subpopulations()
        self.master_fields, self.master = table(
            self.out/f"AllTraits_Master_QTL_Summary.{self.tag}.tsv", ["Trait", "QTL_ID"])
        expected = [r for t in self.names for r in self.verify_trait(t, preflight)]
        if self.master != expected:
            raise ValueError("Batch master table differs from the individual deliveries")

        candidates = self.out/"Stage13_Candidates"
        groups = read_batch(self.out/"traits", self.tag, self.names, run.name, workers, self.mode)
        self.candidates, self.coverage = summarize(groups, cfg.get("candidate_plan"),
                                                    self.identity["study_wide_n_traits"], self.mode)
        cand_fields = FIELDS if cfg["pipeline_version"] in V49_SOURCES else LEGACY_FIELDS
        verify_table(candidates/"Candidates.tsv", cand_fields, self.candidates)
        verify_table(candidates/"Trait_Coverage.tsv", COVERAGE, self.coverage)
        self.audit_fields, self.robust = read_audit(self.out/f"AllTraits_Tier_Robustness.{self.tag}.tsv")
        verify_sensitivity(self.out, self.tag, self.robust, workers)
        self.reviews = None
        if cfg["pipeline_version"] in REVIEW_SOURCES:
            from .reviews import read_reviews
            self.reviews = read_reviews(self)

    def subpopulations(self):
        _, rows = table(self.panel/"Stage03_StructureLD/admixture/sample_subpop.tsv", ["Sample", "Subpop"])
        result = {r["Sample"]: r["Subpop"] for r in rows}
        if len(result) != len(rows) or set(result) != set(self.samples) or not all(result.values()):
            raise ValueError("Sample groups differ from FAM")
        return result

    def base(self, t):
        return self.out/"traits"/t/self.tag

    def stem(self, t, model):
        return self.out/"Stage04_SingleLocus_LMM/std"/f"{model}.{t}"

    def verify_trait(self, t, preflight):
        base = self.base(t)
        consensus = base/"Stage08_Consensus"
        final = base/"Stage12_Final_Delivery"
        manifest = read_json(final/"run_manifest.json")
        source = source_labels(self.cfg, t)
        fields, qtls = table(consensus/"Master_QTL_Consensus.tsv", ["QTL_ID", "Evidence_Tier"], source)
        _, delivered = table(final/"Master_QTL_Consensus_with_Genes.tsv", [*fields, "Top_Prioritized_Genes"], source)
        if [{k: r[k] for k in fields} for r in delivered] != qtls:
            raise ValueError(f"Stage08 and Stage12 regions differ for {t}")
        gene_file = "Top_Candidate_Genes_Per_QTL.tsv"
        _, genes = table(final/gene_file, ["QTL_ID", "Gene_ID", "Known_Symbol",
                         "Evidence_Dimensions_Met", "Max_PIP"], gene_labels(source, self.mode))
        verify_gene_labels(delivered, genes)
        if (final/gene_file).read_bytes() != (base/"Stage11_Gene_Haplotype_Valid"/gene_file).read_bytes():
            raise ValueError(f"Stage11 and Stage12 candidates differ for {t}")
        validate_counts(self.qc, self.audit, t, qtls, self.scans[t])
        fine = read_finemapping(consensus/"tier12_windows.tsv",
                                base/"Stage09_FineMapping_Audit/susie_inf/susie_summary.json",
                                t, self.values[t].count(), self.cfg["finemapping"], qtls, self.run.name)
        required = dict(self.identity, **delivery_counts(qtls, genes), trait=t, qc_metrics=self.qc,
                        env_versions=preflight, phenotype_audit=self.audit,
                        single_locus_qc=self.scans[t], finemapping_qc=fine)
        if self.cfg["pipeline_version"] in V48_SOURCES:
            root = base.parent / "Stage05_MultiLocus_GWAS"
            audits = {m: root / m / f"{m}_audit.json" if self.cfg["models"][m] else None
                      for m in ("blink","mlmm")}
            required["gapit"] = collect_audits(self.cfg, t, self.qc, audits)
        for key, value in required.items():
            if key not in manifest or manifest[key] != value:
                raise ValueError(f"Stage12 source mismatch for {t}: {key}")
        if self.cfg["models"]["fast3_qtn"]:
            fit = read_json(base.parent/"Stage05_MultiLocus_GWAS/fast3_qtn/fast3_qtn_audit.json")
            if self.cfg["pipeline_version"] in V46_SOURCES:
                validate_evidence(fit)
                if any(fit[k] != manifest.get("fast3_" + k) for k in ("evidence", "n_sig", "n_withheld_lod", "null_fit")):
                    raise ValueError(f"Fast3 admission counts differ for {t}")
            if (fit["fit_notes"] != manifest["fast3_fit_notes"] or fit["result_status"] != manifest["fast3_result"]
                    or fit.get("calibration", "original") != self.cfg["fast3"].get("calibration", "original")
                    or fit.get("calibration", "original") != manifest.get("fast3_calibration", "original")
                    or fit.get("pilot_notes", []) != manifest.get("fast3_pilot_notes", [])
                    or fit.get("calibration_rows", []) != manifest.get("fast3_calibration_rows", [])):
                raise ValueError(f"Fast3 fit and delivery disagree for {t}")
        changes = dict(Fast3_Lost="NA", Fast3_Changed="NA", Fast3_Tier12_Affected="NA")
        if self.cfg["pipeline_version"] in V46_SOURCES:
            self.fast3_regions[t], changes = read_sensitivity(consensus/"Fast3_Sensitivity.tsv", t, qtls)
        self.summaries[t] = dict(finemapping_counts(fine), **changes, **required["qtl_tier_counts"],
                                 N_Candidates=len(genes), **fast3_summary(manifest),
                                 SuSiE_Solver=manifest.get("susie_solver", "original"),
                                 SuSiE_Boundary_Ties=sum(len(w.get("boundary_ties", [])) for w in fine),
                                 REMMAX=manifest["remmax_variance_fit"],
                                 REMMAX_Hub_Warn="Yes" if manifest.get("remmax_hub_warning") else "No",
                                 REMMAX_Top_Hub=manifest.get("remmax_top_hub_snp") or "-",
                                 REMMAX_Top_Hub_Share=manifest.get("remmax_top_hub_share", 0.0),
                                 BLUP=manifest["blup_variance_fit"],
                                 RicePilaf_Ties=(len(manifest.get("ricepilaf_boundary_ties", [])) if self.cfg["models"].get("ricepilaf", True) else "DISABLED"))
        if "gapit" in required:
            self.summaries[t].update(gapit_summary(required["gapit"]))
        return [dict(Trait=t, **r) for r in delivered]
