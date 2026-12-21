"""Shared HD significance threshold and handoff checks for Stage05, 08, 12 and 15."""

import json
from pathlib import Path


def hd_threshold(qc):
    n, alpha = qc["panel_hd_snps"], qc["bonf_alpha"]
    if type(n) is not int or not 0 < n <= qc.get("n_snps_M", n) or not 0 < alpha <= 1:
        raise ValueError("Invalid HD panel count or Bonferroni alpha")
    return alpha / n


def check_audit(path, model, trait, qc, hits=None):
    data = json.loads(Path(path).read_text())
    markers, excluded = data["sig_snps"], data["invariant_snps"]
    if (
        data["model"] != model
        or data["trait"] != trait
        or data["n_panel"] != qc["panel_hd_snps"]
        or data["bonf_hd"] != hd_threshold(qc)
        or not isinstance(excluded, list)
        or not len(excluded) == len(set(excluded)) == data["n_invariant"]
        or data["n_reported"] + data["n_invariant"] != data["n_panel"]
        or not 0 < data["n_valid"] <= data["n_reported"]
        or not 0 <= data["n_sig"] <= data["n_valid"]
        or not isinstance(markers, list)
        or not set(excluded).isdisjoint(markers)
        or len(set(markers)) != len(markers)
        or len(markers) != data["n_sig"]
    ):
        raise ValueError(f"Invalid GAPIT scan audit for {model}/{trait}")
    if model == "mlmm":
        selected, passing = data["selected"], data["passing_p"]
        forward, size = data["max_forward"], data["n_selected"]
        if (
            not isinstance(selected, list)
            or not isinstance(passing, list)
            or len(set(selected)) != size
            or len(selected) != size
            or len(set(passing)) != data["n_passing_p"]
            or len(passing) != data["n_passing_p"]
            or set(markers) != set(selected) & set(passing)
            or len(set(selected) | set(passing)) > data["n_valid"]
            or not 1 <= forward <= 9
            or not 0 <= size <= forward
            or data["best_step"] not in (f"fwd{size}", f"bwd{forward - size}")
            or data["search_limit_reached"] is not (forward == 9)
            or data["optimum_at_limit"] is not (size == 9)
            or not 0 <= data["null_h2"] <= 1
            or data["kinship"] != "Stage03"
            or data["pca_external_cv"] is not True
            or data["n_valid"] != data["n_reported"]
            or not set(excluded).isdisjoint(selected + passing)
            or data["selection"] != "extBIC"
        ):
            raise ValueError("MLMM selection disagrees with formal hits")
    elif data["selection"] != "Kansas":
        raise ValueError("Expected BLINK Kansas")
    if hits is not None:
        observed = [h["SNP"] for h in hits if h["MODEL"] == model]
        if sorted(observed) != sorted(markers):
            raise ValueError(f"Stage05 {model} significant SNPs disagree with its audit")
    return data


def collect_audits(cfg, trait, qc, paths, hits=None):
    result = {}
    for model in ("blink", "mlmm"):
        path = paths[model]
        if bool(path) != cfg["models"][model]:
            raise ValueError(f"Missing or unexpected {model} audit for {trait}")
        if path:
            result[model] = check_audit(path, model, trait, qc, hits)
        elif hits and any(h["MODEL"] == model for h in hits):
            raise ValueError(f"Disabled {model} has reported hits")
    if len(result) == 2 and result["blink"]["invariant_snps"] != result["mlmm"]["invariant_snps"]:
        raise ValueError(f"Different BLINK and MLMM marker sets for {trait}")
    return result


def summary(audits):
    panel = next(iter(audits.values()), {})
    mlmm = audits.get("mlmm", {})
    return dict(
        HD_SNPs=panel.get("n_panel", "NA"),
        HD_Bonferroni=panel.get("bonf_hd", "NA"),
        HD_N_Invariant=panel.get("n_invariant", "NA"),
        HD_N_Tested=panel.get("n_reported", "NA"),
        BLINK_N_Sig=audits.get("blink", {}).get("n_sig", "NA"),
        MLMM_Best_Step=mlmm.get("best_step", "NA"),
        MLMM_Max_Forward=mlmm.get("max_forward", "NA"),
        MLMM_Optimum_At_Limit=mlmm.get("optimum_at_limit", "NA"),
        MLMM_N_Selected=mlmm.get("n_selected", "NA"),
        MLMM_N_Passing_P=mlmm.get("n_passing_p", "NA"),
        MLMM_N_Sig=mlmm.get("n_sig", "NA"),
    )
