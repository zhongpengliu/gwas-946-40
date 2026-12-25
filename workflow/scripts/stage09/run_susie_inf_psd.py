#!/usr/bin/env python3
"""Stage 09: SuSiE-inf with strictly PSD Gram LD, uniform prior, bounded MLE, and explicit allele-sign verification."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from functools import partial
from io import StringIO
from bisect import bisect_left, bisect_right
from collections import Counter
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import shutil
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.models import Z_LD_LIMIT
from workflow.scripts.stage09.matched_ld import load_model
from workflow.scripts.stage09.variance_profile import MAX_SWEEPS, fit_profile, boundary_ties, stable_sets


PIP_HEADER = "SNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\tEffect_Allele\tOther_Allele\tz_input\tSuSiE_Input\tPIP_Full\n"
CS_HEADER = "cs_id\tSNP\tCHR\tPOS\tPIP\tz\tconverged\tEffect_Allele\tOther_Allele\tz_input\tSuSiE_Input\tPIP_Full\n"


def phenotype_panel(fam_path, trait_path, expected_n):
    """Stage 02 emits one IID/value pair per FAM sample, including missing phenotypes."""
    with open(fam_path, encoding="utf-8") as fh:
        samples = [tuple(line.split()[:2]) for line in fh if line.strip()]
    if len(samples) != expected_n or len({iid for _, iid in samples}) != len(samples):
        raise ValueError("QC sample count mismatch or duplicate IID in FAM")
    observed = {}
    with open(trait_path, encoding="utf-8") as fh:
        for line in fh:
            iid, val = line.split()
            if iid in observed:
                raise ValueError(f"Duplicate phenotype IID {iid}")
            missing = val.upper() in {"NA", "NAN", ".", "NULL"}
            observed[iid] = np.nan if missing else float(val)
            if not missing and not np.isfinite(observed[iid]):
                raise ValueError(f"Non-finite phenotype for {iid}")
    if observed.keys() != {iid for _, iid in samples}:
        raise ValueError("Phenotype and FAM IID sets differ")
    values = np.array([observed[iid] for _, iid in samples])
    panel = [sample for sample, val in zip(samples, values) if np.isfinite(val)]
    if len(panel) < 15:
        raise ValueError("Below panel threshold for SuSiE (15 nonmissing phenotypes)")
    return panel, values


def window_variants(bim_path, windows):
    """Keep only candidate loci to avoid a second genome-wide dictionary."""
    bounds = {}
    for w in windows:
        starts, ends = bounds.setdefault(int(w["chrom"]), ([], []))
        starts.append(int(w["start"]))
        ends.append(int(w["end"]))
    for starts, ends in bounds.values():
        starts.sort()
        ends.sort()
    variants = {}
    with open(bim_path, encoding="utf-8") as fh:
        for line in fh:
            chrom, sid, _, pos, a1, a2 = line.split()
            chrom = int(chrom.lower().removeprefix("chr"))
            if chrom not in bounds:
                continue
            starts, ends = bounds[chrom]
            bp = int(pos)
            # Number of closed intervals covering this coordinate.
            if bisect_right(starts, bp) > bisect_left(ends, bp):
                if sid in variants:
                    raise ValueError(f"Duplicate BIM SNP in target intervals: {sid}")
                variants[sid] = (str(chrom), pos, a1.upper(), a2.upper())
    return variants


def index_gwas(path, variants, *, matched=False):
    """Match exact same-build coordinates and allele pairs, with no strand inference."""
    stats = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sid = row["SNP"]
            if sid not in variants:
                continue
            if matched and row.get("MODEL") != "gemma_lmm":
                raise ValueError("Matched fine mapping requires gemma_lmm markers")
            if sid in stats:
                raise ValueError(f"Duplicate GWAS SNP in target intervals: {sid}")
            chrom, pos, ref1, ref2 = variants[sid]
            a1, a2 = row["A1"].upper(), row["A2"].upper()
            if (row["CHR"], row["BP"]) != (chrom, pos):
                stats[sid] = "coordinate_mismatch"
            elif (a1 == a2 or not {a1, a2} <= {"A", "T", "C", "G"}
                  or {a1, a2} != {ref1, ref2}):
                stats[sid] = "allele_mismatch"
            else:
                try:
                    beta, se = float(row["BETA"]), float(row["SE"])
                    if se > 0 and np.isfinite(se) and np.isfinite(beta / se):
                        stats[sid] = (chrom, pos, a1, a2, beta, se)
                        continue
                except (TypeError, ValueError):
                    pass
                stats[sid] = "invalid_stat"
    return stats


def aligned_genotypes(raw_path, panel, gwas):
    """Orient both BETA and z to the dosage allele of each PLINK column."""
    with raw_path.open(encoding="utf-8") as fh:
        headers = fh.readline().split()[6:]
        ids, rows = [], []
        for line in fh:
            fields = line.split()
            ids.append(tuple(fields[:2]))
            rows.append([np.nan if val == "NA" else float(val) for val in fields[6:]])
    if len(ids) != len(panel) or set(ids) != set(panel):
        raise ValueError("PLINK and phenotype sample sets differ")
    # The phenotype, covariates and kinship matrix follow FAM order, even if PLINK reorders rows.
    by_sample = dict(zip(ids, rows))
    G = np.asarray([by_sample[pair] for pair in panel], dtype=float)
    if G.shape != (len(panel), len(headers)) or not np.isin(G[~np.isnan(G)], [0, 1, 2]).all():
        raise ValueError("Invalid PLINK dosage matrix")
    matched, snps, excluded = [], [], Counter()
    seen = set()
    for j, col in enumerate(headers):
        sid, counted = col.rsplit("_", 1)
        counted = counted.upper()
        if sid in seen:
            raise ValueError(f"Duplicate PLINK dosage column: {sid}")
        seen.add(sid)
        gm = gwas.get(sid, "missing_stat")
        if isinstance(gm, str):
            excluded[gm] += 1
            continue
        chrom, pos, a1, a2, beta, se = gm
        if counted not in (a1, a2):
            excluded["counted_allele_mismatch"] += 1
            continue
        flipped = counted == a2
        if flipped:
            a1, a2, beta = a2, a1, -beta
        matched.append(j)
        snps.append((sid, {"CHR": chrom, "BP": pos, "A1": a1, "A2": a2,
                           "BETA": beta, "SE": se, "flipped": flipped}))
    X = G[:, matched]
    # Use mean imputation, dropping wholly missing and invariant columns.
    n = np.sum(~np.isnan(X), axis=0)
    X -= np.nansum(X, axis=0) / np.maximum(n, 1)
    X[np.isnan(X)] = 0
    std = np.sqrt(np.mean(X ** 2, axis=0))
    valid = std > 1e-8
    excluded["invariant_or_missing"] = int((~valid).sum())
    snps = [s for s, ok in zip(snps, valid) if ok]
    audit = {"n_plink_snps": len(headers), "excluded_snps": dict(excluded),
             "n_flipped_alleles": sum(g["flipped"] for _, g in snps)}
    z = np.asarray([g["BETA"] / g["SE"] for _, g in snps])
    return X[:, valid] / std[valid], z, snps, audit


def z_ld_ratio(x, z, meansq):
    """Check z against the same standardized dosages that produce LD. Never change the fit.

    If z = X' y / sqrt(n) and y' y = n * meansq, the ratio cannot exceed one.
    Solve on the smaller dimension. The ridge residual form avoids cancellation for p > n.
    """
    n, p = x.shape
    ridge = .01 * n
    gram = x.T @ x if p <= n else x @ x.T
    np.fill_diagonal(gram, gram.diagonal() + ridge)
    if p <= n:
        value = z @ np.linalg.solve(gram, z)
    else:
        b = np.linalg.solve(gram, x @ z)
        residual = z - x.T @ b
        value = b @ b + residual @ residual / ridge
    ratio = float(value / meansq)
    if not np.isfinite(ratio) or ratio < 0:
        raise ValueError("Invalid z and LD diagnostic")
    return ratio


def explicit_convergence(fit):
    flag = fit.get("converged")
    # Accept 1 from libraries using an integer flag, never truthy strings or NaN.
    return isinstance(flag, (bool, np.bool_, int, np.integer)) and int(flag) == 1


def fit_susie(solver, z, ld, n, args, window):
    """The installed solver prints failed parameter updates separately from PIP convergence."""
    output = StringIO()
    try:
        # Each window runs in its own process, or serially.
        with redirect_stdout(output):
            if getattr(args, "solver", "original") == "profile":
                limit = MAX_SWEEPS
                fit = fit_profile(solver, z, ld, n, int(args.L), float(args.meansq), limit)
            else:
                for limit in (100, 300):
                    fit = solver(z, float(args.meansq), n, int(args.L), LD=ld, pi0=None,
                                 est_ssq=True, est_sigmasq=True, est_tausq=True, method=args.method,
                                 maxiter=limit, PIP_tol=1e-3, verbose=False)
                    if explicit_convergence(fit):
                        break
    finally:
        messages = output.getvalue().splitlines()
        for line in messages:
            print(f"[Stage09 {window}] {line}", flush=True)
    warnings = [line for line in messages if line.strip().startswith("WARNING:")]
    if warnings and getattr(args, "solver", "original") == "profile":
        fit["converged"] = False
    return fit, limit, warnings


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def index_windows(windows, variants):
    """Send each process only the selected markers. Overlapping windows keep their own data."""
    positions = {}
    for sid, (chrom, pos, _, _) in variants.items():
        positions.setdefault(chrom, []).append((int(pos), sid))
    for entries in positions.values():
        entries.sort()
    markers = {}
    for w in windows:
        name = w["name"]
        if not name or name in (".", "..") or Path(name).name != name or name in markers:
            raise ValueError("Duplicate or invalid window name")
        entries = positions.get(str(int(w["chrom"])), [])
        lo = bisect_left(entries, (int(w["start"]),))
        hi = bisect_left(entries, (int(w["end"]) + 1,))
        markers[name] = [sid for _, sid in entries[lo:hi]]
    return markers


def window_workers(markers, n_samples, requested):
    """Budget the largest simultaneous dense LD matrices, without thinning any window."""
    remaining = 8 * 1024**3  # Approximate 8 GiB working budget for arrays and solver copies.
    workers = 0
    for m in sorted(map(len, markers.values()), reverse=True):
        remaining -= 8 * (10 * m**2 + 6 * n_samples * m)
        if remaining < 0 or workers == requested:
            break
        workers += 1
    return max(1, workers)


def fit_window(w, gwas_idx, *, args, global_fp_parts, non_miss_iids, model=None):
    import susieinf as si

    if (model is not None) != (args.input_mode == "matched"):
        raise ValueError("SuSiE input mode and null model disagree")
    n_samples = len(non_miss_iids)
    sample_hash = global_fp_parts["sample_hash"]
    wname, qid, ch, st, en = w["name"], w["QTL_ID"], int(w["chrom"]), int(w["start"]), int(w["end"])
    wout = Path(args.out_dir) / "by_window" / wname
    wout.mkdir(parents=True, exist_ok=True)
    meta_p = wout / "run_meta.json"
    w_pip_p = wout / "snp_pip.tsv"
    w_cs_p = wout / "credible_sets.tsv"

    win_fp_payload = dict(global_fp_parts, window=wname, qtl_id=qid, chrom=ch, start=st, end=en)
    expected_fp = hashlib.sha256(json.dumps(win_fp_payload, sort_keys=True).encode("utf-8")).hexdigest()[:24]

    # Resume cache ONLY when input/parameter fingerprint matches AND previous run cleanly converged (status == "OK")
    if meta_p.is_file() and w_pip_p.is_file() and w_cs_p.is_file():
        try:
            cached_meta = json.loads(meta_p.read_text(encoding="utf-8"))
        except Exception:
            cached_meta = {}
        if (
            isinstance(cached_meta, dict)
            and cached_meta.get("cache_fingerprint") == expected_fp
            and cached_meta.get("status") == "OK"
            and cached_meta.get("input_mode") == args.input_mode
            and cached_meta.get("phenotype_file") == Path(args.trait_file).name
            and "z_ld_ratio" in cached_meta
            and isinstance(cached_meta.get("solver_warnings"), list)
            and cached_meta.get("converged") is True
            and cached_meta.get("pip_sha256") == digest(w_pip_p)
            and cached_meta.get("cs_sha256") == digest(w_cs_p)
        ):
            return cached_meta

    tmpd = Path(tempfile.mkdtemp(prefix="susie_w_"))
    try:
        bpref = tmpd / "reg"
        plink_cmd = [
            args.plink, "--bfile", args.bfile, "--chr", str(ch), "--from-bp", str(st), "--to-bp", str(en),
            "--maf", str(args.min_maf), "--threads", "1", "--recode", "A", "--keep-allele-order", "--allow-no-sex", "--out", str(bpref),
        ]
        keep_f = tmpd / "keep_nonmiss.txt"
        keep_f.write_text("".join(f"{fid}\t{iid}\n" for fid, iid in non_miss_iids), encoding="utf-8")
        plink_cmd.extend(["--keep", str(keep_f)])
        result = subprocess.run(plink_cmd, capture_output=True, text=True)
        raw_path = bpref.with_suffix(".raw")
        base = {"window": wname, "QTL_ID": qid, "chrom": ch, "start_bp": st, "end_bp": en,
                "input_mode": args.input_mode,
                "solver": getattr(args, "solver", "original"),
                "source_batch": global_fp_parts.get("source_batch"),
                "phenotype_file": Path(args.trait_file).name,
                "n_samples": n_samples, "sample_hash": sample_hash, "cache_fingerprint": expected_fp}
        if model is not None:
            base.update(null_vg_over_ve=model.ratio, n_covariates=model.q.shape[1])
        if result.returncode or not raw_path.is_file():
            details = result.stdout + result.stderr
            if "No variants" not in details and "No remaining variants" not in details:
                raise RuntimeError(f"PLINK failed for {wname}: {details[-1000:]}")
            meta_list, audit = [], {}
            status = "EMPTY_REGION"
        else:
            X, wald, meta_list, audit = aligned_genotypes(raw_path, non_miss_iids, gwas_idx)
            z = wald
            if model is not None and meta_list:
                X, z, keep = model.scores(X)
                wald = wald[keep]
                meta_list = [entry for entry, valid in zip(meta_list, keep) if valid]
                audit["excluded_snps"]["collinear_with_covariates"] = int((~keep).sum())
            status = "TOO_FEW_SNPS"
        audit_cs_p = wout / "credible_sets_unconverged_audit.tsv"
        if audit_cs_p.exists():
            audit_cs_p.unlink()
        if len(meta_list) < 2:
            meta = dict(base, **audit, n_snps=len(meta_list), n_credible_sets=0,
                        converged=False, max_pip=None, status=status)
            w_pip_p.write_text(PIP_HEADER, encoding="utf-8")
            w_cs_p.write_text(CS_HEADER, encoding="utf-8")
            meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
            return meta

        base["z_ld_ratio"] = z_ld_ratio(X, z, args.meansq)
        if model is not None and base["z_ld_ratio"] > Z_LD_LIMIT:
            raise ValueError(f"Incompatible matched score and LD in {wname}")
        LD = (X.T @ X) / float(X.shape[0])
        LD = 0.5 * (LD + LD.T)
        np.fill_diagonal(LD, 1.0)

        fit, used_maxiter, warnings = fit_susie(si.susie, z, LD, n_samples, args, wname)
        converged = explicit_convergence(fit)

        pip_mat = np.asarray(fit["PIP"], dtype=np.float64)
        if (pip_mat.ndim != 2 or pip_mat.shape[0] != len(z) or not pip_mat.shape[1]
                or not np.isfinite(pip_mat).all() or np.any((pip_mat < 0) | (pip_mat > 1))):
            raise ValueError(f"Invalid PIP matrix for {wname}")
        pip = 1.0 - np.prod(1.0 - pip_mat, axis=1)
        cs_list = si.cred(pip_mat, coverage=args.coverage, purity=args.purity, LD=LD, dedup=True)

        names = [sid for sid, _ in meta_list]
        raw_ties = boundary_ties(pip_mat, cs_list, names, args.coverage)
        if base["solver"] == "profile":
            keys = [(int(gm["BP"]), sid) for sid, gm in meta_list]
            cs_list = stable_sets(pip_mat, cs_list, X, keys, args.coverage)
        conv_str = "Yes" if converged else "No"
        cs_of = [""] * len(pip)
        win_cs = []
        for c_idx, cs_snps in enumerate(cs_list, 1):
            for j in cs_snps:
                if not 0 <= j < len(pip):
                    raise ValueError(f"Invalid credible-set index for {wname}: {j}")
                cs_of[j] += ("," if cs_of[j] else "") + f"CS{c_idx}"
                sid, gm = meta_list[j]
                win_cs.append(
                    f"CS{c_idx}\t{sid}\t{gm['CHR']}\t{gm['BP']}\t{pip[j]:.6g}\t{wald[j]:.6g}"
                    f"\t{conv_str}\t{gm['A1']}\t{gm['A2']}\t{z[j]:.17g}\t{args.input_mode}\t{pip[j]:.17g}\n"
                )

        # Keep unconverged estimates local for audit. Aggregate files are formal only.
        with w_pip_p.open("w", encoding="utf-8") as fp:
            fp.write(PIP_HEADER)
            for j, (sid, gm) in enumerate(meta_list):
                formal_cs = cs_of[j] if converged else ""
                row_str = (
                    f"{sid}\t{gm['CHR']}\t{gm['BP']}\t{gm['BETA']}\t{gm['SE']}\t{wald[j]:.6g}"
                    f"\t{pip[j]:.6g}\t{formal_cs}\t{conv_str}\t{gm['A1']}\t{gm['A2']}"
                    f"\t{z[j]:.17g}\t{args.input_mode}\t{pip[j]:.17g}\n"
                )
                fp.write(row_str)
        if not converged:
            audit_cs_p.write_text(CS_HEADER + "".join(win_cs), encoding="utf-8")
        w_cs_p.write_text(CS_HEADER + ("".join(win_cs) if converged else ""), encoding="utf-8")

        win_status = "OK" if converged else "NOT_CONVERGED"
        if not converged:
            print(f"[Stage09 SuSiE-inf WARN] Window {wname} ({qid}) failed to converge even after maxiter={used_maxiter}; excluded from formal Dim1 CS scoring.")
        diag = fit.get("diagnostics") or {}
        actual_iters = diag.get("iterations")
        tausq_val = float(fit["tausq"]) if fit.get("tausq") is not None and np.isfinite(fit["tausq"]) else None
        sigmasq_val = float(fit["sigmasq"]) if fit.get("sigmasq") is not None and np.isfinite(fit["sigmasq"]) else None
        meta = {
            **base, **audit, "n_snps": len(pip),
            "pip_sha256": digest(w_pip_p), "cs_sha256": digest(w_cs_p),
            "n_credible_sets": len(cs_list) if converged else 0,
            "n_credible_sets_raw_unconverged": 0 if converged else len(cs_list),
            "max_pip": float(np.max(pip)),
            "converged": converged,
            "maxiter_limit": used_maxiter,
            "iterations_used": actual_iters,
            "maxiter_used": actual_iters if isinstance(actual_iters, int) else used_maxiter,
            "solver_warnings": warnings, "solver_diagnostics": fit.get("diagnostics"),
            "boundary_ties": boundary_ties(pip_mat, cs_list, names, args.coverage),
            "upstream_boundary_ties": raw_ties,
            "sigmasq": sigmasq_val,
            "tausq": tausq_val,
            "tausq_at_lower_bound": bool(tausq_val is not None and tausq_val <= 1e-11),
            "prior": "uniform", "status": win_status, "cache_fingerprint": expected_fp,
        }
        meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        return meta
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--windows-tsv", required=True)
    p.add_argument("--gwas-tsv", required=True)
    p.add_argument("--batch", help="Source batch of the Stage 02 phenotype")
    p.add_argument("--input-mode", choices=("matched", "wald"), default="matched")
    p.add_argument("--kin")
    p.add_argument("--covariates")
    p.add_argument("--gemma-log")
    p.add_argument("--gemma-pheno")
    p.add_argument("--bfile", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--trait-file", required=True, help="Per-trait 2-col phenotype file to subset LD & N to non-missing samples")
    p.add_argument("--susie-dir", required=True)
    p.add_argument("--plink", required=True)
    p.add_argument("--L", type=int, default=5)
    p.add_argument("--coverage", type=float, default=0.95)
    p.add_argument("--purity", type=float, default=0.5)
    p.add_argument("--solver", choices=("profile", "original"), default="profile")
    p.add_argument("--method", choices=("MLE", "moments"), default="MLE")
    p.add_argument("--meansq", type=float, default=1.0)
    p.add_argument("--min-maf", type=float, default=0.01)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.solver == "profile" and args.method != "MLE":
        p.error("profile requires MLE. For moments use --solver original")
    if args.workers < 1:
        p.error("workers must be positive")
    if not np.isfinite(args.meansq) or args.meansq <= 0:
        p.error("meansq must be positive and finite")
    matched = args.input_mode == "matched"
    model_files = (args.kin, args.covariates, args.gemma_log, args.gemma_pheno)
    if matched and not all(model_files):
        p.error("matched requires --kin, --covariates, --gemma-log and --gemma-pheno")
    if not matched and any(model_files):
        p.error("GEMMA null model files are only used for matched inputs")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sum_json = out_dir / "susie_summary.json"
    all_pips = out_dir / "susie_all_pips.tsv"
    all_cs = out_dir / "susie_credible_sets.tsv"

    windows = []
    with open(args.windows_tsv, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            windows.append(row)

    # Graceful empty fallback (0 Tier 1/2 windows)
    if not windows:
        Path(str(all_pips) + ".tmp").write_text("window\tQTL_ID\t" + PIP_HEADER, encoding="utf-8")
        Path(str(all_pips) + ".tmp").replace(all_pips)
        Path(str(all_cs) + ".tmp").write_text("window\tQTL_ID\t" + CS_HEADER, encoding="utf-8")
        Path(str(all_cs) + ".tmp").replace(all_cs)
        Path(str(sum_json) + ".tmp").write_text("[]\n", encoding="utf-8")
        Path(str(sum_json) + ".tmp").replace(sum_json)
        print("[Stage09 SuSiE-inf] 0 Tier 1/2 windows -> graceful empty deliverables.")
        return

    mod_dir = Path(args.susie_dir) / "susieinf"
    sys.path.insert(0, str(mod_dir))

    qc = json.loads(Path(args.qc_json).read_text(encoding="utf-8"))
    non_miss_iids, full_y = phenotype_panel(args.bfile + ".fam", args.trait_file, int(qc["n_samples"]))
    model = load_model(args, full_y) if matched else None
    n_samples = len(non_miss_iids)
    variants = window_variants(args.bfile + ".bim", windows)
    markers = index_windows(windows, variants)
    workers = window_workers(markers, n_samples, args.workers)
    print(f"[Stage09 SuSiE-inf] {len(windows)} windows, {workers} concurrent fits", flush=True)
    gwas_idx = index_gwas(args.gwas_tsv, variants, matched=matched)
    del variants

    # Compute deterministic input-file & parameter fingerprint components for cache validation
    def file_stamp(fp: str, content_hash: bool = False) -> str:
        if not fp or not Path(fp).is_file():
            return "NONE"
        p_obj = Path(fp)
        st_f = p_obj.stat()
        if content_hash and st_f.st_size <= 50 * 1024 * 1024:
            chash = hashlib.sha256(p_obj.read_bytes()).hexdigest()[:16]
            return f"{p_obj.resolve()}:{st_f.st_size}:{chash}"
        return f"{p_obj.resolve()}:{st_f.st_size}:{st_f.st_mtime_ns}"

    sample_hash = hashlib.sha256(
        "\n".join(f"{fid}:{iid}" for fid, iid in non_miss_iids).encode("utf-8")
    ).hexdigest()[:16]
    global_fp_parts = {
        "schema_ver": "matched_inputs_2",
        "solver": args.solver,
        "solver_code": digest(Path(__file__).with_name("variance_profile.py")),
        "source_batch": args.batch,
        "input_mode": args.input_mode,
        "runner_sha256": digest(Path(__file__)),
        "fam": file_stamp(args.bfile + ".fam", content_hash=True),
        "susie": file_stamp(str(mod_dir / "susieinf.py"), content_hash=True),
        "plink": file_stamp(shutil.which(args.plink) or args.plink),
        "gwas": file_stamp(args.gwas_tsv, content_hash=True),
        "bim": file_stamp(args.bfile + ".bim", content_hash=True),
        "bed": file_stamp(args.bfile + ".bed"),
        "trait_file": file_stamp(args.trait_file, content_hash=True),
        "n_samples": int(n_samples),
        "sample_hash": sample_hash,
        "L": int(args.L),
        "coverage": float(args.coverage),
        "purity": float(args.purity),
        "method": str(args.method),
        "meansq": float(args.meansq),
        "min_maf": float(args.min_maf),
    }

    if matched:
        global_fp_parts["model_files"] = [file_stamp(path, content_hash=True) for path in model_files]
        global_fp_parts["model_code"] = digest(Path(__file__).with_name("matched_ld.py"))
        global_fp_parts["null_vg_over_ve"] = model.ratio
    fit = partial(fit_window, args=args, global_fp_parts=global_fp_parts, model=model,
                  non_miss_iids=non_miss_iids)
    # Independent processes also isolate cred()'s NumPy random seed for large sets.
    if workers == 1:
        summaries = [fit(w, gwas_idx) for w in windows]
    else:
        subsets = ({sid: gwas_idx[sid] for sid in markers[w["name"]] if sid in gwas_idx}
                   for w in windows)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            summaries = list(pool.map(fit, windows, subsets))

    # Read only converged windows in the original order, for both fresh and cached runs.
    pip_lines = ["window\tQTL_ID\t" + PIP_HEADER]
    cs_lines = ["window\tQTL_ID\t" + CS_HEADER]
    for meta in summaries:
        if meta["status"] != "OK":
            continue
        wname, qid = meta["window"], meta["QTL_ID"]
        wout = out_dir / "by_window" / wname
        for filename, rows in (("snp_pip.tsv", pip_lines), ("credible_sets.tsv", cs_lines)):
            with (wout / filename).open(encoding="utf-8") as fh:
                next(fh)
                rows.extend(f"{wname}\t{qid}\t{line}" for line in fh)

    Path(str(all_pips) + ".tmp").write_text("".join(pip_lines), encoding="utf-8")
    Path(str(all_pips) + ".tmp").replace(all_pips)
    Path(str(all_cs) + ".tmp").write_text("".join(cs_lines), encoding="utf-8")
    Path(str(all_cs) + ".tmp").replace(all_cs)
    Path(str(sum_json) + ".tmp").write_text(json.dumps(summaries, indent=2) + "\n", encoding="utf-8")
    Path(str(sum_json) + ".tmp").replace(sum_json)
    print(f"[Stage09 SuSiE-inf] Processed {len(summaries)} windows.")


if __name__ == "__main__":
    main()
