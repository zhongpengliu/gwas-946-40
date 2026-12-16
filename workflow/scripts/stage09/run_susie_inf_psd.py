#!/usr/bin/env python3
"""Stage 09: SuSiE-inf with strictly PSD Gram LD, uniform prior, bounded MLE, and explicit allele-sign verification."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import shutil
from pathlib import Path
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--windows-tsv", required=True)
    p.add_argument("--gwas-tsv", required=True)
    p.add_argument("--bfile", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--trait-file", default="", help="Optional per-trait 2-col phenotype file to subset LD & N to non-missing samples")
    p.add_argument("--susie-dir", required=True)
    p.add_argument("--plink", required=True)
    p.add_argument("--L", type=int, default=5)
    p.add_argument("--coverage", type=float, default=0.95)
    p.add_argument("--purity", type=float, default=0.5)
    p.add_argument("--method", default="MLE")
    p.add_argument("--meansq", type=float, default=1.0)
    p.add_argument("--min-maf", type=float, default=0.01)
    p.add_argument("--out-dir", required=True)
    args = p.parse_args()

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
        Path(str(all_pips) + ".tmp").write_text("window\tQTL_ID\tSNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\n", encoding="utf-8")
        Path(str(all_pips) + ".tmp").replace(all_pips)
        Path(str(all_cs) + ".tmp").write_text("window\tQTL_ID\tcs_id\tSNP\tCHR\tPOS\tPIP\tz\tconverged\n", encoding="utf-8")
        Path(str(all_cs) + ".tmp").replace(all_cs)
        Path(str(sum_json) + ".tmp").write_text("[]\n", encoding="utf-8")
        Path(str(sum_json) + ".tmp").replace(sum_json)
        print("[Stage09 SuSiE-inf] 0 Tier 1/2 windows -> graceful empty deliverables.")
        return

    mod_dir = Path(args.susie_dir) / "susieinf"
    sys.path.insert(0, str(mod_dir))
    import susieinf as si  # type: ignore

    qc = json.loads(Path(args.qc_json).read_text(encoding="utf-8"))
    n_samples = int(qc["n_samples"])
    non_miss_iids = []
    if args.trait_file and Path(args.trait_file).is_file():
        fam_map = {}
        fam_p = Path(args.bfile + ".fam")
        if fam_p.is_file():
            for ln in fam_p.read_text(encoding="utf-8").splitlines():
                ps = ln.split()
                if len(ps) >= 2:
                    fam_map[ps[1]] = ps[0]
        for ln in Path(args.trait_file).read_text(encoding="utf-8").splitlines():
            ps = ln.split()
            if len(ps) >= 2 and ps[1] not in ("NA", "NaN", "nan", "") and ps[0] in fam_map:
                non_miss_iids.append((fam_map[ps[0]], ps[0]))
        if len(non_miss_iids) >= 15:
            n_samples = len(non_miss_iids)

    # Index GWAS summary stats (BETA, SE, A1 effect allele)
    gwas_idx = {}
    with open(args.gwas_tsv, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            try:
                beta = float(row["BETA"])
                se = float(row["SE"])
            except Exception:
                continue
            if se <= 0 or not np.isfinite(beta) or not np.isfinite(se):
                continue
            gwas_idx[row["SNP"]] = {"CHR": row["CHR"], "BP": row["BP"], "A1": row["A1"], "BETA": beta, "SE": se, "z": beta / se}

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
    ).hexdigest()[:16] if non_miss_iids else "ALL_FAM"
    global_fp_parts = {
        "schema_ver": "v2_strict_conv_gate",
        "gwas": file_stamp(args.gwas_tsv),
        "bim": file_stamp(args.bfile + ".bim"),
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

    summaries = []
    pip_lines = ["window\tQTL_ID\tSNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\n"]
    cs_lines = ["window\tQTL_ID\tcs_id\tSNP\tCHR\tPOS\tPIP\tz\tconverged\n"]

    for w in windows:
        wname, qid, ch, st, en = w["name"], w["QTL_ID"], int(w["chrom"]), int(w["start"]), int(w["end"])
        wout = out_dir / "by_window" / wname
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
                cached_meta.get("cache_fingerprint") == expected_fp
                and cached_meta.get("status") == "OK"
                and cached_meta.get("converged") is True
            ):
                summaries.append(cached_meta)
                with w_pip_p.open() as f:
                    f.readline()
                    for line in f:
                        pip_lines.append(f"{wname}\t{qid}\t{line}")
                with w_cs_p.open() as f:
                    f.readline()
                    for line in f:
                        cs_lines.append(f"{wname}\t{qid}\t{line}")
                continue

        tmpd = Path(tempfile.mkdtemp(prefix="susie_w_"))
        try:
            bpref = tmpd / "reg"
            plink_cmd = [
                args.plink, "--bfile", args.bfile, "--chr", str(ch), "--from-bp", str(st), "--to-bp", str(en),
                "--maf", str(args.min_maf), "--recode", "A", "--keep-allele-order", "--allow-no-sex", "--out", str(bpref),
            ]
            if len(non_miss_iids) >= 15:
                keep_f = tmpd / "keep_nonmiss.txt"
                keep_f.write_text("\n".join(f"{fid}\t{iid}" for fid, iid in non_miss_iids) + "\n", encoding="utf-8")
                plink_cmd.extend(["--keep", str(keep_f)])
            subprocess.run(plink_cmd, check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            raw_path = Path(str(bpref) + ".raw")
            if not raw_path.is_file():
                meta = {"window": wname, "QTL_ID": qid, "n_snps": 0, "n_credible_sets": 0, "max_pip": 0.0, "status": "EMPTY_REGION"}
                meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
                summaries.append(meta)
                continue

            with raw_path.open(encoding="utf-8") as fh:
                hdr = fh.readline().split()[6:]
                mat = [[np.nan if v == "NA" else float(v) for v in line.split()[6:]] for line in fh if line.strip()]
            G = np.asarray(mat, dtype=np.float64)

            kept_cols, z_list, meta_list = [], [], []
            n_flipped = 0
            for j, col in enumerate(hdr):
                snp_id, counted = col.rsplit("_", 1)
                if snp_id not in gwas_idx:
                    continue
                gm = gwas_idx[snp_id]
                z_val = gm["z"]
                if gm["A1"] not in ("NA", "") and counted != gm["A1"]:
                    z_val = -z_val
                    n_flipped += 1
                kept_cols.append(j)
                z_list.append(z_val)
                meta_list.append((snp_id, gm))

            if len(kept_cols) < 2:
                meta = {"window": wname, "QTL_ID": qid, "n_snps": len(kept_cols), "n_credible_sets": 0, "max_pip": 0.0, "status": "TOO_FEW_SNPS"}
                meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
                summaries.append(meta)
                continue

            X = G[:, kept_cols]
            col_means = np.nanmean(X, axis=0)
            inds = np.where(np.isnan(X))
            X[inds] = np.take(col_means, inds[1])
            X -= X.mean(axis=0, keepdims=True)
            std = np.sqrt(np.mean(X ** 2, axis=0))
            valid_mask = std > 1e-8
            X = X[:, valid_mask] / std[valid_mask]
            z = np.asarray(z_list, dtype=np.float64)[valid_mask]
            meta_list = [m for m, ok in zip(meta_list, valid_mask) if ok]

            LD = (X.T @ X) / float(X.shape[0])
            LD = 0.5 * (LD + LD.T)
            np.fill_diagonal(LD, 1.0)

            used_maxiter = 100
            fit = si.susie(
                z,
                float(args.meansq),
                int(n_samples),
                int(args.L),
                LD=LD,
                pi0=None,
                est_ssq=True,
                est_sigmasq=True,
                est_tausq=True,
                method=args.method,
                maxiter=used_maxiter,
                PIP_tol=1e-3,
                verbose=False,
            )
            converged = bool(fit.get("converged", False))
            # Automatic independent retry with maxiter=300 if initial fit did not converge
            if not converged:
                used_maxiter = 300
                print(f"[Stage09 SuSiE-inf RETRY] Window {wname} ({qid}) did not converge in 100 iters -> retrying maxiter=300.")
                fit = si.susie(
                    z,
                    float(args.meansq),
                    int(n_samples),
                    int(args.L),
                    LD=LD,
                    pi0=None,
                    est_ssq=True,
                    est_sigmasq=True,
                    est_tausq=True,
                    method=args.method,
                    maxiter=used_maxiter,
                    PIP_tol=1e-3,
                    verbose=False,
                )
                converged = bool(fit.get("converged", False))

            pip_mat = np.asarray(fit["PIP"], dtype=np.float64)
            pip = 1.0 - np.prod(1.0 - pip_mat, axis=1)
            cs_list = si.cred(pip_mat, coverage=args.coverage, purity=args.purity, LD=LD, dedup=True)

            conv_str = "Yes" if converged else "No"
            cs_of = [""] * len(pip)
            for c_idx, cs_snps in enumerate(cs_list, 1):
                for s_idx in cs_snps:
                    cs_of[s_idx] = f"CS{c_idx}"
                    if converged:
                        sid, gm = meta_list[s_idx]
                        cs_lines.append(f"{wname}\t{qid}\tCS{c_idx}\t{sid}\t{gm['CHR']}\t{gm['BP']}\t{pip[s_idx]:.6g}\t{z[s_idx]:.6g}\t{conv_str}\n")

            with w_pip_p.open("w", encoding="utf-8") as fp, w_cs_p.open("w", encoding="utf-8") as fc:
                fp.write("SNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\n")
                fc.write("cs_id\tSNP\tCHR\tPOS\tPIP\tz\tconverged\n")
                for j, (sid, gm) in enumerate(meta_list):
                    # Formal aggregate PIPs/CS exclude non-converged CS assignments; raw values preserved for audit
                    formal_cs = cs_of[j] if converged else ""
                    row_str = f"{sid}\t{gm['CHR']}\t{gm['BP']}\t{gm['BETA']}\t{gm['SE']}\t{z[j]:.6g}\t{pip[j]:.6g}\t{formal_cs}\t{conv_str}\n"
                    fp.write(row_str)
                    pip_lines.append(f"{wname}\t{qid}\t{row_str}")
                    if converged and cs_of[j]:
                        fc.write(f"{cs_of[j]}\t{sid}\t{gm['CHR']}\t{gm['BP']}\t{pip[j]:.6g}\t{z[j]:.6g}\t{conv_str}\n")

            if not converged:
                # Preserve unconverged raw credible sets strictly in a separate audit file
                audit_cs_p = wout / "credible_sets_unconverged_audit.tsv"
                with audit_cs_p.open("w", encoding="utf-8") as fa:
                    fa.write("cs_id\tSNP\tCHR\tPOS\tPIP\tz\tconverged\n")
                    for j, (sid, gm) in enumerate(meta_list):
                        if cs_of[j]:
                            fa.write(f"{cs_of[j]}\t{sid}\t{gm['CHR']}\t{gm['BP']}\t{pip[j]:.6g}\t{z[j]:.6g}\tNo\n")

            win_status = "OK" if converged else "NOT_CONVERGED"
            if not converged:
                print(f"[Stage09 SuSiE-inf WARN] Window {wname} ({qid}) failed to converge even after maxiter={used_maxiter}; excluded from formal Dim1 CS scoring.")
            meta = {
                "window": wname, "QTL_ID": qid, "chrom": ch, "start_bp": st, "end_bp": en,
                "n_samples": int(n_samples), "n_snps": len(pip), "n_flipped_alleles": n_flipped,
                "n_credible_sets": len(cs_list) if converged else 0,
                "n_credible_sets_raw_unconverged": 0 if converged else len(cs_list),
                "max_pip": float(np.max(pip)),
                "converged": converged, "maxiter_used": used_maxiter,
                "sigmasq": float(fit.get("sigmasq", float("nan"))), "tausq": float(fit.get("tausq", float("nan"))),
                "prior": "uniform", "status": win_status, "cache_fingerprint": expected_fp,
            }
            meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
            summaries.append(meta)
        finally:
            shutil.rmtree(tmpd, ignore_errors=True)

    Path(str(all_pips) + ".tmp").write_text("".join(pip_lines), encoding="utf-8")
    Path(str(all_pips) + ".tmp").replace(all_pips)
    Path(str(all_cs) + ".tmp").write_text("".join(cs_lines), encoding="utf-8")
    Path(str(all_cs) + ".tmp").replace(all_cs)
    Path(str(sum_json) + ".tmp").write_text(json.dumps(summaries, indent=2) + "\n", encoding="utf-8")
    Path(str(sum_json) + ".tmp").replace(sum_json)
    print(f"[Stage09 SuSiE-inf] Processed {len(summaries)} windows.")


if __name__ == "__main__":
    main()
