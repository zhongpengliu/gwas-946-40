#!/usr/bin/env python3
"""Stage 09: Generic chromosome-level Lead-SNP & anchor-gene (with raw Untyped indicator) conditional GEMMA LMM sensitivity check."""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import tempfile
from pathlib import Path
import yaml


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--bfile", required=True)
    p.add_argument("--kin", required=True)
    p.add_argument("--q-gemma", required=True)
    p.add_argument("--trait-file", required=True)
    p.add_argument("--raw-vcf", required=True)
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    enable = cfg.get("finemapping", {}).get("enable_conditional_lmm", True)
    gemma_miss = cfg["qc"]["gemma_miss"]
    anchors = cfg.get("finemapping", {}).get("conditional_anchors", []) or []

    t1 = []
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["Evidence_Tier"] == "Tier 1":
                t1.append(r)

    rows = ["Mode\tChrom\tCondition_Covariate\tBaseline_MinP\tConditional_TopSNP\tConditional_MinP\tInterpretation_Boundary\n"]
    if not enable or not t1:
        tmp = Path(args.out + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        tmp.write_text("".join(rows), encoding="utf-8")
        tmp.replace(args.out)
        print("[Stage09 cond_lmm] 0 Tier 1 chromosomes or disabled -> empty summary.")
        return

    fam_iids = [l.split()[1] for l in open(args.bfile + ".fam", encoding="utf-8") if l.strip()]
    base_cov = [l.strip().split() for l in open(args.q_gemma, encoding="utf-8") if l.strip()]
    phe_map = {l.split()[0]: l.split()[1] for l in open(args.trait_file, encoding="utf-8") if len(l.split()) >= 2}

    for q in t1:
        ch = str(q["CHR"])
        snp = q["Rep_SNP"]
        tmpd = Path(tempfile.mkdtemp(prefix=f"cond_chr{ch}_"))
        try:
            # Extract chromosome binary + SNP dosage for conditional covariate
            c_bfile = tmpd / "chr_geno"
            subprocess.run(["singularity", "exec", "-B", args.bind, args.sif, "plink", "--bfile", args.bfile,
                            "--chr", ch, "--make-bed", "--keep-allele-order", "--out", str(c_bfile)],
                           check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if not Path(str(c_bfile) + ".bed").is_file():
                continue
            with open(str(c_bfile) + ".fam", "w") as gf:
                for line in open(args.bfile + ".fam"):
                    ps = line.split()
                    gf.write(f"{ps[0]} {ps[1]} {ps[2]} {ps[3]} {ps[4]} {phe_map.get(ps[1], 'NA')}\n")

            # Raw dosage for Rep_SNP (complete or indicator of missingness)
            s_csv = ",".join(fam_iids)
            res = subprocess.run(["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
                                  "-s", s_csv, "-r", f"Chr{ch}:{q['Rep_BP']}-{q['Rep_BP']}", "-f", "[%SAMPLE\t%GT\n]", args.raw_vcf],
                                 stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False)
            gt_dos, gt_miss = {}, {}
            for line in res.stdout.splitlines():
                ps = line.split("\t")
                if len(ps) < 2:
                    continue
                gt = ps[1]
                if gt in ("0/0", "0|0"): gt_dos[ps[0]], gt_miss[ps[0]] = 0.0, 0.0
                elif gt in ("0/1", "1/0", "0|1", "1|0"): gt_dos[ps[0]], gt_miss[ps[0]] = 1.0, 0.0
                elif gt in ("1/1", "1|1"): gt_dos[ps[0]], gt_miss[ps[0]] = 2.0, 0.0
                else: gt_dos[ps[0]], gt_miss[ps[0]] = 0.0, 1.0

            cov_p = tmpd / "cov_cond.txt"
            with cov_p.open("w") as cf:
                for i, iid in enumerate(fam_iids):
                    cf.write("\t".join(base_cov[i] + [str(gt_dos.get(iid, 0.0)), str(gt_miss.get(iid, 1.0))]) + "\n")

            subprocess.run(["singularity", "exec", "-B", args.bind, args.sif, "gemma",
                            "-bfile", str(c_bfile), "-k", args.kin, "-c", str(cov_p),
                            "-lmm", "1", "-miss", str(gemma_miss), "-maf", "0.01", "-hwe", "0",
                            "-outdir", str(tmpd), "-o", "cond"], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            assoc = tmpd / "cond.assoc.txt"
            top_snp, min_p = "NA", 1.0
            if assoc.is_file():
                with assoc.open() as af:
                    for row in csv.DictReader(af, delimiter="\t"):
                        try:
                            pv = float(row["p_wald"])
                            if pv < min_p:
                                min_p, top_snp = pv, row["rs"]
                        except Exception:
                            pass
            rows.append(f"Lead_SNP_Conditional\tChr{ch}\t{snp}\t{q['Min_P']}\t{top_snp}\t{min_p:.4e}\tDiagnostic_Only_LD_Not_Resolved\n")

            # Anchor gene sensitivity check (raw Untyped indicator, never naive mean imputation)
            for anc in anchors:
                if anc.get("chrom") != f"Chr{ch}":
                    continue
                reg = f"{anc['chrom']}:{anc['start']}-{anc['end']}"
                qres = subprocess.run(["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query",
                                       "-s", s_csv, "-r", reg, "-f", "[%SAMPLE\t%GT\t%DP\n]", args.raw_vcf],
                                      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False)
                tot_s = {s: 0 for s in fam_iids}
                miss_s = {s: 0 for s in fam_iids}
                dps_s = {s: [] for s in fam_iids}
                for line in qres.stdout.splitlines():
                    ps = line.split("\t")
                    if len(ps) < 3 or ps[0] not in tot_s:
                        continue
                    tot_s[ps[0]] += 1
                    if ps[1] in ("./.", ".|."):
                        miss_s[ps[0]] += 1
                    try:
                        dps_s[ps[0]].append(float(ps[2]))
                    except Exception:
                        pass
                anc_cov_p = tmpd / f"cov_{anc['name']}.txt"
                with anc_cov_p.open("w") as acf:
                    for i, iid in enumerate(fam_iids):
                        mr = miss_s[iid] / max(1, tot_s[iid])
                        mdp = sum(dps_s[iid]) / len(dps_s[iid]) if dps_s[iid] else 0.0
                        untyped = 1.0 if (tot_s[iid] == 0 or mr > float(anc.get("untyped_miss_cut", 0.2)) or mdp < float(anc.get("untyped_dp_cut", 2.0))) else 0.0
                        acf.write("\t".join(base_cov[i] + [str(untyped)]) + "\n")
                subprocess.run(["singularity", "exec", "-B", args.bind, args.sif, "gemma",
                                "-bfile", str(c_bfile), "-k", args.kin, "-c", str(anc_cov_p),
                                "-lmm", "1", "-miss", str(gemma_miss), "-maf", "0.01", "-hwe", "0",
                                "-outdir", str(tmpd), "-o", f"cond_{anc['name']}"],
                               check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                a_assoc = tmpd / f"cond_{anc['name']}.assoc.txt"
                atop, aminp = "NA", 1.0
                if a_assoc.is_file():
                    with a_assoc.open() as af:
                        for row in csv.DictReader(af, delimiter="\t"):
                            try:
                                pv = float(row["p_wald"])
                                if pv < aminp:
                                    aminp, atop = pv, row["rs"]
                            except Exception:
                                pass
                rows.append(f"Anchor_Untyped_Sensitivity\tChr{ch}\t{anc['name']}_Untyped\t{q['Min_P']}\t{atop}\t{aminp:.4e}\tSensitivity_Linkage_vs_Independence_Open\n")
        finally:
            shutil.rmtree(tmpd, ignore_errors=True)

    tmp = Path(args.out + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(rows), encoding="utf-8")
    tmp.replace(args.out)
    print(f"[Stage09 cond_lmm] wrote {len(rows)-1} conditional checks.")


if __name__ == "__main__":
    main()
