"""Reconcile candidate rows with un-imputed diploid calls among phenotyped samples."""
from __future__ import annotations

import csv
import math
from collections import Counter
from pathlib import Path

from workflow.gapit import hd_threshold


def observed_samples(prefix, phenotype, trait):
    with open(prefix + ".fam", encoding="utf-8") as fh:
        fam = [line.split() for line in fh]
    if not fam or any(len(f) != 6 for f in fam):
        raise ValueError("Empty or malformed FAM")
    ids = [f[1] for f in fam]
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate FAM IID")
    with open(phenotype, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        if not {"Taxa", trait} <= set(fields) or len(fields) != len(set(fields)):
            raise ValueError("Missing or duplicated phenotype columns")
        rows = list(reader)
    if [r["Taxa"] for r in rows] != ids:
        raise ValueError("Phenotype rows must match FAM IIDs in order")
    obs = {}
    for i, r in enumerate(rows):
        if None in r or r[trait] is None:
            raise ValueError("Malformed phenotype table")
        if r[trait] not in ("NA", "", "."):
            obs[i] = float(r[trait])
    if not all(map(math.isfinite, obs.values())) or len(set(obs.values())) < 2:
        raise ValueError(f"{trait} requires finite, variable phenotypes")
    return len(ids), list(obs)


COUNT_FIELDS = ["N_Pheno", "N_Called_Pheno", "N_Hom_A1_Pheno", "N_Het_Pheno",
                "N_Hom_A2_Pheno", "N_Hom_Minor_Pheno", "MAF_Pheno", "F_MISS_Pheno"]


def count_variants(args, offsets, m, vstats, minimum):
    n, obs = observed_samples(args.bfile, args.pheno_tsv, args.trait)
    stride = (n + 3) // 4
    bed = Path(args.bfile + ".bed")
    if m < 1 or minimum < 1 or bed.stat().st_size != 3 + stride * m:
        raise ValueError("Invalid BED dimensions or minimum homozygote count")
    stats = {}
    with bed.open("rb") as fh:
        if fh.read(3) != bytes((108, 27, 1)):
            raise ValueError("Expected SNP-major PLINK BED")
        for snp, idx in offsets.items():
            fh.seek(3 + stride * idx)
            block = fh.read(stride)
            if len(block) != stride:
                raise ValueError("Truncated BED")
            # Little-endian pairs: 00=A1/A1, 01=missing, 10=het, 11=A2/A2.
            calls = [(block[i // 4] >> (2 * (i % 4))) & 3 for i in range(n)]
            panel = Counter(calls)
            observed = bytes(calls[i] for i in obs)
            c = Counter(observed)
            called = len(obs) - c[1]
            minor = min(c[0], c[3])
            maf = (2 * minor + c[2]) / (2 * called) if called else "NA"
            values = [len(obs), called, c[0], c[2], c[3], minor, maf, c[1] / len(obs)]
            info = dict(zip(COUNT_FIELDS, values))
            info["panel_calls"] = bytes(calls)
            info["observed_calls"] = observed
            info["GT_QC"] = "PASS"
            if snp not in vstats:
                info["GT_QC"] = "WARN_MissingVariantQC"
            else:
                v = vstats[snp]
                if v["N_HOM_MINOR"] != min(panel[0], panel[3]) or not math.isclose(
                    v["F_MISS"], panel[1] / n, abs_tol=1e-5
                ):
                    raise ValueError(f"{snp} Stage 01 QC does not match BED")
                if v["N_HOM_MINOR"] < minimum:
                    info["GT_QC"] = "WARN_LowHomMinor"
                elif minor < minimum:
                    info["GT_QC"] = "WARN_LowHomMinorPheno"
            stats[snp] = info
    return stats


def dosage_r2(left, right):
    """BED codes on observed samples. Use pairwise complete genotypes only."""
    dose = (0, None, 1, 2)
    n = sx = sy = xx = yy = xy = 0
    for a, b in zip(left, right):
        x, y = dose[a], dose[b]
        if x is None or y is None:
            continue
        n += 1
        sx += x
        sy += y
        xx += x*x
        yy += y*y
        xy += x*y
    denominator = (n*xx - sx*sx) * (n*yy - sy*sy)
    return n, (n*xy - sx*sy)**2 / denominator if denominator else None


def signal_status(hit, cfg, qc):
    model, p, stat = hit["MODEL"], hit["P"], hit["STAT"]
    if hit["INVALID_P"]:
        return "INVALID_P"
    if model in ("blupmrllm", "fast3_qtn"):
        cutoff = float(cfg["fast3"]["svmlod"] if model == "fast3_qtn" else cfg["blupmrllm"]["cri_lod"])
        if not math.isfinite(cutoff) or cutoff <= 0:
            raise ValueError("Invalid LOD cutoff")
        return "PASS" if stat is not None and stat >= cutoff else "LOW_OR_MISSING_LOD"
    if p is None:
        return "MISSING_P"
    if model in ("blink", "mlmm"):
        threshold = hd_threshold(qc)
    elif model == "rmvp_farmcpu":
        threshold = float(qc["bonf_p"])
    else:
        threshold = float(qc["sugg_p"])
    if not 0 < threshold <= 1:
        raise ValueError("Invalid GWAS threshold")
    return "PASS" if p < threshold else "P_ABOVE_THRESHOLD"


def screen_hits(args, cfg, qc, hits, coords, stats):
    """Retain sparse hits for QC-flagged reporting, never as supporting evidence."""
    accepted = []
    seen = {}
    audit = Path(args.out_hit_qc)
    tmp = audit.with_name(audit.name + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        fields = ["Trait", "MODEL", "SNP", "CHR", "BP", "P", "STAT", "Signal_QC", "GT_QC", *COUNT_FIELDS]
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for h in hits:
            snp = h["SNP"]
            info = stats.get(snp, {"GT_QC": "WARN_SNPNotFound"})
            status = signal_status(h, cfg, qc)
            if snp not in coords or coords[snp] != (h["CHR"], h["BP"]):
                status = "SNP_OR_POSITION_MISMATCH"
            key = (h["MODEL"], snp)
            if key in seen:
                if seen[key] != h:
                    raise ValueError(f"Conflicting model results for {key}")
                status = "DUPLICATE"
            seen[key] = h.copy()
            row = dict(h, **info, Trait=args.trait, Signal_QC=status)
            w.writerow({k: row[k] if row.get(k) is not None else "NA" for k in fields})
            if status == "PASS":
                accepted.append(dict(h, GT_QC=info["GT_QC"]))
    tmp.replace(audit)
    return accepted
