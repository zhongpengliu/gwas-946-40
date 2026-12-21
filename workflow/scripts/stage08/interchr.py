"""Additional inter-chromosome comparisons. Never revise the Stage 08 master table."""

import argparse
import csv
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.tables import table, source_labels
from workflow.scripts.stage08.build_qtl_consensus import read_marker_map, read_variant_qc
from workflow.scripts.stage08.trait_hit_qc import observed_samples, count_variants, dosage_r2

KEYS = ["QTL_ID", "CHR", "Rep_SNP", "Evidence_Tier", "InterChr_LD_Status"]
PAIR = ["Panel_N", "Panel_r2", "Pheno_N", "Pheno_r2", "Pheno_MAF_Rep", "Pheno_MAF_Anchor"]
FIELDS = (
    KEYS
    + """Reference Anchor Anchor_CHR Primary_Model Background_P
Bonf_Attempted Bonf_Estimable Peff_Attempted Peff_Estimable Background_Attempted Background_Estimable
N_Anchors N_Estimable Supplement_Status""".split()
    + PAIR
)
STRATA = ["QTL_ID", "Rep_SNP", "Reference", "Anchor", "Subpop"] + PAIR


def top_markers(path, model):
    """Stream all valid Stage 04 rows. Resolve equal P by position and then SNP."""
    best = {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        fields = next(reader)
        snp, chrom, bp, p, m = [fields.index(k) for k in ("SNP", "CHR", "BP", "P", "MODEL")]
        for r in reader:
            c = int(r[chrom])
            order = float(r[p]), int(r[bp]), r[snp]
            if r[m] != model or not 0 <= order[0] <= 1 or order[1] < 1:
                raise ValueError("Invalid primary GWAS row or model")
            if c not in best or order < best[c]:
                best[c] = order
    return {s: (c, pos, prob) for c, (prob, pos, s) in best.items()}


def describe(x, y, indices, observed):
    panel_n, panel_r2 = dosage_r2([x[i] for i in indices], [y[i] for i in indices])
    keep = [i for i in indices if i in observed and x[i] != 1 and y[i] != 1]
    a, b = [x[i] for i in keep], [y[i] for i in keep]
    n, r2 = dosage_r2(a, b)

    def maf(calls):
        return (2 * min(calls.count(0), calls.count(3)) + calls.count(2)) / (2 * n) if n else "NA"

    return dict(
        Panel_N=panel_n,
        Panel_r2="NA" if panel_r2 is None else panel_r2,
        Pheno_N=n,
        Pheno_r2="NA" if r2 is None else r2,
        Pheno_MAF_Rep=maf(a),
        Pheno_MAF_Anchor=maf(b),
    )


def compare(q, pools, panel, observed, labels, threshold):
    """Select the most correlated other-chromosome marker in the first estimable pool."""
    row = {k: q[k] for k in KEYS}
    row.update(
        Reference="NONE",
        Anchor="NA",
        Anchor_CHR="NA",
        N_Anchors=0,
        N_Estimable=0,
        Supplement_Status="NO_REFERENCE",
        **{k: "NA" for k in PAIR},
    )
    ref = q["Rep_SNP"]
    for name, prefix in (("BONF", "Bonf"), ("P_EFF", "Peff"), ("BACKGROUND", "Background")):
        if row["Reference"] != "NONE":
            row[prefix + "_Attempted"] = row[prefix + "_Estimable"] = "NA"
            continue
        others = sorted(s for s, c in pools[name].items() if c != int(q["CHR"]))
        valid = {}
        for snp in others:
            if snp in panel and ref in panel:
                n, r2 = dosage_r2(panel[ref], panel[snp])
                if r2 is not None:
                    valid[snp] = r2
        row[prefix + "_Attempted"], row[prefix + "_Estimable"] = len(others), len(valid)
        formal = q["Max_InterChr_Anchor"]
        pinned = name == "BONF" and formal not in ("None", "NA", "")
        if pinned and formal not in valid:
            raise ValueError("Missing or unestimable formal interchromosomal anchor")
        if not others:
            continue
        if not valid:
            row["Supplement_Status"] = "UNESTIMABLE"
            continue
        anchor = max(valid, key=valid.get)
        # Where a formal maximum exists, describe that exact pair, even in a tie.
        if pinned:
            anchor = formal
            if abs(valid[anchor] - max(valid.values())) > 1e-5:
                raise ValueError("PLINK and BED maximum interchromosomal LD disagree")
        status = (
            "HIGH_LD"
            if valid[anchor] >= threshold
            else ("PARTIAL" if len(valid) < len(others) else "BELOW_THRESHOLD")
        )
        row.update(
            Reference=name,
            Anchor=anchor,
            Anchor_CHR=pools[name][anchor],
            N_Anchors=len(others),
            N_Estimable=len(valid),
            Supplement_Status=status,
        )

    if row["Reference"] == "NONE":
        return row, []
    x, y = panel[ref], panel[row["Anchor"]]
    obs = set(observed)
    row.update(describe(x, y, range(len(labels)), obs))
    groups = []
    for label in sorted(set(labels)):
        sample = [i for i, v in enumerate(labels) if v == label]
        groups.append(
            dict(
                QTL_ID=q["QTL_ID"],
                Rep_SNP=ref,
                Reference=row["Reference"],
                Anchor=row["Anchor"],
                Subpop=label,
                **describe(x, y, sample, obs),
            )
        )
    return row, groups


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in (
        "trait",
        "config",
        "bfile",
        "pheno-tsv",
        "subpop",
        "master",
        "var-stats",
        "gwas",
        "out",
        "out-subgroups",
    ):
        p.add_argument("--" + key, required=True)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    source = source_labels(cfg, args.trait)
    config = cfg["consensus"]
    model = config["study_wide_primary_model"]
    _, signals = table(
        args.master, KEYS + ["Rep_BP", "N_CampA_Bonf", "N_CampA_Peff", "Max_InterChr_Anchor"], source
    )
    tops = top_markers(args.gwas, model) if signals else {}
    wanted = {s: (c, bp) for s, (c, bp, p) in tops.items()}
    for q in signals:
        s, c, pos = q["Rep_SNP"], int(q["CHR"]), int(q["Rep_BP"])
        if wanted.setdefault(s, (c, pos)) != (c, pos):
            raise ValueError("Inconsistent SNP coordinates")

    coords, offsets, m, _ = read_marker_map(args.bfile, wanted)
    if any(wanted[s] != loc for s, loc in coords.items()) or set(tops) - coords.keys():
        raise ValueError("Primary markers or representative coordinates differ from BIM")
    # A fixed representative need not be a model hit. Use the same genotype checks as the master.
    reps = {q["Rep_SNP"] for q in signals}
    stats = read_variant_qc(args.var_stats, reps) if reps else {}
    gt = count_variants(args, offsets, m, stats, int(config["qc_min_hom_minor"]))
    panel = {s: d["panel_calls"] for s, d in gt.items()}
    pools = {"BONF": {}, "P_EFF": {}, "BACKGROUND": {s: c for s, (c, bp, p) in tops.items()}}
    for q in signals:
        s, c = q["Rep_SNP"], int(q["CHR"])
        if gt.get(s, {}).get("GT_QC") != "PASS":
            continue
        if int(q["N_CampA_Bonf"]):
            pools["BONF"][s] = c
        if int(q["N_CampA_Peff"]):
            pools["P_EFF"][s] = c
    _, obs = observed_samples(args.bfile, args.pheno_tsv, args.trait)
    ids = [line.split()[1] for line in Path(args.bfile + ".fam").read_text().splitlines()]
    _, groups = table(args.subpop, ["Sample", "Subpop"])
    pop = {r["Sample"]: r["Subpop"] for r in groups}
    if set(pop) != set(ids) or len(groups) != len(ids) or not all(pop.values()):
        raise ValueError("ADMIXTURE and panel IDs disagree")
    labels = [pop[s] for s in ids]

    with open(args.out, "w", newline="") as a, open(args.out_subgroups, "w", newline="") as b:
        main_out = csv.DictWriter(a, [*source, *FIELDS], delimiter="\t", lineterminator="\n")
        strata = csv.DictWriter(b, [*source, *STRATA], delimiter="\t", lineterminator="\n")
        main_out.writeheader()
        strata.writeheader()
        for q in signals:
            row, sub = compare(q, pools, panel, obs, labels, float(config["qc_max_interchr_r2"]))
            prob = tops[row["Anchor"]][2] if row["Reference"] == "BACKGROUND" else "NA"
            main_out.writerow(dict(source, Primary_Model=model, Background_P=prob, **row))
            for group in sub:
                strata.writerow(dict(source, **group))


if __name__ == "__main__":
    main()
