"""Read optional evidence separately from the formal results. Require it for v4.7 runs."""

from collections import Counter, defaultdict
from itertools import combinations
import math
from statistics import median

from workflow.scripts.stage02.phenotype_review import PAIR_FIELDS, CELL_FIELDS
from workflow.scripts.stage08.interchr import FIELDS as LD_FIELDS, STRATA
from workflow.scripts.stage11.missingness import SUMMARY, SAMPLES, review_reason
from workflow.scripts.stage14.model_sensitivity import COLUMNS, summarize
from workflow.tables import table, source_labels

DEPTH_FIELDS = """Trait QTL_ID Gene_ID Group N N_High_Depth N_Flanks_Unobserved Median_Call_Rate
N_Gene_DP Median_Gene_DP N_Gene_Zero N_Left_DP Median_Left_DP N_Right_DP Median_Right_DP""".split()
SCALE_FIELDS = """Trait Decision Status N Seed Input_Variance Transform Original_SD Target_SD
Original_Status Original_Rounds Original_First_G Original_E Original_G Original_Fraction
SD10_Status SD10_Rounds SD10_First_G SD10_E SD10_G SD10_Fraction Fraction_Delta
SD1_Status SD1_Rounds SD1_First_G SD1_E SD1_G SD1_Fraction Path_Change""".split()


def depth_summary(trait, rows):
    """Display sample-level medians by call class. Sample identities remain in Stage 11."""
    seen = set()
    grouped = defaultdict(list)
    for r in rows:
        key = r["QTL_ID"], r["Gene_ID"], r["Taxa"]
        if key in seen:
            raise ValueError("Duplicate gene/sample depth")
        seen.add(key)
        label = r["Hap_Group"]
        group = "COMMON_HOMOZYGOTES" if label.startswith("Hap_") else label
        grouped[key[0], key[1], group].append(r)
    for (q, g, label), values in grouped.items():
        row = dict(
            Trait=trait,
            QTL_ID=q,
            Gene_ID=g,
            Group=label,
            N=len(values),
            N_High_Depth=sum(r["High_Depth"] == "YES" for r in values),
            N_Flanks_Unobserved=sum(r["High_Depth"] == "NA" for r in values),
            Median_Call_Rate=median(float(r["Call_Rate"]) for r in values),
        )
        for key in ("Gene_DP", "Left_DP", "Right_DP"):
            obs = [float(r[key]) for r in values if r[key] != "NA"]
            if not all(math.isfinite(v) and v >= 0 for v in obs):
                raise ValueError("Invalid FORMAT/DP summary")
            row["N_" + key] = len(obs)
            row["Median_" + key] = median(obs) if obs else "NA"
            if key == "Gene_DP":
                row["N_Gene_Zero"] = obs.count(0)
        yield row


def scale_info(r, summary, n, seed):
    empty = dict(Fast3_Scale_Change="NA", Fast3_SD1="NA", Fast3_SD10="NA", Fast3_Fraction_Delta="NA")
    if summary["Fast3_Calibration"] == "DISABLED" and r is None:
        return empty
    if r is None or r["Decision"] != summary["Fast3_Null"]:
        raise ValueError("Scale probe and formal Fast3 decision disagree")
    if summary["Fast3_Calibration"] == "original" and r["Status"] == "NOT_RUN_ORIGINAL":
        return empty
    states = [r[k + "_Status"] for k in ("Original", "SD10", "SD1")]
    changed = "YES" if len(set(states)) > 1 else "NO"
    status = (
        "SCALE_SENSITIVE"
        if states[0] != states[1]
        else ("BOTH_CONVERGED" if states[0] == "CONVERGED" else "BOTH_UNRESOLVED")
    )
    if (
        int(r["N"]) != n
        or int(r["Seed"]) != seed
        or float(r["Target_SD"]) != 10
        or r["Status"] != status
        or r["Transform"] not in ("CENTERED", "RANK_INT")
        or r["Path_Change"] != changed
        or (r["Decision"].startswith("HE_") and summary["Fast3_Evidence"] != "DIAGNOSTIC_ONLY")
    ):
        raise ValueError("Fast3 scale provenance or status mismatch")
    for key in ("Original", "SD1", "SD10"):
        value = r[key + "_Fraction"]
        if r[key + "_Status"] == "CONVERGED":
            if not 0 <= float(value) <= 1:
                raise ValueError("Invalid scale estimate")
        elif value != "NA":
            raise ValueError("Failed AI path must have no variance fraction")
    delta = r["Fraction_Delta"]
    if status == "BOTH_CONVERGED":
        if not math.isclose(
            float(delta), float(r["SD10_Fraction"]) - float(r["Original_Fraction"]), abs_tol=1e-12
        ):
            raise ValueError("Fast3 fraction mismatch")
    elif delta != "NA":
        raise ValueError("Unresolved scale comparison")
    return dict(
        Fast3_Scale_Change=changed, Fast3_SD1=states[2], Fast3_SD10=states[1], Fast3_Fraction_Delta=delta
    )


def model_reviews(batch):
    expected = summarize(batch.master, batch.fast3_regions, batch.summaries)
    path = batch.out / f"AllTraits_Model_Sensitivity.{batch.tag}.tsv"
    fields, rows = table(path, COLUMNS)
    if fields != COLUMNS or rows != expected:
        raise ValueError("Stage 14 model comparison differs from the source evidence")
    return rows


def read_haplotypes(path, source, measured, pop):
    _, contrasts = table(
        path / "Top_Gene_Haplotype_Contrasts.tsv",
        ["QTL_ID", "Gene_ID", "N_Untyped_Pheno", "N_Typed_Pheno", "Hap_Test_Status", "QK_Net_Contrast_P"],
        source,
    )
    _, audit = table(path / "Haplotype_Missingness_Audit.tsv", SUMMARY, source)
    _, samples = table(path / "Haplotype_Depth_Diagnostics.tsv", SAMPLES, source)
    keys = {(r["QTL_ID"], r["Gene_ID"]): r for r in contrasts}
    expected, observed = set(), set()
    flagged = set()
    for r in audit:
        key = r["QTL_ID"], r["Gene_ID"]
        marker = (*key, r["Subset"], r["Stratum"])
        if marker in observed or key not in keys:
            raise ValueError("Unknown or duplicate diagnostic group")
        observed.add(marker)
        if r["Subset"] != "ALL":
            continue
        c = keys[key]
        untyped = int(c["N_Untyped_Pheno"])
        p = float(r["Full_Untyped_P"]) if r["Full_Untyped_P"] != "NA" else math.nan
        reason = review_reason(untyped, len(measured), p)
        same_p = r["QK_P"] == c["QK_Net_Contrast_P"] == "NA" or math.isclose(
            float(r["QK_P"]), float(c["QK_Net_Contrast_P"]), rel_tol=1e-12
        )
        if (
            reason != r["Trigger"]
            or r["Status"] != c["Hap_Test_Status"]
            or not same_p
            or int(r["N_Untyped"]) != untyped
            or int(r["N_Pheno"]) != len(measured)
            or int(r["N_QK"]) != int(c["N_Typed_Pheno"])
        ):
            raise ValueError("Diagnostic baseline does not reproduce Stage 11")
        if reason != "NONE":
            flagged.add(key)
    for key in keys:
        expected.add((*key, "ALL", "All"))
        if key in flagged:
            expected.add((*key, "HIGH_DEPTH", "All"))
            expected.update((*key, "SUBPOP", pop[s]) for s in measured)
    if expected != observed or any(r["Trigger"] == "NONE" for r in audit if r["Subset"] != "ALL"):
        raise ValueError("Incomplete sensitivity strata")
    ids = defaultdict(set)
    for r in samples:
        if r["Taxa"] not in measured or r["Subpop"] != pop[r["Taxa"]]:
            raise ValueError("Invalid diagnostic sample")
        ids[r["QTL_ID"], r["Gene_ID"]].add(r["Taxa"])
    if set(ids) != flagged or any(group != measured for group in ids.values()):
        raise ValueError("Incomplete pre-filter depth sample list")
    return audit, list(depth_summary(source["Source_Trait"], samples)), len(flagged)


def ld_review(path, source, master, groups):
    _, signals = table(path / "InterChr_LD_Supplement.tsv", LD_FIELDS, source)
    _, strata = table(path / "InterChr_LD_Subgroups.tsv", STRATA, source)
    if len(signals) != len(master):
        raise ValueError("Missing Stage 08 LD review")
    expected = set()
    for row, q in zip(signals, master, strict=True):
        if any(row[k] != q[k] for k in ("QTL_ID", "CHR", "Rep_SNP", "Evidence_Tier", "InterChr_LD_Status")):
            raise ValueError("LD review differs from the consensus signal")
        if row["Reference"] == "NONE":
            if row["Panel_r2"] != "NA" or row["Supplement_Status"] not in ("UNESTIMABLE", "NO_REFERENCE"):
                raise ValueError("Unmeasured LD marked as tested")
        else:
            if (
                row["Reference"] not in ("BONF", "P_EFF", "BACKGROUND")
                or row["Anchor_CHR"] == q["CHR"]
                or not 0 <= float(row["Panel_r2"]) <= 1
            ):
                raise ValueError("Invalid LD reference")
            expected.update((q["QTL_ID"], q["Rep_SNP"], row["Reference"], row["Anchor"], s) for s in groups)
    if len(strata) != len(expected) or expected != {tuple(r[k] for k in STRATA[:5]) for r in strata}:
        raise ValueError("Missing or misaligned within-group LD data")
    return signals, strata


def read_reviews(batch):
    """Load and cross-check the diagnostic tables once, before drawing any figure."""
    data = {"Model_Sensitivity": model_reviews(batch)}
    _, pairs = table(batch.phe / "Trait_Pairs.tsv", PAIR_FIELDS)
    _, cells = table(batch.phe / "Measurement_Review.tsv", CELL_FIELDS)
    if [(r["Trait_A"], r["Trait_B"]) for r in pairs] != list(combinations(batch.names, 2)) or any(
        r["Trait"] not in batch.names or r["Taxa"] not in batch.samples for r in cells
    ):
        raise ValueError("Stage 02 review does not match batch")
    data["Trait_Pairs"] = pairs
    by_cell = Counter(r["Trait"] for r in cells)
    by_trait = Counter(t for r in pairs if r["Review"] != "NONE" for t in (r["Trait_A"], r["Trait_B"]))
    for name in (
        "Fast3_Scale",
        "InterChr_LD",
        "InterChr_Subgroups",
        "Haplotype_Sensitivity",
        "Depth_Summary",
    ):
        data[name] = []
    for t in batch.names:
        source = source_labels(batch.cfg, t)
        stats = batch.audit["phenotype_qc_by_trait"][t]
        if stats["n_review_cells"] != by_cell[t] or stats["n_review_pairs"] != by_trait[t]:
            raise ValueError("Stage 02 review counts disagree")
        summary = batch.summaries[t]
        scale = None
        if batch.cfg["models"]["fast3_qtn"]:
            path = batch.out / "traits" / t / "Stage05_MultiLocus_GWAS/fast3_qtn/null_fit_scale_probe.tsv"
            fields = SCALE_FIELDS if summary["Fast3_Calibration"] == "full" else SCALE_FIELDS[:3]
            _, rows = table(path, fields, {"Trait": t})
            (scale,) = rows
            data["Fast3_Scale"].append({k: scale.get(k, "NA") for k in SCALE_FIELDS})
        info = scale_info(scale, summary, stats["n_valid"], batch.cfg["random_seed"])
        master = [r for r in batch.master if r["Trait"] == t]
        ld, sub = ld_review(batch.base(t) / "Stage08_Consensus", source, master, set(batch.groups.values()))
        measured = set(batch.values[t].dropna().index)
        haps, depth, total = read_haplotypes(
            batch.base(t) / "Stage11_Gene_Haplotype_Valid", source, measured, batch.groups
        )
        for name, items in (
            ("InterChr_LD", ld),
            ("InterChr_Subgroups", sub),
            ("Haplotype_Sensitivity", haps),
        ):
            data[name].extend(dict(r, Trait=t) for r in items)
        data["Depth_Summary"].extend(depth)
        summary.update(
            **info,
            Variance=stats["var_y"],
            Zeros=stats["n_zero"],
            Review_Cells=by_cell[t],
            Review_Pairs=by_trait[t],
            Missingness_Review=total,
            LD_Not_Tested=sum(r["InterChr_LD_Status"] == "LD_NOT_TESTED" for r in ld),
            LD_No_Reference=sum(r["Reference"] == "NONE" for r in ld),
            LD_High_Supplement=sum(
                r["Reference"] in ("P_EFF", "BACKGROUND") and r["Supplement_Status"] == "HIGH_LD" for r in ld
            ),
        )
    return data


def diagnostic_tables(data, traits):
    fields = dict(
        Model_Sensitivity=COLUMNS,
        Fast3_Scale=SCALE_FIELDS,
        InterChr_LD=["Trait", *LD_FIELDS],
        InterChr_Subgroups=["Trait", *STRATA],
        Haplotype_Sensitivity=["Trait", *SUMMARY],
        Depth_Summary=DEPTH_FIELDS,
    )
    tables = [(name, cols, [r for r in data[name] if r["Trait"] in traits]) for name, cols in fields.items()]
    pairs = [r for r in data["Trait_Pairs"] if r["Trait_A"] in traits and r["Trait_B"] in traits]
    return tables + [("Trait_Pairs", PAIR_FIELDS, pairs)]


def annotate(data, fields, rows, gene_field):
    """Keep every row. Attach sensitivity for its own signal and gene only."""
    model = {(r["Trait"], r["QTL_ID"]): r for r in data["Model_Sensitivity"]}
    ld = {(r["Trait"], r["QTL_ID"]): r for r in data["InterChr_LD"]}
    hap = {
        (r["Trait"], r["QTL_ID"], r["Gene_ID"]): r
        for r in data["Haplotype_Sensitivity"]
        if r["Subset"] == "ALL"
    }
    extra = """Strict_Tier Lower_If_Omitted Worst_Single_Omission Fixed_Without_Fast3
Rebuilt_Status Rebuilt_Overlap_Tiers Rebuilt_Same_Rep_Tier""".split()
    added = [
        *extra,
        "LD_Reference",
        "LD_Supplement_Status",
        "Missingness_Trigger",
        "N_Untyped",
        "Full_Untyped_P",
    ]
    result = []
    for r in rows:
        key = r["Trait"], r["QTL_ID"]
        flags = {k: model[key][k] for k in extra}
        h = hap.get((*key, r[gene_field]), {})
        result.append(
            dict(
                r,
                **flags,
                LD_Reference=ld[key]["Reference"],
                LD_Supplement_Status=ld[key]["Supplement_Status"],
                Missingness_Trigger=h.get("Trigger", "NA"),
                N_Untyped=h.get("N_Untyped", "NA"),
                Full_Untyped_P=h.get("Full_Untyped_P", "NA"),
            )
        )
    return [*fields, *added], result
