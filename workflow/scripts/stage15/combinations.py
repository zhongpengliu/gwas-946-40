"""Exploratory marker combinations. An explicit plan is needed to pool traits or add OLS tests."""
import math
import re

import numpy as np
import pandas as pd
from scipy import stats

from workflow.tables import table
from .peaks import p_order
from .materials import material_calls
from .style import INK, TEAL, boxes, display_p, empty, fit_line, plt, save, write_tsv


def fit_effect(y, x, covariates):
    """Conditional marker dosage effect on complete observations with a two-sided t test."""
    data = np.column_stack([y, x, *covariates])
    data = data[np.isfinite(data).all(axis=1)]
    n = len(data)
    design = np.column_stack([np.ones(n), data[:, 1:]])
    result = dict(N=n, DF=n-design.shape[1], Status="INSUFFICIENT_DATA",
                  Beta="NA", SE="NA", P="NA", Lower95="NA", Upper95="NA", Legacy_SE="NA", Legacy_P="NA")
    if result["DF"] <= 0:
        return result
    beta, _, rank, _ = np.linalg.lstsq(design, data[:, 0], rcond=None)
    if rank < design.shape[1]:
        result["Status"] = "ALIASED"
        return result
    residual = data[:, 0]-design@beta
    error = np.linalg.norm(residual)
    # A perfect fit has no estimable standard error. Test this relative to the response scale.
    tolerance = np.finfo(float).eps * max(design.shape) * np.linalg.norm(data[:, 0])
    if error <= tolerance or np.ptp(data[:, 0]) == 0:
        result["Status"] = "NO_RESIDUAL_VARIATION"
        return result
    # Full-rank OLS. Use the design directly to avoid squaring its condition number.
    sigma = error/math.sqrt(result["DF"])
    se = sigma*np.linalg.norm(np.linalg.pinv(design, rcond=0.)[1])
    if not math.isfinite(se) or se <= 0:
        result["Status"] = "INVALID_STANDARD_ERROR"
        return result
    delta = stats.t.ppf(.975, result["DF"])*se
    p = 2*stats.t.sf(abs(beta[1]/se), result["DF"])
    # Retain the historical targeted analysis for comparison. Its absolute floor depends on units.
    legacy = math.sqrt(max(1.e-12, sigma**2*np.linalg.pinv(design.T@design)[1, 1]))
    old_p = 2*stats.t.sf(abs(beta[1]/legacy), result["DF"])
    return dict(result, Status="OK", Beta=beta[1], SE=se, P=p, Lower95=beta[1]-delta, Upper95=beta[1]+delta,
                Legacy_SE=legacy, Legacy_P=old_p)


def stack_count(dosages, targets):
    """Only complete genotypes have a defined count of target homozygotes."""
    score = (dosages == np.asarray(targets)[:, None]).sum(axis=0, dtype=float)
    score[~np.isfinite(dosages).all(axis=0)] = np.nan
    return score


def population_coordinates(batch):
    folder = batch.panel/"Stage03_StructureLD"
    full = folder/"covariates/plink_PCA.eigenvec"
    if full.is_file():
        pcs = pd.read_csv(full, sep=r"\s+", header=None, dtype={0: str, 1: str},
                          keep_default_na=False).set_index(1).iloc[:, 1:6]
    else:
        fixed = pd.read_csv(folder/"covariates/pca_covariates.tsv", sep="\t",
                            dtype={"IID": str}, keep_default_na=False).set_index("IID")
        names = [f"PC{i}" for i in range(1, 6) if f"PC{i}" in fixed]
        if not names:
            raise ValueError("No PC columns for conditional marker comparisons")
        pcs = fixed[names]
    groups = pd.read_csv(folder/"admixture/sample_subpop.tsv", sep="\t", dtype={"Sample": str},
                         keep_default_na=False).set_index("Sample")
    qs = [k for k in groups if re.fullmatch(r"Q\d+", k)]
    qs = sorted(qs, key=lambda k: int(k[1:]))[:-1][:5]
    if not pcs.index.is_unique or set(pcs.index) != set(batch.samples):
        raise ValueError("PCs do not match the sample panel")
    values = pcs.join(groups[qs]).loc[batch.samples].to_numpy(dtype=float).T
    if not np.isfinite(values).all():
        raise ValueError("Missing PC or ancestry covariate")
    return list(values), pcs.shape[1], len(qs)


def plans(opts):
    if not opts.marker_plan:
        return {}
    _, rows = table(opts.marker_plan, ["Group", "Traits", "Role", "SNP", "Allele"])
    groups = {}
    for r in rows:
        key, role = r["Group"], r["Role"]
        ts = [t.strip() for t in r["Traits"].split(",")]
        if (not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_-]{0,79}", key)
                or role not in ("test", "adjust", "stack") or not set(ts) <= set(opts.traits)
                or len(ts) != len(set(ts)) or not r["SNP"]):
            raise ValueError(f"Invalid marker plan record: {r}")
        group = groups.setdefault(key, dict(traits=ts, test={}, adjust={}, stack={}))
        allele = r["Allele"]
        if (group["traits"] != ts or r["SNP"] in group[role] or allele not in ("A", "C", "G", "T", "")
                or (role == "stack" and not allele) or (role == "test" and allele)):
            raise ValueError(f"Repeated marker or incompatible trait/allele selection: {r}")
        group[role][r["SNP"]] = allele
    if not groups:
        raise ValueError("Marker plan has no records")
    for key, g in groups.items():
        if (not g["stack"] and not g["test"]) or (g["adjust"] and not g["test"]) or g["adjust"].keys() & g["test"].keys():
            raise ValueError(f"Expected distinct targets and covariates in {key}")
    return groups


def automatic_groups(batch, atlas, panel, qtls):
    """Illustrate the three best physically spaced loci separately for each phenotype."""
    groups = {}
    for t in atlas.opts.traits:
        y = batch.values[t].to_numpy()
        group = dict(traits=[t], test={}, adjust={}, stack={})
        selected = []
        for r in sorted((r for r in qtls if r["Trait"] == t), key=lambda r: p_order(r["Min_P"])):
            c, pos = int(r["CHR"]), int(r["Rep_BP"])
            if any(c == k and abs(pos-p) < 1_000_000 for k, p in selected):
                continue
            sid = r["Rep_SNP"]
            i = panel.index(sid, c, pos)
            g = panel.dosages([i])[0]
            a, b = [y[np.isfinite(y) & (g == val)] for val in (2., 0.)]
            if not len(a) or not len(b):
                continue
            use_a = a.mean() <= b.mean() if atlas.direction(t) == "lower" else a.mean() >= b.mean()
            group["stack"][sid] = panel.a1[i] if use_a else panel.a2[i]
            selected.append((c, pos))
            if len(selected) == 3:
                break
        groups[t] = group
    return groups


def forest(rows, group, notes, opts, folder):
    for start in range(0, len(rows), 22):
        part = rows[start:start+22]
        fig, ax = plt.subplots(figsize=(8.8, max(2.7, len(part)*.305)))
        ax.axvline(0, color=INK, lw=.85, ls="--")
        for j, r in enumerate(part):
            if r["Status"] != "OK":
                ax.text(.98, j, r["Status"], transform=ax.get_yaxis_transform(), ha="right", fontsize=7.2)
            else:
                ax.errorbar(r["Beta"], j, xerr=r["Upper95"]-r["Beta"], color=TEAL, fmt="o",
                            capsize=3, markersize=4)
        ax.set_yticks(range(len(part)), [f"{r['Trait']}    {r['SNP']} [{r['A1']}]    n={r['N']}" for r in part], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("OLS slope per BIM A1 copy with 95% confidence interval")
        ax.set_title(f"{group}    ·    Conditional effects    ·    {notes}", fontsize=10)
        save(fig, folder/f"Conditional_OLS_{start//22+1:02d}", opts)


def marker_tests(group, spec, batch, panel, opts, ix, gt, folder):
    axes, npcs, nqs = population_coordinates(batch)
    covars = [gt[s] for s in spec["adjust"]]+axes
    show = np.ones(len(batch.samples), dtype=bool)
    for snp, allele in spec["adjust"].items():
        if allele:
            show &= gt[snp] == (2 if allele == panel.a1[ix[snp]] else 0)
    rows, strata = [], []
    labels = np.array([batch.groups[s] for s in batch.samples])
    for snp in spec["test"]:
        for t in spec["traits"]:
            y = batch.values[t].to_numpy()
            rows.append(dict(Trait=t, SNP=snp, A1=panel.a1[ix[snp]], PCs=npcs, Qs=nqs,
                             Adjusted_Markers=",".join(spec["adjust"]), **fit_effect(y, gt[snp], covars)))
            names, vectors = [], []
            for label in sorted(set(labels)):
                a, b = [y[show & (labels == label) & (gt[snp] == k) & np.isfinite(y)] for k in (0, 2)]
                valid = min(len(a), len(b)) >= 4
                p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue if valid else "NA"
                strata.append(dict(Trait=t, SNP=snp, Group=label, N_A2A2=len(a), N_A1A1=len(b), Unadjusted_P=p))
                if valid:
                    names.extend([f"{label}\n{al}/{al}" for al in (panel.a2[ix[snp]], panel.a1[ix[snp]])])
                    vectors.extend([a, b])
            if vectors:
                fig, ax = plt.subplots(figsize=(max(6, len(vectors)*.9), 3.6))
                boxes(ax, names, vectors, batch.cfg["random_seed"], [INK, TEAL])
                ax.set_title(f"{t}    ·    {snp}    ·    Within selected background and ancestry group", fontsize=9)
                ax.set_ylabel("Phenotype")
                save(fig, folder/f"Strata_{len(rows):03d}", opts)
    write_tsv(folder/"OLS.tsv", list(rows[0]), rows)
    write_tsv(folder/"Strata.tsv", list(strata[0]), strata)
    notes = f"{len(spec['adjust'])} markers, {npcs} PCs and {nqs} ancestry covariates"
    forest(rows, group, notes, opts, folder)


def haplotype_counts(frame, snps, traits):
    """Unphased multilocus genotypes. Never infer a crossover from a genotype combination."""
    subset = frame[["GT:"+s for s in snps]]
    complete = subset.ne("NA").all(axis=1)
    if not complete.any():
        return []
    groups = subset.loc[complete].agg(" | ".join, axis=1)
    rows = []
    for marker_class, members in frame.loc[complete].groupby(groups):
        for t in traits:
            values = members["Trait:"+t].dropna()
            rows.append(dict(Genotypes=marker_class, Called=len(members), Trait=t, N_Trait=len(values),
                             Mean=values.mean() if len(values) else "NA",
                             Median=values.median() if len(values) else "NA"))
    return rows


def stack_axis(ax, name, counts, y, loci, pooled, seed):
    labels, data = [], []
    for k in range(loci+1):
        v = y[(counts == k) & np.isfinite(y)]
        if len(v):
            labels.append(str(k))
            data.append(v)
    p = stats.kruskal(*data).pvalue if len(data) > 1 and np.ptp(np.concatenate(data)) else None
    if data:
        boxes(ax, labels, data, seed)
        fit_line(ax.set_title(f"{name}    ·    Kruskal–Wallis P={display_p(p)}", fontsize=10),ax.bbox.width*.98)
        ax.set(xlabel=f"Target homozygotes among {loci} loci", ylabel="Phenotype" if not pooled
               else "Mean of selected traits")
    else:
        empty(ax, "No complete observations")


def combinations(batch, atlas, panel, qtls, dest, marker_groups):
    opts = atlas.opts
    selected = marker_groups or automatic_groups(batch, atlas, panel, qtls)
    manifest, stacks = [], {}
    for name, spec in selected.items():
        folder = dest/name
        ix = {s: panel.index(s) for k in ("stack", "test", "adjust") for s in spec[k]}
        if not ix:
            manifest.append(dict(Group=name, Traits=name, Role="NO_ELIGIBLE_LOCI"))
            continue
        gt = dict(zip(ix, panel.dosages(list(ix.values()))))
        for k in ("stack", "test", "adjust"):
            for snp, al in spec[k].items():
                if al and al not in (panel.a1[ix[snp]], panel.a2[ix[snp]]):
                    raise ValueError(f"Unknown allele {al} at {snp}")
                manifest.append(dict(Group=name, Traits=",".join(spec["traits"]), SNP=snp, Role=k, Allele=al,
                                     A1=panel.a1[ix[snp]], A2=panel.a2[ix[snp]]))
        folder.mkdir(parents=True,exist_ok=True)
        calls = material_calls(atlas.samples,batch.values[spec["traits"]],panel,gt)
        calls.to_csv(folder/"Material_Genotypes.tsv",sep="\t",mode="x",na_rep="NA")
        write_tsv(folder/"Genotype_Classes.tsv","Genotypes Called Trait N_Trait Mean Median".split(),
                  haplotype_counts(calls, list(ix), spec["traits"]))
        if spec["test"]:
            marker_tests(name, spec, batch, panel, opts, ix, gt, folder)
        if not spec["stack"]:
            continue
        chosen = spec["stack"]
        targets = [2 if al == panel.a1[ix[s]] else 0 for s, al in chosen.items()]
        counts = stack_count(np.array([gt[s] for s in chosen]), targets)
        values = batch.values[spec["traits"]]
        y = values.mean(axis=1, skipna=False).to_numpy()
        stacks[name] = (counts,y,len(chosen),values.shape[1]>1,batch.cfg["random_seed"])
        fig, ax = plt.subplots(figsize=(6,3.7))
        stack_axis(ax,name,*stacks[name])
        save(fig, folder/"Stacking", opts)
        frame = pd.DataFrame({"Taxa": batch.samples, "N_Target_Hom": counts, "Phenotype": y})
        frame.to_csv(folder/"Counts.tsv", sep="\t", index=False, mode="x", na_rep="NA")
    write_tsv(dest/"Marker_Groups.tsv", "Group Traits Role SNP Allele A1 A2".split(), manifest)
    return stacks
