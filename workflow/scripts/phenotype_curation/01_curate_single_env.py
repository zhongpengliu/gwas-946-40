import os
import re
import numpy as np
import pandas as pd

BASE = os.environ.get("PHENOTYPE_CURATION_DIR", "/public/home/liuzhongpeng/population_snp/Phenotype_curation")
RAW = os.path.join(BASE, "raw", "all-表型.xlsx")
VCF = os.path.join(BASE, "raw", "vcf_samples_946.txt")
OUT = os.path.join(BASE, "output")
SE = os.path.join(OUT, "single_env")
MB = os.path.join(OUT, "multienv_blup")
for d in [SE, MB, os.path.join(MB, "by_trait"), os.path.join(OUT, "gwas_ready")]:
    os.makedirs(d, exist_ok=True)

with open(VCF, encoding="utf-8") as fh:
    vcf = [line.strip() for line in fh if line.strip()]
if not vcf or len(vcf) != len(set(vcf)):
    raise ValueError("VCF sample list is empty or contains duplicate IDs")
df = pd.read_excel(RAW, sheet_name="Sheet1", header=1)
df = df.rename(columns={"Unnamed: 3": "亚种"})
df["Taxa"] = df["vcf名"].astype(str).str.strip()
df.loc[df["vcf名"].isna(), "Taxa"] = np.nan
meta_raw = ["编号", "vcf名", "品种名", "亚种", "Z编号", "Taxa"]
traits = [c for c in df.columns if c not in meta_raw]
traits = [str(c) for c in traits]
df.columns = [str(c) for c in df.columns]
sub = df[df["Taxa"].isin(set(vcf))].copy().set_index("Taxa").reindex(vcf)
sub.index.name = "Taxa"
if sub["编号"].isna().any():
    raise ValueError("VCF samples unmatched to phenotype metadata")
print("aligned samples:", len(sub))

# dictionary from Sheet2
s2 = pd.read_excel(RAW, sheet_name="Sheet2")
d = s2[["中文", "英文", "Unnamed: 9"]].dropna(subset=["中文"])
d = d[~d["中文"].astype(str).str.startswith("---")].copy()
d.columns = ["zh", "en", "abbr"]
d["abbr"] = d["abbr"].astype(str).str.replace("*", "", regex=False)
d.to_csv(os.path.join(OUT, "trait_dictionary_sheet2.csv"), index=False)

raw_d = {}
clean_d = {}
log = []


def add_log(taxa_idx, col, rawv, newv, rule):
    for t, r in zip(taxa_idx, rawv):
        log.append((t, col, r, newv, rule))


for c in traits:
    s_raw = sub[c]
    s = pd.to_numeric(s_raw, errors="coerce").replace([np.inf, -np.inf], np.nan)
    bad = s_raw.notna() & s.isna()
    if bad.any():
        add_log(s.index[bad], c, s_raw[bad].astype(str).tolist(), "NA", "A_non_numeric_to_NA")
    raw_d[c] = s
    clean_d[c] = s.copy()

raw_num = pd.DataFrame(raw_d, index=sub.index)
clean = pd.DataFrame(clean_d, index=sub.index)
subpop = sub["亚种"]


def pfx(c):
    return c.split("_")[0]


def sfx(c):
    return c.split("_")[-1]


derived = {"GTY", "GTN", "GZY", "GZN"}
zero_prefix = set("LC LK QLZ CKB LH ZG SC YCZG ECZG SSLS DSLS YXFN YXSS JYCD JYC JYKD JYK JYJD KYJD HYCD ZTCD ZFCD ZFNS CC NLqlz NLyxfn NLspad".split())


def csq_field(c):
    return pfx(c) == "CSQ" and sfx(c) not in derived


def apply(c, mask, rule):
    m = mask & clean[c].notna()
    if m.any():
        add_log(clean.index[m], c, clean.loc[m, c].tolist(), "NA", rule)
        clean.loc[m, c] = np.nan


# Rule B
for c in traits:
    if pfx(c) in zero_prefix or csq_field(c):
        apply(c, clean[c] == 0, "B_fake_zero_to_NA")

# Rule C
for c in traits:
    p = pfx(c)
    v = clean[c]
    R = "C_domain_bound_or_sentinel_to_NA"
    if c == "ECZG_24BeiJ":
        apply(c, v > 500, R)
    if c in ("JSL_24HuNan", "JSL_24BeiJ"):
        apply(c, v > 100, R)
    if c == "FYL_2018_Nanjing":
        apply(c, v > 100, R)
    if p == "SJW":
        apply(c, v > 9, R)
    if csq_field(c):
        apply(c, v < 35, R)
    if p == "ZG":
        apply(c, v < 30, R)
    if p == "SC":
        apply(c, v < 5, R)
    if p == "QLZ":
        apply(c, v < 5, R)
    if p in ("JYCD", "JYC"):
        apply(c, (v < 5) | (v > 100), R)
    if p in ("JYKD", "JYK"):
        apply(c, v > 6, R)
    if p == "JYJD":
        apply(c, v > 180, R)
    if p == "LK":
        apply(c, v > 10, R)
    if p == "LH":
        apply(c, v > 6, R)
    if p == "CKB":
        apply(c, v > 10, R)
    if c == "CSQ_2018_GZN":
        apply(c, v > 5, R)
    if c == "CSQ_2019_GTY":
        apply(c, v < -55, R)
    if c == "CSQ_2019_GZY":
        apply(c, v < -0.9, R)
    if c == "ZFCD_2018_Nanjing":
        apply(c, v > 5, R)
    if c == "ZTCD_2018_Nanjing":
        apply(c, v > 10, R)
    if c == "KYJD_2018_Nanjing":
        apply(c, v > 20, R)
    if c == "ZFCD_2018_Nanning":
        apply(c, v > 1500, R)

logdf = pd.DataFrame(log, columns=["Taxa", "trait", "raw_value", "cleaned_value", "rule"])
logdf.to_csv(os.path.join(OUT, "cleaning_audit_log.csv"), index=False)
print("cleaning log rows by rule:")
print(logdf["rule"].value_counts().to_string())

# summary
rows = []
tails = []
n = len(clean)
for c in traits:
    s = clean[c].dropna()
    nv = len(s)
    mr = round((n - nv) / n, 4)
    nraw = int(raw_num[c].notna().sum())
    ncl = nraw - nv
    mean_v = float(s.mean()) if nv else np.nan
    std_v = float(s.std()) if nv > 1 else np.nan
    cv = round(std_v / abs(mean_v) * 100, 2) if (nv > 1 and mean_v not in (0, np.nan) and mean_v != 0) else np.nan
    ntail = 0
    n_uniq = int(s.nunique())
    skew_v = round(float(s.skew()), 3) if nv > 2 else np.nan
    kurt_v = round(float(s.kurt()), 3) if nv > 3 else np.nan
    r2 = np.nan
    if nv > 2 and std_v > 0:
        # Use the same complete cases in both sums of squares.
        grp = subpop[s.index].dropna()
        paired = s.loc[grp.index]
        if len(paired) >= 3 and grp.nunique() >= 2 and paired.std() > 0:
            gm = paired.groupby(grp).transform("mean")
            r2 = round(float(((gm - paired.mean()) ** 2).sum() / ((paired - paired.mean()) ** 2).sum()), 4)
    if n_uniq <= 10:
        nadv = "Discrete_or_Ordinal"
    elif nv > 3 and (abs(skew_v) > 0.7 or abs(kurt_v) > 1.5):
        nadv = "Skewed_or_HeavyTail_CheckRankINT"
    else:
        nadv = "NearNormal_RawOK"
    if nv >= 10:
        q1, q3 = s.quantile(0.25), s.quantile(0.75)
        iqr = q3 - q1
        if iqr > 0:
            lo, hi = q1 - 4 * iqr, q3 + 4 * iqr
            mk = (clean[c] < lo) | (clean[c] > hi)
            ntail = int(mk.sum())
            for t, val in clean.loc[mk, c].items():
                tails.append((t, c, round(float(val), 4), round(float(lo), 4), round(float(hi), 4)))
    if mr <= 0.20:
        tier = "Tier1_miss<=20%"
    elif mr <= 0.50:
        tier = "Tier2_miss20-50%"
    else:
        tier = "Tier3_miss>50%"
    note = ""
    if c in ("JSL_24HuNan", "JSL_24BeiJ"):
        note = "unit_mismatch_suspect_exclude_BLUP"
    elif c == "ECZG_24BeiJ":
        note = "scale_shift_exclude_BLUP"
    elif pfx(c) in ("P6", "C5", "K85", "T1", "FS") and "_2018_" in c:
        note = "near_duplicate_of_other_2018_site"
    rows.append(dict(trait=c, prefix=pfx(c), tier=tier, n_valid_raw=nraw, n_valid_clean=nv,
                     n_cleaned_cells=ncl, missing_rate_clean=mr,
                     mean=round(mean_v, 4) if nv else np.nan, std=round(std_v, 4) if nv > 1 else np.nan,
                     cv_pct=cv, min=round(float(s.min()), 4) if nv else np.nan,
                     p50=round(float(s.median()), 4) if nv else np.nan,
                     max=round(float(s.max()), 4) if nv else np.nan,
                     post_clean_4iqr_tails=ntail, quality_note=note,
                     n_uniq=n_uniq, skew=skew_v, kurt=kurt_v, R2_subpop=r2, normality_advice=nadv))
summ = pd.DataFrame(rows)
summ.to_csv(os.path.join(OUT, "trait_summary_255_clean.csv"), index=False)
pd.DataFrame(tails, columns=["Taxa", "trait", "value", "low_4iqr", "high_4iqr"]).to_csv(
    os.path.join(OUT, "outlier_report_post_clean.csv"), index=False)

# metadata
meta = sub[["编号", "品种名", "亚种", "Z编号"]].copy()
meta["non_missing_traits_raw"] = raw_num.notna().sum(axis=1)
meta["non_missing_traits_clean"] = clean.notna().sum(axis=1)
meta.reset_index().to_csv(os.path.join(OUT, "sample_metadata_946.tsv"), sep="\t", index=False, na_rep="NA")
with open(os.path.join(OUT, "keep.samples.946.list"), "w", encoding="utf-8") as f:
    for t in vcf:
        f.write(t + "\n")


def wr(df_, name):
    df_.reset_index().to_csv(os.path.join(SE, name), sep="\t", index=False, na_rep="NA")


wr(clean, "phenotypes_946_all255_clean.tsv")
for tier, nm in [("Tier1_miss<=20%", "phenotypes_946_tier1_miss0_20_clean.tsv"),
                 ("Tier2_miss20-50%", "phenotypes_946_tier2_miss20_50_clean.tsv"),
                 ("Tier3_miss>50%", "phenotypes_946_tier3_miss50plus_clean.tsv")]:
    cols = summ.loc[summ["tier"] == tier, "trait"].tolist()
    wr(clean[cols], nm)
    print(tier, len(cols))

# family rules
tset = set(traits)


def sel(pred):
    return [c for c in traits if pred(c)]


fam = []


def addf(fid, inc, excl="", cat="", scale="raw", dup="FALSE", notes=""):
    inc = [c for c in inc if c in tset]
    suffix = "_zBLUP" if scale == "zscore" else "_BLUP"
    fam.append(dict(family_id=fid, output_col=fid + suffix, trait_category=cat, scale_mode=scale,
                    near_duplicate_warning=dup, included_traits=";".join(inc),
                    excluded_traits=excl, notes=notes))


field = sel(csq_field)
field = [c for c in field if sfx(c) not in ("YD", "YG")]
addf("CSQ_field_all", field, "YD/YG/GTY/GTN/GZY/GZN", "heading_date")
addf("CSQ_field_lowmidlat", [c for c in field if c not in ("CSQ_2018_Shenyang", "CSQ_2019_Shenyang", "CSQ_24HeiLJ")],
     "Shenyang;HeiLJ", "heading_date", notes="drop high-latitude sites")
addf("CSQ_YD_YG", ["CSQ_2018_YD", "CSQ_2018_YG", "CSQ_2019_YD", "CSQ_2019_YG"], cat="heading_date_treatment")
addf("CSQ_GTY", ["CSQ_2018_GTY", "CSQ_2019_GTY"], cat="photothermal_derived")
addf("CSQ_GZY", ["CSQ_2018_GZY", "CSQ_2019_GZY"], cat="photothermal_derived")
for p in ["LC", "LK", "QLZ", "CKB", "LH", "ZG", "SC", "YXFN", "YXSS", "YCZG"]:
    addf(p, sel(lambda c, p=p: pfx(c) == p), cat="agronomic")
addf("ECZG", [c for c in sel(lambda c: pfx(c) == "ECZG") if c != "ECZG_24BeiJ"], "ECZG_24BeiJ", "agronomic")
for p in ["SSLS", "DSLS"]:
    addf(p, sel(lambda c, p=p: pfx(c) == p), cat="agronomic")
addf("JSL", ["JSL_24GuangXi", "JSL_24JiangXi", "JSL_24HeiLJ"], "JSL_24HuNan;JSL_24BeiJ", "agronomic")
addf("CC", sel(lambda c: pfx(c) == "CC"), cat="agronomic")
addf("JYCD", sel(lambda c: pfx(c) in ("JYCD", "JYC")), cat="leaf_shape")
addf("JYKD", sel(lambda c: pfx(c) in ("JYKD", "JYK")), cat="leaf_shape")
addf("JYJD", sel(lambda c: pfx(c) == "JYJD"), cat="leaf_shape")
for p in ["HYCD", "ZTCD", "ZFCD"]:
    addf(p, sel(lambda c, p=p: pfx(c) == p), cat="floral_organ", scale="zscore")
for p in ["DLL", "SLL", "KYJD"]:
    addf(p, sel(lambda c, p=p: pfx(c) == p), cat="other")
addf("MWB", sel(lambda c: pfx(c).startswith("MWB")), cat="disease")
addf("YWB", sel(lambda c: pfx(c) == "YWB"), cat="disease")
addf("SJW", ["SJW_24SiChuan", "SJW_24JiangXi", "SJW_24HeiLJ"], cat="disease")
addf("NLfyl", sel(lambda c: pfx(c) == "NLfyl"), cat="other", dup="TRUE",
     notes="near duplicate overlap r=0.987 (78 exact matches); use NLfyl_22LiaoNing single env")
for p in ["P6", "C5", "K85", "T1", "FS"]:
    addf(p, [p + "_2018_Beijing", p + "_2018_Hainan"], cat="disease_race", dup="TRUE",
         notes="near duplicate columns r>0.996")
fr = pd.DataFrame(fam)
fr.to_csv(os.path.join(MB, "trait_family_rules.csv"), index=False)
print("families:", len(fr))
for _, r in fr.iterrows():
    print(r["family_id"], len(r["included_traits"].split(";")))
