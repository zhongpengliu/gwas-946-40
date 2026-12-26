"""Raw VCF genotype and sample-depth handling shared by Stage 09 and Stage 11."""
import math
import re
import subprocess


def has_format_dp(prefix, vcf):
    # When FORMAT/DP is undeclared, bcftools [%DP] can silently print INFO/DP
    # for every accession. Check the header before constructing the query.
    header = subprocess.run([*prefix, "bcftools", "view", "-h", vcf],
                            stdout=subprocess.PIPE, text=True, check=True).stdout
    if not re.search(r"^##FORMAT=<ID=GT,", header, re.M):
        raise ValueError("VCF must declare FORMAT/GT")
    return bool(re.search(r"^##FORMAT=<ID=DP,", header, re.M))


def parse_depth(value):
    if value == ".":
        return None
    if not value.isascii() or not value.isdigit():
        raise ValueError(f"Invalid FORMAT/DP: {value!r}")
    return int(value)


def region_calls(prefix, vcf, region, iids, has_dp, *, expected_id=None):
    """Return exact diploid calls, depths at called sites and site count."""
    dp = "%DP" if has_dp else "."
    fmt = "%POS\t%REF\t%ALT[\t%SAMPLE=%GT:" + dp + "]\n"
    if expected_id is not None:
        fmt = "%ID\t" + fmt
    cmd = [*prefix, "bcftools", "query", "-s", ",".join(iids), "-r", region, "-f", fmt, vcf]
    rows = subprocess.run(cmd, stdout=subprocess.PIPE, text=True, check=True).stdout.splitlines()
    if expected_id is not None:
        rows = [row.partition("\t")[2] for row in rows if row.partition("\t")[0] == expected_id]
    calls = {iid: [] for iid in iids}
    depths = {iid: [] for iid in iids}
    dosage = {"0/0": "0", "0/1": "H", "1/0": "H", "1/1": "2"}
    for line in rows:
        fields = line.split("\t")
        if len(fields) != 3 + len(iids):
            raise ValueError(f"Incomplete bcftools sample list for {region}")
        seen = set()
        for cell in fields[3:]:
            iid, rest = cell.split("=", 1)
            if iid not in calls or iid in seen:
                raise ValueError(f"Unknown or duplicate bcftools sample {iid!r} for {region}")
            seen.add(iid)
            gt, value = rest.split(":", 1)
            code = dosage.get(gt.replace("|", "/"), ".")
            calls[iid].append(code)
            if code != ".":
                dp_value = parse_depth(value) if has_dp else None
                if dp_value is not None:
                    depths[iid].append(dp_value)
    return calls, depths, len(rows)


def call_group(calls, depths, miss_cut, dp_cut):
    """Classify using GT missingness and mean FORMAT/DP over called sites."""
    if not 0 <= miss_cut <= 1 or not math.isfinite(dp_cut) or dp_cut < 0:
        raise ValueError("Invalid sample missingness or depth cutoff")
    n_missing = calls.count(".")
    n_called = len(calls) - n_missing
    if not calls:
        return "No_Variants"
    if not n_called or n_missing / len(calls) > miss_cut:
        return "Untyped"
    if dp_cut > 0:
        if len(depths) != n_called:
            return "Depth_Missing"
        if sum(depths) / n_called < dp_cut:
            return "Untyped"
    if "H" in calls:
        return "Heterozygous"
    if n_missing:
        return "Partial_Missing"
    return "Hap_" + "".join(calls)


def depth_means(lines, ids):
    """Mean FORMAT/DP at recorded variant positions, including zero regardless of GT."""
    totals = {s:[0,0] for s in ids}
    for line in lines:
        cells = line.rstrip("\n").split("\t")[1:]
        if len(cells)!=len(totals):
            raise ValueError("Incomplete sample depths")
        seen = set()
        for cell in cells:
            sample,raw = cell.rsplit("=",1)
            if sample in seen or sample not in totals:
                raise ValueError("Duplicate or unknown depth sample")
            seen.add(sample)
            dp = parse_depth(raw)
            if dp is not None:
                totals[sample][0] += 1
                totals[sample][1] += dp
    return {s:(n,total/n if n else None) for s,(n,total) in totals.items()}


def interval_depth(prefix, vcf, chrom, start, end, ids):
    """Do not substitute site INFO/DP or treat unrecorded bases as zero coverage."""
    if end < start:
        return depth_means([],ids)
    cmd = [*prefix, "bcftools", "query", "-s", ",".join(ids), "--regions-overlap", "0",
           "-r", f"{chrom}:{start}-{end}",
           "-f", "%POS[\t%SAMPLE=%DP]\n", vcf]
    return depth_means(subprocess.run(cmd, stdout=subprocess.PIPE, text=True, check=True).stdout.splitlines(),ids)
