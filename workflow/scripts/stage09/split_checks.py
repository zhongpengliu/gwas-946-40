"""Report reciprocal GEMMA checks for LD-separated signals. Never change tiers."""
import csv
from collections import defaultdict
from pathlib import Path

from workflow.tables import table

FIELDS = """CHR Parent_Start Parent_End Condition_QTL Condition_Tier Condition_SNP
Target_QTL Target_Tier Target_SNP N_Pheno GEMMA_P Conditional_P Status""".split()


def split_pairs(qtls, tiers):
    """Check both directions if a physical parent has at least one eligible child."""
    groups = defaultdict(list)
    for q in qtls:
        if q.get("Signal_Status") == "SPLIT_LOW_LD":
            groups[q["CHR"], int(q["Parent_Start"]), int(q["Parent_End"])].append(q)
    peers = {}
    for (_, start, end), rows in groups.items():
        rows.sort(key=lambda r: int(r["Start"]))
        previous = start - 1
        for i, q in enumerate(rows, 1):
            lo, hi = int(q["Start"]), int(q["End"])
            if (not previous < lo <= int(q["Rep_BP"]) <= hi <= end or len(rows) < 2
                    or int(q["Signal_Index"]) != i or int(q["Signal_Count"]) != len(rows)):
                raise ValueError(f"Overlapping or incomplete split at {q['QTL_ID']}")
            previous = hi
        if any(r["Evidence_Tier"] in tiers for r in rows):
            for q in rows:
                peers[q["QTL_ID"]] = [r for r in rows if r is not q]
    return peers


def pair_key(q, target, n):
    return [q["CHR"], q["Parent_Start"], q["Parent_End"], q["QTL_ID"], q["Evidence_Tier"],
            q["Rep_SNP"], target["QTL_ID"], target["Evidence_Tier"], target["Rep_SNP"], str(n)]


def read_split(path, qtls, tiers, n):
    """Match both directions to the actual local intervals before including them in Stage15."""
    _, rows = table(path, FIELDS)
    peers = split_pairs(qtls, tiers)
    expected = [pair_key(q, r, n) for q in qtls for r in peers.get(q["QTL_ID"], [])]
    if [[row[k] for k in FIELDS[:10]] for row in rows] != expected:
        raise ValueError(f"Conditional signal pairs differ from Stage08 or sample counts: {path}")
    for row in rows:
        p, c = row["GEMMA_P"], row["Conditional_P"]
        status = "NOT_ESTIMABLE" if c == "NA" else "BASELINE_MISSING" if p == "NA" else "OK"
        if status != row["Status"] or any(v != "NA" and not 0 <= float(v) <= 1 for v in (p, c)):
            raise ValueError(f"Invalid split-signal result: {path}")
    return rows


def write_split(path, qtls, peers, base, results, n):
    """Each row compares the very same target SNP before and after conditioning."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for q in qtls:
            qid = q["QTL_ID"]
            for other in peers.get(qid, []):
                snp = other["Rep_SNP"]
                p = base.get(snp)
                conditional = results[qid].get(snp)
                status = ("NOT_ESTIMABLE" if conditional is None else
                          "BASELINE_MISSING" if p is None else "OK")
                writer.writerow([*pair_key(q, other, n),
                                 p if p is not None else "NA", conditional if conditional is not None else "NA", status])
    tmp.replace(path)
