"""Compare intervals after rebuilding consensus with the Fast3 QTN rows removed."""
import csv

from workflow.tables import table


FIELDS = ["QTL_ID", "Start", "End", "Rep_SNP", "Evidence_Tier", "QC_Flag"]
HEADER = ["Trait", "CHR", "Fast3_QTN", "Change", *FIELDS, *("Without_" + k for k in FIELDS)]


def write_fast3_sensitivity(filename, trait, full, control):
    """Map the two independently merged sets by genomic overlap, including splits."""
    overlaps = [[] for _ in full]
    multiplicity = [0] * len(control)
    for i, q in enumerate(full):
        for j, c in enumerate(control):
            if q["CHR"] == c["CHR"] and q["Start"] <= c["End"] and c["Start"] <= q["End"]:
                overlaps[i].append(j)
                multiplicity[j] += 1

    with open(filename, "w", newline="", encoding="utf-8") as fh:
        out = csv.writer(fh, delimiter="\t", lineterminator="\n")
        out.writerow(HEADER)

        def record(q, c, status):
            fast = "Yes" if "fast3_qtn" in q.get("CampB_Models", "").split(",") else "No"
            out.writerow([trait, (q or c)["CHR"], fast, status,
                          *(q.get(k, "NA") for k in FIELDS), *(c.get(k, "NA") for k in FIELDS)])

        for q, js in zip(full, overlaps):
            if not js:
                record(q, {}, "LOST")
            for j in js:
                c = control[j]
                if len(js) > 1 and multiplicity[j] > 1:
                    change = "REPARTITIONED"
                elif len(js) > 1:
                    change = "SPLIT"
                elif multiplicity[j] > 1:
                    change = "MERGED"
                elif any(q[k] != c[k] for k in FIELDS[1:]):
                    change = "CHANGED"
                else:
                    change = "UNCHANGED"
                record(q, c, change)
        for c, n in zip(control, multiplicity):
            if n == 0:
                record({}, c, "GAINED")


def read_sensitivity(path, trait, qtls):
    """Report counts of distinct primary regions, not counts of overlapping pairs."""
    _, rows = table(path, HEADER, {"Trait": trait})
    master = {q["QTL_ID"]:q for q in qtls}
    pairs, lost, changed, seen = set(), set(), set(), set()
    for row in rows:
        qid, other, change = row["QTL_ID"], row["Without_QTL_ID"], row["Change"]
        if ((qid,other) in pairs or (qid=="NA") != (change=="GAINED")
                or (other=="NA") != (change=="LOST") or change not in
                {"UNCHANGED","CHANGED","GAINED","LOST","SPLIT","MERGED","REPARTITIONED"}):
            raise ValueError(f"Invalid Fast3 sensitivity row for {trait} {qid}")
        pairs.add((qid,other))
        if qid=="NA":
            continue
        seen.add(qid)
        if qid not in master or any(master[qid][k] != row[k] for k in ["CHR", *FIELDS]):
            raise ValueError(f"Fast3 baseline differs from Stage08 for {trait} {qid}")
        if change=="LOST":
            lost.add(qid)
        elif change!="UNCHANGED":
            changed.add(qid)
    if set(master)!=seen:
        raise ValueError(f"Incomplete Fast3 comparison for {trait}")
    return rows, dict(Fast3_Lost=len(lost), Fast3_Changed=len(changed),
                      Fast3_Tier12_Affected=sum(master[q]["Evidence_Tier"]!="Tier 3" for q in lost|changed))
