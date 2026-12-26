"""Validate stage 10 window coverage against the frozen stage 08 coordinates."""
import csv
from pathlib import Path


def interval_map(windows):
    result = {w["name"]: f"Chr{int(w['chrom']):02d}:{w['start']}-{w['end']}" for w in windows}
    if len(result) != len(windows):
        raise ValueError("Duplicate RicePilaf window")
    return result


def window_qc(path, win_to_qtl, intervals=None, top_n=None):
    audit = {}
    with Path(path).open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {"name", "QTL_ID", "interval", "Reference_Genes", "Scored_Genes", "Top_Genes", "Status"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Incomplete RicePilaf window QC header")
        for row in reader:
            name = row["name"]
            if (name in audit or win_to_qtl.get(name) != row["QTL_ID"] or
                    (intervals is not None and intervals[name] != row["interval"])):
                raise ValueError(f"RicePilaf window QC disagrees with Stage 08: {name}")
            expected, scored, selected = (int(row[k]) for k in ("Reference_Genes", "Scored_Genes", "Top_Genes"))
            empty = row["Status"] == "NO_REFERENCE_GENES" and expected == scored == selected == 0
            complete = (row["Status"] == "SCORED" and 0 < selected <= scored == expected
                        and (top_n is None or selected == min(top_n, scored)))
            if not (empty or complete):
                raise ValueError(f"Inconsistent RicePilaf window QC: {name}")
            audit[name] = row
    if audit.keys() != win_to_qtl.keys():
        raise ValueError("Incomplete RicePilaf window QC")
    return audit
