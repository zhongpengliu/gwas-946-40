#!/usr/bin/env python3
"""Stage 06: Explicitly inspect all workbook XML sheets of Fast3 QEI result.xlsx & export standardized TSV + audit JSON."""
from __future__ import annotations

import argparse
import csv
import math
import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

NS = {
    "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "pr": "http://schemas.openxmlformats.org/package/2006/relationships",
}


def _col_row(ref: str):
    m = re.match(r"([A-Z]+)(\d+)", ref)
    if not m:
        return 0, 0
    col = 0
    for ch in m.group(1):
        col = col * 26 + (ord(ch) - 64)
    return col, int(m.group(2))


def read_all_sheets(xlsx: Path):
    with zipfile.ZipFile(xlsx) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                ss.append("".join(t.text or "" for t in si.findall(".//m:t", NS)))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rel_map = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels.findall("pr:Relationship", NS)}
        sheets = {}
        for sh in wb.findall("m:sheets/m:sheet", NS):
            name = sh.attrib.get("name", "")
            rid = sh.attrib.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            tgt = rel_map.get(rid, "")
            path = ("xl/" + tgt.lstrip("/")).replace("xl/xl/", "xl/")
            if path not in z.namelist():
                continue
            sroot = ET.fromstring(z.read(path))
            grid = {}
            max_r = max_c = 0
            for c in sroot.findall(".//m:sheetData/m:row/m:c", NS):
                col, row = _col_row(c.attrib.get("r", ""))
                max_r, max_c = max(max_r, row), max(max_c, col)
                t = c.attrib.get("t", "")
                if t == "inlineStr":
                    val = "".join(x.text or "" for x in c.findall(".//m:t", NS))
                else:
                    v = c.find("m:v", NS)
                    raw = v.text if v is not None and v.text is not None else ""
                    val = ss[int(raw)] if (t == "s" and raw.isdigit() and int(raw) < len(ss)) else raw
                grid[(row, col)] = val
            sheets[name] = [[grid.get((r, c), "") for c in range(1, max_c + 1)] for r in range(1, max_r + 1)]
        return sheets


def normalize(value):
    return re.sub(r"[^a-z0-9]+", "", value.lower())


def extract(sheets, min_lod):
    """Do not substitute main-effect statistics for a missing interaction."""
    stats, records = {}, []
    recognized = False
    for sheet, rows in sheets.items():
        if not rows:
            continue
        header = [str(x).strip() for x in rows[0]]
        stats[sheet] = {"header": header, "n_rows": len(rows) - 1}
        columns = [normalize(v) for v in header]

        def col(*aliases):
            for alias in aliases:
                if alias in columns:
                    if columns.count(alias) > 1:
                        raise ValueError(f"ambiguous {alias} in {sheet}")
                    return columns.index(alias)
            return None

        # Dedicated QEI sheets may use plain LOD and Significance headings.
        # Joint sheets must identify both statistics explicitly as QEI.
        dedicated = bool(re.search(r"(?:^|[^a-z])qei?s?(?:$|[^a-z])", sheet, re.I))
        lod = col("lodqei", "qeilod", "lodscoreqei", "qeilodscore")
        sig = col("significanceqei", "qeisignificance", "sigqei", "qeisig")
        pv = col("pvalueqei", "qeipvalue", "pqei", "qeip")
        if dedicated:
            if lod is None:
                lod = col("lod", "lodscore")
            if sig is None:
                sig = col("significance", "sig")
            if pv is None:
                pv = col("pvalue", "pval", "p")
        if not dedicated and lod is None:
            continue
        snp, chrom, bp = col("marker", "rs", "snp", "markerid"), col("chromosome", "chr"), col("positionbp", "position", "pos", "bp")
        if None in (snp, chrom, bp, lod, sig):
            raise ValueError(f"{sheet}: require marker, chromosome, position, QEI LOD and explicit significance")
        recognized = True
        for line, row in enumerate(rows[1:], 2):
            if not any(str(x).strip() for x in row):
                continue
            marker = row[snp].strip()
            chromosome = int(re.sub("^chr", "", row[chrom].strip().lower()))
            pos = float(row[bp])
            if not marker or not 1 <= chromosome <= 12 or pos < 1 or not pos.is_integer():
                raise ValueError(f"{sheet}:{line}: invalid marker or position")
            significance = row[sig].strip()
            score = float(row[lod])
            if not math.isfinite(score):
                raise ValueError(f"{sheet}:{line}: invalid LOD")
            p = row[pv].strip() if pv is not None else "NA"
            if p.lower() in ("", "na", "nan"):
                p = "NA"
            elif not 0 <= float(p) <= 1:
                raise ValueError(f"{sheet}:{line}: invalid P")
            supported = (significance.lower() in {"yes", "true", "significant", "sig", "*", "**", "***"}
                         and score >= min_lod and (p == "NA" or float(p) < 0.05))
            records.append((marker, chromosome, int(pos), p, score, sheet, significance, supported))
    if not recognized:
        raise ValueError("no recognizable QEI result sheet")
    return stats, records


def validate_markers(records, bim):
    wanted = {r[0] for r in records}
    found = {}
    with bim.open(encoding="utf-8") as fh:
        for line in fh:
            chrom, snp, _, bp, _, _ = line.split()
            if snp in wanted:
                if snp in found:
                    raise ValueError(f"duplicate BIM marker {snp}")
                found[snp] = (int(re.sub("^chr", "", chrom.lower())), int(bp))
    for marker, chrom, bp, *_ in records:
        if found.get(marker) != (chrom, bp):
            raise ValueError(f"QEI marker mismatch {marker}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--bim", type=Path, required=True)
    p.add_argument("--target-trait", required=True)
    p.add_argument("--min-lod", type=float, required=True)
    p.add_argument("--out-hits", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()
    if not math.isfinite(args.min_lod) or args.min_lod <= 0 or not args.target_trait.strip():
        p.error("invalid QEI LOD threshold or target")
    xlsxs = [path for path in args.outdir.glob("*.xlsx") if "result" in path.name.lower()]
    if len(xlsxs) != 1:
        p.error(f"expected one QEI result workbook, found {xlsxs}")
    stats, records = extract(read_all_sheets(xlsxs[0]), args.min_lod)
    validate_markers(records, args.bim)
    tmp_h = Path(args.out_hits + ".tmp")
    tmp_h.parent.mkdir(parents=True, exist_ok=True)
    with tmp_h.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow("SNP CHR BP A1 A2 BETA SE P STAT MODEL SHEET SIGNIFICANCE CLASS Target_Trait QEI_Supported".split())
        for marker, chrom, bp, pv, score, sheet, sig, ok in records:
            w.writerow([marker, chrom, bp, "NA", "NA", "NA", "NA", pv, score, f"fast3_qei:{sheet}",
                        sheet, sig or "NA", "QEI_Sheet", args.target_trait, "Yes" if ok else "No"])
    tmp_h.replace(args.out_hits)
    audit = {"model": "fast3_qei", "xlsx": str(xlsxs[0]), "sheets": stats,
             "total_exported_rows": len(records), "n_supported": sum(r[-1] for r in records),
             "min_lod": args.min_lod, "target_trait": args.target_trait}
    tmp_a = Path(args.out_audit + ".tmp")
    tmp_a.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp_a.replace(args.out_audit)
    print(f"[Stage06 fast3_qei] exported={len(records)} supported={audit['n_supported']}")


if __name__ == "__main__":
    main()
