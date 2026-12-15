#!/usr/bin/env python3
"""Stage 06: Explicitly inspect all workbook XML sheets of Fast3 QEI result.xlsx & export standardized TSV + audit JSON."""
from __future__ import annotations

import argparse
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


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--out-hits", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()

    outdir = Path(args.outdir)
    xlsxs = sorted(outdir.glob("*result*.xlsx")) + sorted(outdir.glob("*Result*.xlsx"))
    if not xlsxs:
        raise SystemExit(f"FAST3_QEI_FAIL: no *result*.xlsx in {outdir}")

    sheets = read_all_sheets(xlsxs[0])
    sheet_stats = {}
    records = []

    for sname, rows in sheets.items():
        n_rows = max(0, len(rows) - 1) if rows else 0
        hdr = [str(h).strip() for h in rows[0]] if rows else []
        sheet_stats[sname] = {"n_rows": n_rows, "header": hdr}
        if n_rows == 0:
            continue
        lower = {h.lower(): i for i, h in enumerate(hdr)}

        def find(*cands):
            for c in cands:
                if c.lower() in lower:
                    return lower[c.lower()]
            for h, i in lower.items():
                for c in cands:
                    if c.lower() in h:
                        return i
            return None

        i_snp = find("Marker", "RS#", "SNP", "MarkerID")
        i_chr = find("Chromosome", "CHR")
        i_bp = find("Position (bp)", "Position", "POS", "BP")
        i_eff = find("add", "Effect", "QEI")
        i_lod = find("LOD")
        i_p = find("P-value", "P.value", "pval", "P")
        i_sig = find("significance", "Sig")
        i_a1 = find("A allele", "Allele")
        for row in rows[1:]:
            if i_snp is None or i_snp >= len(row) or not str(row[i_snp]).strip():
                continue
            snp = str(row[i_snp]).strip()
            chrom = str(row[i_chr]).strip().replace("Chr", "").replace("chr", "") if i_chr is not None else ""
            bp = str(row[i_bp]).strip() if i_bp is not None else ""
            eff = str(row[i_eff]).strip() if i_eff is not None else "NA"
            lod = str(row[i_lod]).strip() if i_lod is not None else "NA"
            pv = str(row[i_p]).strip() if i_p is not None else "NA"
            sig = str(row[i_sig]).strip() if i_sig is not None else "NA"
            a1 = str(row[i_a1]).strip() if i_a1 is not None else "NA"
            is_qei_sheet = "qei" in sname.lower() or "qe" in sname.lower() or "lod (qei)" in " ".join(hdr).lower()
            records.append((snp, chrom, bp, a1, "NA", eff, "NA", pv, lod, f"fast3_qei:{sname}", sname, sig, "QEI_Sheet" if is_qei_sheet else "Joint_Main_Sheet"))

    tmp_h = Path(args.out_hits + ".tmp")
    tmp_h.parent.mkdir(parents=True, exist_ok=True)
    with tmp_h.open("w", encoding="utf-8") as fh:
        fh.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\tSHEET\tSIGNIFICANCE\tCLASS\n")
        for r in records:
            fh.write("\t".join(map(str, r)) + "\n")
    tmp_h.replace(args.out_hits)

    audit = {"model": "fast3_qei", "xlsx": str(xlsxs[0]), "sheets": sheet_stats, "total_exported_rows": len(records)}
    tmp_a = Path(args.out_audit + ".tmp")
    tmp_a.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp_a.replace(args.out_audit)
    print(f"[Stage06 fast3_qei] exported={len(records)} sheets={list(sheet_stats.keys())}")


if __name__ == "__main__":
    main()
