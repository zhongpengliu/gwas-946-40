#!/usr/bin/env python3
"""Stage 05: Parse Fast3VmrMLM result.xlsx (result.Q sheet) + midresult.csv -> standard TSV + audit JSON."""
from __future__ import annotations

import argparse
import csv
import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

NS = {
    "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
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


def read_xlsx_sheets(xlsx: Path):
    with zipfile.ZipFile(xlsx) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                ss.append("".join(t.text or "" for t in si.findall(".//m:t", NS)))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rel_map = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels.findall("pr:Relationship", NS)}
        out = {}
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
            out[name] = [[grid.get((r, c), "") for c in range(1, max_c + 1)] for r in range(1, max_r + 1)]
        return out


def pick_q_sheet(names):
    for n in names:
        k = re.sub(r"[\s_]+", "", n).lower()
        if k in ("result.q", "resultq") or k.endswith("result.q"):
            return n
    for n in names:
        if re.search(r"result.*\.?q$", n, re.I) or re.search(r"\bqtn\b", n, re.I):
            return n
    return names[0] if names else None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-manht", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()

    outdir = Path(args.outdir)
    mids = sorted(outdir.glob("*midresult*.csv")) + sorted(outdir.glob("*Mid*.csv"))
    xlsxs = sorted(outdir.glob("*result*.xlsx")) + sorted(outdir.glob("*Result*.xlsx"))
    if not mids or not xlsxs:
        raise SystemExit(f"FAST3_QTN_FAIL: missing midresult or xlsx in {outdir}")

    sheets = read_xlsx_sheets(xlsxs[0])
    qsheet = pick_q_sheet(list(sheets.keys()))
    rows = sheets.get(qsheet, []) if qsheet else []

    tmp_s = Path(args.out_sig + ".tmp")
    tmp_s.parent.mkdir(parents=True, exist_ok=True)
    n_sig = 0
    with tmp_s.open("w", encoding="utf-8") as fh:
        fh.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n")
        if rows:
            hdr = [str(h).strip() for h in rows[0]]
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
            i_bp = find("Position (bp)", "Marker position (bp)", "Position", "POS", "BP")
            i_eff = find("add", "QTN effect", "Effect")
            i_lod = find("LOD")
            i_p = find("P-value", "P.value", "pval", "P")
            i_a1 = find("A allele", "Allele")
            for row in rows[1:]:
                if i_snp is None or i_snp >= len(row) or not str(row[i_snp]).strip():
                    continue
                snp = str(row[i_snp]).strip()
                chrom = str(row[i_chr]).strip().replace("Chr", "").replace("chr", "") if i_chr is not None else ""
                bp = str(row[i_bp]).strip() if i_bp is not None else ""
                eff = str(row[i_eff]).strip() if i_eff is not None else "NA"
                lod = str(row[i_lod]).strip() if i_lod is not None else "NA"
                pval = str(row[i_p]).strip() if i_p is not None else "NA"
                a1 = str(row[i_a1]).strip() if i_a1 is not None else "NA"
                fh.write(f"{snp}\t{chrom}\t{bp}\t{a1}\tNA\t{eff}\tNA\t{pval}\t{lod}\tfast3_qtn\n")
                n_sig += 1
    tmp_s.replace(args.out_sig)

    tmp_m = Path(args.out_manht + ".tmp")
    n_mid = 0
    with mids[0].open(newline="", encoding="utf-8", errors="replace") as f, tmp_m.open("w", encoding="utf-8") as g:
        r = csv.DictReader(f)
        g.write("SNP\tCHR\tBP\tP\n")
        for row in r:
            snp = row.get("MarkerID") or row.get("SNP") or ""
            chrom = str(row.get("CHR") or row.get("Chromosome") or "").replace("Chr", "").replace("chr", "")
            pos = row.get("POS") or row.get("BP") or ""
            pv = row.get("pval") or row.get("P") or ""
            if snp and pos and pv:
                g.write(f"{snp}\t{chrom}\t{pos}\t{pv}\n")
                n_mid += 1
    tmp_m.replace(args.out_manht)

    audit = {
        "model": "fast3_qtn",
        "xlsx": str(xlsxs[0]),
        "sheets": {k: max(0, len(v) - 1) for k, v in sheets.items()},
        "selected_q_sheet": qsheet,
        "n_sig": n_sig,
        "n_midresult": n_mid,
    }
    tmp_a = Path(args.out_audit + ".tmp")
    tmp_a.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    tmp_a.replace(args.out_audit)
    print(f"[Stage05 fast3_qtn] sheet={qsheet} n_sig={n_sig} n_mid={n_mid}")


if __name__ == "__main__":
    main()
