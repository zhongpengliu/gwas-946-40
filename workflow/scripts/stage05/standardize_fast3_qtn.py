#!/usr/bin/env python3
"""Stage 05: Parse Fast3VmrMLM result.xlsx (result.Q sheet) + midresult.csv -> standard TSV + audit JSON."""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

from stage05_io import one_file, write_lod_results

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.fast3 import NOTICES, diagnostic_message, exclusion_reasons, fit_notes, null_message, null_record, pilot_notes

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
    matches = [name for name in names if re.fullmatch(
        r"(?:result[._ ]?q|(?:result[._ ]?)?qtn)", name.strip(), re.I)]
    if len(matches) != 1:
        raise ValueError(f"Expected one QTN result sheet, found {matches} in {names}")
    return matches[0]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--fit-log", type=Path)
    p.add_argument("--calibration", choices=("original","full"), default="original")
    p.add_argument("--trait", help="Expected phenotype in the Fast3 filenames")
    p.add_argument("--bim", required=True)
    p.add_argument("--min-lod", required=True, type=float)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-withheld", type=Path, help="Diagnostic LOD calls excluded from Stage08")
    p.add_argument("--out-manht", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()
    mid = one_file((p for p in args.outdir.glob("*.csv") if "mid" in p.name.lower()),
                   "Fast3 intermediate CSV")
    xlsx = one_file((p for p in args.outdir.glob("*.xlsx") if "result" in p.name.lower()),
                    "Fast3 result workbook")
    sheets = read_xlsx_sheets(xlsx)
    qsheet = pick_q_sheet(list(sheets))
    notes = fit_notes(args.fit_log)
    # Fast3 3.0 writes a completely blank sheet only for some no-QTN fits.
    # The workflow checks the R exit code before invoking this parser.
    rows = sheets[qsheet]
    empty = not rows or not any(any(cell.strip() for cell in row) for row in rows)
    trait = args.trait or xlsx.stem.removesuffix("_result")
    if (args.trait or empty) and (xlsx.name != f"{trait}_result.xlsx" or mid.name != f"{trait}_midresult.csv"):
        raise ValueError("Fast3 workbook and scan must match the selected trait")
    log = args.fit_log.read_text(encoding="utf-8", errors="replace") if args.fit_log else ""
    lines = log.splitlines()
    calibration = []
    history = []
    null_fit = {"decision": "NATIVE_CONTROL"}
    if (args.calibration == "full") != ("FAST3_FULL_CALIBRATION" in lines):
        raise ValueError("Fast3 mode differs from the calibration log")
    if args.calibration == "full":
        with (args.outdir / "null_fit.tsv").open() as stream:
            history = list(csv.DictReader(stream, delimiter="\t"))
        null_fit = null_record(history, notes)
        if [line.split()[1] for line in lines if line.startswith("FAST3_NULL ")] != [null_fit["decision"]]:
            raise ValueError("Fast3 null-model log and history disagree")
        with (args.outdir / "calibration.tsv").open() as stream:
            calibration = list(csv.DictReader(stream, delimiter="\t"))
        if not calibration or len({row["Class"] for row in calibration}) != len(calibration):
            raise ValueError("Missing or duplicate Fast3 calibration classes")
        for row in calibration:
            if (row["Class"] not in {"2", "3"} or not 0 < int(row["Used"]) <= int(row["Eligible"])
                    or not all(math.isfinite(float(row[k])) for k in ("A", "D", "AD"))
                    or float(row["A"]) <= 0 or (row["Class"] == "3" and float(row["D"]) <= 0)):
                raise ValueError(f"Invalid Fast3 calibration row: {row}")
    calls = [(i, match[1]) for i, line in enumerate(lines)
             if (match := re.fullmatch(r"\s*No QTN is detected in\s+(\S+)\s+trait!\s*", line))]
    if empty or calls:
        if (len(calls) != 1 or calls[0][1] != trait or calls[0][0] >= lines.index("FAST3_QTN_DONE")
                or any(any(cell.strip() for cell in row) for row in rows[1:])):
            raise ValueError("Fast3 workbook and no-QTN completion do not agree")
    reasons = exclusion_reasons(notes)
    if args.out_withheld is None:
        args.out_withheld = Path(args.out_sig).with_name("fast3_qtn.withheld.tsv")
    audit = {
        "evidence": "DIAGNOSTIC_ONLY" if reasons else "ELIGIBLE",
        "result_status": "NO_QTN" if empty else "TABLE",
        "fit_notes": notes,
        "null_fit": null_fit,
        "null_history": history,
        "calibration": args.calibration,
        "calibration_rows": calibration,
        "pilot_notes": pilot_notes(args.fit_log),
        "xlsx": str(xlsx),
        "sheets": {k: max(0, len(v) - 1) for k, v in sheets.items()},
        "selected_q_sheet": qsheet,
    }
    write_lod_results(args, "fast3_qtn", iter(rows), mid, audit, eligible=not reasons, reasons=reasons)
    print(f"[Fast3] trait={trait} evidence={audit['evidence']} n_sig={audit['n_sig']} "
          f"n_withheld_lod={audit['n_withheld_lod']}")
    print(f"[Fast3] {null_message(null_fit)}")
    for note in notes:
        if note in NOTICES:
            print(f"[Fast3] {note} {NOTICES[note]}")
    if reasons:
        print(f"[Fast3] {diagnostic_message(audit['n_withheld_lod'])}")


if __name__ == "__main__":
    main()
