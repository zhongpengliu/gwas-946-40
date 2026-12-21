"""Shared Stage 05 validation for model-specific output schemas and marker coordinates."""
from __future__ import annotations

import csv
from itertools import zip_longest
import json
import math
import re
from pathlib import Path


def one_file(paths, label):
    paths = sorted(p for p in paths if p.is_file())
    if len(paths) != 1:
        raise ValueError(f"Expected one {label}, found {len(paths)}: {paths[:4]}")
    return paths[0]


def normalize(value):
    return re.sub(r"[^a-z0-9#]", "", str(value).lower())


def column(header, *names, required=True):
    # Whole normalized names only. A substring search for 'P' matches 'Position'.
    accepted = {normalize(name) for name in names}
    indices = [i for i, name in enumerate(header) if normalize(name) in accepted]
    if len(indices) > 1 or (required and not indices):
        raise ValueError(f"Missing or ambiguous {names[0]} column in {header}")
    return indices[0] if indices else None


def marker_columns(header):
    return (column(header, "Marker", "MarkerID", "RS#", "SNP", "SNP ID", "rs", "Name"),
            column(header, "Chromosome", "CHR", "CHROM"),
            column(header, "Position (bp)", "Marker position (bp)", "Maker position (bp)",
                   "Marker position", "Position", "POS", "BP"))


def coordinate(chrom, pos):
    chrom = float(re.sub(r"^chr", "", chrom.strip(), flags=re.I))
    bp = float(pos)
    if not (chrom.is_integer() and 1 <= chrom <= 12 and bp.is_integer() and bp > 0):
        raise ValueError(f"Invalid rice marker coordinates: {chrom}, {pos}")
    return int(chrom), int(bp)


def invariant_markers(raw):
    """Only documented absence of within-trait variation may shorten a complete HD scan."""
    path = Path(raw) / "invariant.tsv"
    excluded = {}
    if not path.exists():
        return excluded  # the scan must then cover the complete panel
    with path.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames != ["SNP", "CHR", "BP", "N_Called", "N_Classes"]:
            raise ValueError("Unexpected HD exclusion table")
        for r in reader:
            snp, n, classes = r["SNP"], int(r["N_Called"]), int(r["N_Classes"])
            if not snp or snp in excluded or n < 0 or classes != int(n > 0):
                raise ValueError(f"Invalid HD exclusion for {snp}")
            excluded[snp] = coordinate(r["CHR"], r["BP"])
    return excluded


def check_panel(bim, expected):
    """Scan the panel once. Retain only selected markers, even on the full panel."""
    refs = {}
    count = 0
    with open(bim, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) != 6:
                raise ValueError(f"Malformed BIM row in {bim}")
            count += 1
            sid = parts[1]
            if sid not in expected:
                continue
            if sid in refs or coordinate(parts[0], parts[3]) != expected[sid]:
                raise ValueError(f"Duplicated or mismatched marker in {bim}: {sid}")
            if parts[4] == parts[5] or not set(parts[4:6]) <= set("ACGT"):
                raise ValueError(f"Invalid allele pair for {sid}")
            refs[sid] = (parts[4], parts[5])
    missing = expected.keys() - refs.keys()
    if not count or missing:
        raise ValueError(f"Missing panel or markers in {bim}: {sorted(missing)[:4]}")
    return count, refs


def number(value, *, optional=False):
    if optional and value.strip().upper() in ("NA", "", "NAN", "."):
        return None
    n = float(value)
    if not math.isfinite(n):
        raise ValueError(f"Non-finite statistic: {value}")
    return n


def write_audit(path, audit):
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def aligned_scan(reader, header, bim):
    """Fast3 and rMVP save a row per BIM marker, in order. Validate even unselected rows."""
    sid, ch, bp = marker_columns(header)
    seen = set()
    with open(bim, encoding="utf-8") as panel:
        for i, (row, line) in enumerate(zip_longest(reader, panel), 1):
            if row is None or line is None:
                raise ValueError(f"Scan and BIM differ in length at marker {i}")
            fields = line.split()
            if len(row) != len(header) or len(fields) != 6:
                raise ValueError(f"Malformed scan or BIM record at marker {i}")
            chrom, snp, _, pos, a1, a2 = fields
            if snp in seen or snp == ".":
                raise ValueError(f"Duplicate or missing BIM marker at {i}: {snp}")
            seen.add(snp)
            if row[sid].strip() != snp or coordinate(row[ch], row[bp]) != coordinate(chrom, pos):
                raise ValueError(f"Scan marker {i} disagrees with BIM: {snp}, {row[sid]}")
            if a1 == a2 or a1 not in {"A", "C", "G", "T"} or a2 not in {"A", "C", "G", "T"}:
                raise ValueError(f"Invalid BIM alleles for {snp}")
            yield row, (a1, a2)


def read_lod_hits(args, model, rows):
    """Final QTN calls require an explicit LOD, even if an optional P is available."""
    header = next(rows, [])
    sid, ch, bp = marker_columns(header)
    lod = column(header, "LOD", "LOD score", "QTN LOD", "QTN LOD score")
    p = column(header, "P-value", "pval", "P", "QTN P-value", required=False)
    eff = column(header, "add", "additive effect", "QTN effect", "Effect", "a", required=False)
    a1 = column(header, "A allele", "Allele", "A1", required=False)
    positions = {}
    selected = []
    n_below = 0
    for row in rows:
        if not any(value.strip() for value in row):
            continue
        marker = row[sid].strip()
        if not marker or marker in positions:
            raise ValueError(f"Missing or duplicate {model} marker: {marker!r}")
        chrom, pos = coordinate(row[ch], row[bp])
        positions[marker] = chrom, pos
        score = number(row[lod])
        if score < args.min_lod:
            n_below += 1
            continue
        pv = number(row[p], optional=True) if p is not None else None
        if pv is not None and not 0 <= pv <= 1:
            raise ValueError(f"Invalid P for {marker}: {pv}")
        allele = (row[a1].strip() or "NA") if a1 is not None else "NA"
        beta = (row[eff].strip() or "NA") if eff is not None else "NA"
        selected.append([marker, chrom, pos, allele, "NA", beta, "NA",
                         "NA" if pv is None else pv, score, model])

    return positions, selected, n_below


def write_lod_results(args, model, rows, intermediate, audit, *, eligible, reasons=()):
    no_qtn = audit.get("result_status") == "NO_QTN"
    if not math.isfinite(args.min_lod) or args.min_lod <= 0:
        raise ValueError("min_lod must be positive")
    if no_qtn:
        positions, selected, n_below = {}, [], 0
    else:
        positions, selected, n_below = read_lod_hits(args, model, rows)
    n_panel, _ = check_panel(args.bim, positions)
    # Retain raw estimates and the full diagnostic scan. Only eligible hits reach Stage08.
    held = [] if eligible else selected
    audit["n_withheld_lod"] = len(held)
    if not eligible:
        print(f"[Stage05 {model} WARN] Variance fit not usable. Withholding {len(selected)} LOD calls.")
        selected = []
    tmp_s = Path(args.out_sig + ".tmp")
    tmp_s.parent.mkdir(parents=True, exist_ok=True)
    with tmp_s.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow("SNP CHR BP A1 A2 BETA SE P STAT MODEL".split())
        writer.writerows(selected)
    tmp_m = Path(args.out_manht + ".tmp")
    n_mid = 0
    native = model == "fast3_qtn" and audit.get("calibration") == "full"
    filtered = 0
    with intermediate.open(newline="", encoding="utf-8-sig") as f, tmp_m.open("w", encoding="utf-8") as g:
        reader = csv.reader(f)
        header = next(reader, [])
        sid, ch, bp = marker_columns(header)
        aliases = ["pval", "P", "Pvalue", "-log10(P)", "-log10(P-value)"]
        if model == "blupmrllm":
            aliases.append("-log10(P) (BLUPmrMLM)")
        p = column(header, *aliases)
        if native:
            missing = column(header, "missingRate")
            freq = column(header, "Freq_Alt")
            wald = column(header, "Waldst")
        is_log = "log10" in header[p].lower()
        g.write("SNP\tCHR\tBP\tP\n")
        records = (row for row, _ in aligned_scan(reader, header, args.bim)) if model == "fast3_qtn" else reader
        for row in records:
            if not row:
                continue
            x = number(row[p], optional=native or not no_qtn)
            if native and x is None:
                # Serial Fast3 keeps filtered rows, with no Wald statistic or P value.
                rate = number(row[missing])
                af = number(row[freq], optional=True)
                if (not 0 <= rate <= 1 or not (rate > 0.15 or af in (0, 1))
                        or number(row[wald], optional=True) is not None or row[sid].strip() in positions):
                    raise ValueError(f"Unexplained missing or filtered Fast3 hit: {row[sid]}")
                filtered += 1
            if x is None:
                continue
            if x < 0 or (not is_log and x > 1):
                raise ValueError(f"Invalid intermediate statistic on line {reader.line_num}: {x}")
            pv = 10.0 ** (-x) if is_log else x
            chrom, pos = coordinate(row[ch], row[bp])
            g.write(f"{row[sid]}\t{chrom}\t{pos}\t{max(pv, 1e-300):.10e}\n")
            n_mid += 1
    if model == "fast3_qtn" and (not n_mid or ((native or no_qtn) and n_mid + filtered != n_panel)):
        raise ValueError("Incomplete Fast3 intermediate statistics")
    if model == "fast3_qtn":
        with args.out_withheld.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow("SNP CHR BP A1 A2 BETA SE P LOD MODEL Reason".split())
            writer.writerows([*row, ",".join(reasons)] for row in held)
    tmp_m.replace(args.out_manht)
    tmp_s.replace(args.out_sig)
    audit.update(model=model, n_sig=len(selected), min_lod=args.min_lod, n_below_lod=n_below,
                 panel_snps=n_panel, inter_csv=str(intermediate), n_manht=n_mid)
    if model == "fast3_qtn":
        audit["n_midresult"] = n_panel
        audit["screen_method"] = "native_serial_blocks" if native else "original_control"
        audit["n_screen_filtered"] = n_panel - n_mid
    write_audit(args.out_audit, audit)
    print(f"[Stage05 {model}] n_sig={len(selected)} n_manht={n_mid} below_lod={n_below}")
