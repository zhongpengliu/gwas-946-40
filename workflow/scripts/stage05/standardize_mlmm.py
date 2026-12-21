"""Convert the GAPIT extBIC scan to BIM order and retain selected Bonferroni hits."""

import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.gapit import hd_threshold
from stage05_io import coordinate, invariant_markers, number, write_audit


def selection(raw):
    # Reconstruct the path, including backward deletions. GAPIT chooses the first minimum.
    with (raw / "steps.tsv").open() as f:
        steps = list(csv.DictReader(f, delimiter="\t"))
    if not steps or steps[0]["step_"] != "fwd0":
        raise ValueError("Missing MLMM null step")
    best = min(steps, key=lambda r: number(r["extBIC"]))
    active = set()
    forward = max(int(r["ncof"]) for r in steps)
    names = [f"fwd{i}" for i in range(forward + 1)] + [f"bwd{i}" for i in range(forward + 1)]
    if not 1 <= forward <= 9 or [r["step_"] for r in steps] != names:
        raise ValueError("Incomplete MLMM step table")
    for row in steps:
        label, cof = row["step_"], row["cof"]
        if label not in ("fwd0", "bwd0"):
            if label.startswith("fwd") and cof.startswith("+"):
                active.add(cof[1:])
            elif label.startswith("bwd") and cof.startswith("-") and cof[1:] in active:
                active.remove(cof[1:])
            else:
                raise ValueError("Invalid MLMM addition or deletion")
        count = int(label[3:])
        expected = count if label.startswith("fwd") else forward - count
        if len(active) != expected or len(active) != int(row["ncof"]) or not 0 <= number(row["h2"]) <= 1:
            raise ValueError("MLMM step and model size disagree")
        if row is best:
            chosen = active.copy()
    with (raw / "selected.tsv").open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        selected = [r["SNP"] for r in reader]
        if reader.fieldnames != ["SNP"] or set(selected) != chosen or len(selected) != len(chosen):
            raise ValueError("Selected markers differ from the minimum extBIC step")
    return dict(
        selection="extBIC",
        best_step=best["step_"],
        n_selected=len(selected),
        selected=selected,
        null_h2=number(steps[0]["h2"]),
        max_forward=forward,
        search_limit_reached=forward == 9,
        optimum_at_limit=len(selected) == 9,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "bim", "qc-json", "out-sig", "out-manht", "out-audit"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--trait", required=True)
    a = p.parse_args()
    qc = json.loads(a.qc_json.read_text())
    threshold = hd_threshold(qc)
    best = selection(a.raw)
    selected = set(best["selected"])
    scores = {}
    with (a.raw / "mlmm.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            snp, pv = row["SNP"], number(row["pval"])
            if not snp or snp in scores or not 0 <= pv <= 1:
                raise ValueError("Duplicate or invalid MLMM scan row")
            scores[snp] = (pv, number(row["effect"]))
    n = len(scores)
    excluded = invariant_markers(a.raw)
    invariant = list(excluded)
    if (
        not n
        or n + len(excluded) != qc["panel_hd_snps"]
        or not selected <= scores.keys()
        or not excluded.keys().isdisjoint(scores)
    ):
        raise ValueError("MLMM marker count or selected identifiers disagree with HD panel")
    passing = [s for s, (pval, _) in scores.items() if pval < threshold]
    markers = []
    with a.bim.open() as panel, a.out_manht.open("w") as scan, a.out_sig.open("w") as sig:
        for out in (scan, sig):
            out.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n")
        for line in panel:
            chrom, snp, _, pos, a1, a2 = line.split()
            ch, bp = coordinate(chrom, pos)
            if snp in excluded:
                if excluded.pop(snp) != (ch, bp):
                    raise ValueError(f"HD exclusion coordinate mismatch at {snp}")
                continue
            if snp not in scores or a1 == a2 or {a1, a2} - set("ACGT"):
                raise ValueError(f"MLMM panel mismatch at {snp}")
            pv, beta = scores.pop(snp)
            record = f"{snp}\t{ch}\t{bp}\t{a1}\t{a2}\t{beta:.17g}\tNA\t{max(pv, 1e-300):.17g}\tNA\tmlmm\n"
            scan.write(record)
            if snp in selected and pv < threshold:
                sig.write(record)
                markers.append(snp)
    if scores or excluded:
        raise ValueError("MLMM scan contains markers absent from panel")
    write_audit(
        a.out_audit,
        dict(
            model="mlmm",
            trait=a.trait,
            **best,
            n_panel=qc["panel_hd_snps"],
            n_invariant=len(invariant),
            invariant_snps=invariant,
            n_reported=n,
            n_valid=n,
            n_passing_p=len(passing),
            passing_p=passing,
            n_sig=len(markers),
            sig_snps=markers,
            bonf_hd=threshold,
            kinship="Stage03",
            pca_external_cv=True,
        ),
    )


if __name__ == "__main__":
    main()
