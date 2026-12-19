"""Source columns shared by the small per-trait QTL, candidate and contrast tables."""
import csv
from pathlib import Path


def source_labels(cfg, trait):
    if "output_dir" not in cfg:  # A standalone script can run without an initialized batch.
        return {}
    if trait not in cfg["traits"]["gwas_traits"]:
        raise ValueError(f"Unknown batch trait: {trait}")
    return {"Source_Batch": Path(cfg["output_dir"]).parent.name, "Source_Trait": trait}


def table(path, required, source=None):
    source = source or {}
    with open(path, encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not (set(required) | source.keys()) <= set(fields):
            raise ValueError(f"Incomplete or duplicate columns: {path}")
        rows = []
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed row: {path} line {reader.line_num}")
            if any(row[k] != value for k, value in source.items()):
                raise ValueError(f"Wrong source batch or trait: {path} line {reader.line_num}")
            rows.append(row)
    return fields, rows
