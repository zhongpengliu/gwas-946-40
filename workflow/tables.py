"""Source columns shared by the small per-trait QTL, candidate and contrast tables."""
import csv
from pathlib import Path


def source_labels(cfg, trait):
    if "output_dir" not in cfg:  # A standalone script can run without an initialized batch.
        return {}
    if trait not in cfg["traits"]["gwas_traits"]:
        raise ValueError(f"Unknown batch trait: {trait}")
    return {"Source_Batch": Path(cfg["output_dir"]).parent.name, "Source_Trait": trait}


def gene_labels(source, mode):
    """Candidate tables from initialized batches also identify the fine-mapping input."""
    return dict(source, SuSiE_Input=mode) if source and mode else source


def trait_metadata(path, selected=()):
    """Use one schema at init and when reading an independently supplied Stage15 table."""
    if not path:
        return {}
    headers, rows = table(path, ["Trait"])
    unknown = set(headers) - {"Trait", "Label", "Category", "Direction", "Family"}
    if unknown:
        raise ValueError(f"Unexpected --trait-meta columns {sorted(unknown)}. Use Trait, Label, Category, Direction, Family")
    result = {}
    for row in rows:
        trait = row["Trait"]
        if not trait or trait.strip() != trait or trait in result:
            raise ValueError(f"Expected unique nonempty Trait without outer whitespace in {path}: {trait!r}")
        direction = row.get("Direction", "")
        if direction != direction.strip() or direction.lower() not in ("", "lower", "higher", "increasing"):
            raise ValueError(f"Invalid Direction for {trait} in {path}: {direction!r}")
        result[trait] = row
    missing = [t for t in selected if t not in result]
    if missing or not result:
        raise ValueError(f"Selected batch traits missing from {path}: {missing}. Check --trait-meta.")
    return result


def table(path, required, source=None):
    source = source or {}
    with open(path, encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not (set(required) | source.keys()) <= set(fields):
            raise ValueError(f"Incomplete or duplicate columns: {path}")
        rows = []
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed row: {path} line {reader.line_num}")
            for key, value in source.items():
                if row[key] != value:
                    raise ValueError(f"Wrong source {key}: {path} line {reader.line_num}")
            rows.append(row)
    return fields, rows
