"""Optional trait labels, material identifiers and genomic references are independent inputs."""
import re
import tempfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

from workflow.scripts.downstream.integrate_known_genes_and_candidates import (
    category_matches_known_traits, load_and_clean_known_genes,
)
from workflow.tables import table


def by_key(path, key, columns=()):
    if not path:
        return {}
    _, rows = table(path, [key, *columns])
    result = {r[key]: r for r in rows}
    if not result or len(result) != len(rows) or any(not k.strip() for k in result):
        raise ValueError(f"Expected unique nonempty {key} in {path}")
    return result


def catalog(path):
    if path and path.suffix.lower() == ".xlsx":
        with tempfile.TemporaryDirectory() as work:
            result, _, _ = load_and_clean_known_genes(path, Path(work)/"catalog.tsv")
        if not result:
            raise ValueError(f"No MSU gene records found in {path}")
    else:
        result = by_key(path, "MSUID", ["Known_Symbol", "Known_Traits", "CHR", "Start", "Stop"])
    # Only import catalog fields. Never merge arbitrary columns into the association record.
    fields = "MSUID Known_Symbol Known_Traits CHR Start Stop RAPID Known_Annotation_CN RiceData_URL".split()
    result = {gid: {k: row.get(k, "") for k in fields} for gid, row in result.items()}
    for gene in result.values():
        coords = [gene[k] for k in ("CHR", "Start", "Stop")]
        if any(coords) and not all(coords):
            raise ValueError(f"Incomplete gene coordinates for {gene['MSUID']}")
        if all(coords):
            from .genome import LENGTH
            c, start, end = (int(gene[k]) for k in ("CHR", "Start", "Stop"))
            if not (1 <= c <= 12 and 1 <= start <= end <= LENGTH[c]):
                raise ValueError(f"Invalid gene coordinates for {gene['MSUID']}")
            gene.update(CHR=c, Start=start, Stop=end)
    return result


def aliases(gene):
    names = re.split(r"[;|；,，]", gene.get("Known_Symbol") or "")
    return [s.strip() for s in names if s.strip() and s.strip() != "-"] or [gene["MSUID"]]


def short_symbol(gene):
    return aliases(gene)[0]


class Atlas:
    def __init__(self, opts, samples, groups):
        self.opts = opts
        self.meta = by_key(opts.trait_meta, "Trait")
        self.directions = {}
        for t in opts.traits:
            direction = self.meta.get(t, {}).get("Direction", "").strip().lower()
            explicit = "higher" if t in opts.higher else "lower" if t in opts.lower else ""
            if direction not in ("", "lower", "higher", "increasing") or (explicit and direction and explicit != direction):
                raise ValueError(f"Invalid or conflicting direction for {t}")
            self.directions[t] = explicit or direction or "increasing"
        info = by_key(opts.sample_info, "Taxa")
        if info and set(samples)-info.keys():
            raise ValueError("Some FAM IDs are missing from sample_info")
        self.samples = pd.DataFrame(index=pd.Index(samples, name="Taxa"))
        for key in ("Name", "Code", "Subspecies"):
            self.samples[key] = [info.get(s, {}).get(key, "") or "" for s in samples]
        self.samples["Subpop"] = [groups[s] for s in samples]
        self.has_subspecies = self.samples.Subspecies.ne("").any()
        self.known = {} if opts.no_known_genes else catalog(opts.known_genes)
        self.by_chr = defaultdict(list)
        for gene in self.known.values():
            if all(gene[k] for k in ("CHR", "Start", "Stop")):
                self.by_chr[gene["CHR"]].append(gene)

    def direction(self, t):
        return self.directions[t]

    def is_direction_declared(self, t):
        return self.directions[t] in ("higher", "lower")

    def title(self, t):
        label = self.meta.get(t, {}).get("Label")
        return f"{t}  ·  {label}" if label and label != t else t

    def family(self, t):
        return self.meta.get(t, {}).get("Family") or t

    def near(self, q, flank=50_000):
        lo, hi = int(q["Start"])-flank, int(q["End"])+flank
        return [g for g in self.by_chr[int(q["CHR"])] if g["Stop"] >= lo and g["Start"] <= hi]

    def matches(self, t, gene):
        category = self.meta.get(t, {}).get("Category", "")
        traits = gene["Known_Traits"]
        return bool(category) and (category in re.split(r"\s*[;；]\s*", traits)
                                   or category_matches_known_traits(category, traits))

    def symbols(self, q, bp):
        trait = q["Trait"]
        restrict = self.meta.get(trait, {}).get("Category") and not self.opts.all_known_genes
        hits = sorted(self.near(q), key=lambda g: (not self.matches(trait, g),
                      abs((g["Start"]+g["Stop"])//2-bp), g["MSUID"]))
        names = dict.fromkeys(symbol for g in hits for symbol in aliases(g))
        shown = dict.fromkeys(short_symbol(g) for g in hits if not restrict or self.matches(trait, g))
        return "; ".join(shown), "; ".join(names)
