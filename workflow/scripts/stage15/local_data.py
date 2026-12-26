from workflow.genome_meta import canonical_gene_id, parse_rice_chrom
"""Validated inputs for regional figures. Keep each posterior attached to its own QTL and window."""
from collections import defaultdict
import csv
from dataclasses import dataclass
from pathlib import Path
import re
from urllib.parse import unquote

import numpy as np

from workflow.scripts.stage11.gene_triangulation import read_susie
from workflow.tables import gene_labels, source_labels, table
from .annotations import short_symbol
from .genome import LENGTH
from .peaks import KEYS


GENE_FIELDS = "Role Gene_ID Known_Symbol CHR Start End Strand Dist_to_Lead_kb Is_TE Note Primary_Transcript Transcript_Count SnpEff_Coverage SnpEff_Source".split()
VARIANT_FIELDS = "Gene_ID CHR BP SNP REF ALT Impact Effect Change Transcript Transcript_Role Distance_From_Anchor_BP".split()


def select_lead(bp, p, center):
    valid = np.flatnonzero(np.isfinite(p))
    if not len(valid):
        return None
    core = valid[np.abs(bp[valid]-center) <= 50_000]
    idx = core if len(core) else valid
    return int(idx[np.argmin(p[idx])])


@dataclass(frozen=True)
class LocusTarget:
    chrom: int
    center: int
    kb: int
    qid: str
    label: str
    model_snp: str = ""

    def peaks(self, snp, bp, p, anchor):
        """Indices in the displayed window. A manual coordinate has no mandated model SNP."""
        local = select_lead(bp, p, self.center)
        if not self.model_snp:
            return local, local, None
        found = np.flatnonzero((snp == self.model_snp) & (bp == self.center) & np.isfinite(p))
        if len(found) != 1:
            raise ValueError(f"Model peak missing from local window: {self.model_snp}")
        model = int(found[0])
        return (model if anchor == "model" else local), local, model


def target_loci(t, peaks, opts):
    ordered = sorted((r for r in peaks if r["Status"] == "OK"),
                     key=lambda r: (r["QC_Flag"] != "PASS", KEYS.index(r["Plot_Tier_Key"]),
                                    -r["Model_Peak_mlogP"], r["QTL_ID"]))
    auto = ordered if opts.all_loci else ordered[:opts.auto_top_loci]
    targets = [LocusTarget(int(r["CHR"]), r["Model_Peak_BP"], opts.window_kb,
                           r["QTL_ID"], r["Plot_Tier_Key"], r["Model_Peak_SNP"])
               for r in auto]
    for request in opts.loci:
        trait, c, bp, kb = request
        if t != trait:
            continue
        if bp > LENGTH[c]:
            raise ValueError(f"Position beyond reference chromosome {c}: {bp}")
        matches = [r["QTL_ID"] for r in peaks if int(r["CHR"]) == c and int(r["Start"]) <= bp <= int(r["End"])]
        qid = matches[0] if len(matches) == 1 else ""
        targets.append(LocusTarget(c, bp, kb, qid, opts.locus_labels.get(request, "Custom")))
    return targets


def gene_models(gff, windows, wanted=(), chrom_map=None):
    """Read gene, transcript and exon records for requested intervals. Resolve exon Parent IDs."""
    by_chr = defaultdict(list)
    for c, lo, hi in windows:
        by_chr[c].append((lo, hi))
    regions = {}
    for c, spans in by_chr.items():
        merged = []
        for lo, hi in sorted(spans):
            if not merged or lo > merged[-1][1]:
                merged.append([lo, hi])
            else:
                merged[-1][1] = max(hi, merged[-1][1])
        regions[c] = merged
    genes, parents = {}, {}
    with Path(gff).open(encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip().split("\t")
            if len(cols) < 9 or cols[2] not in ("gene", "mRNA", "transcript", "exon"):
                continue
            c = parse_rice_chrom(cols[0], chrom_map)
            if c is None or (not wanted and c not in regions):
                continue
            left, right = int(cols[3]), int(cols[4])
            raw = dict(v.split("=", 1) for v in cols[8].split(";") if "=" in v)
            raw_id = raw.get("ID")
            gid = canonical_gene_id(raw_id) if cols[2] == "gene" else raw_id
            parent_gene = canonical_gene_id(raw.get("Parent", "")) if cols[2] in ("mRNA", "transcript") else ""
            if cols[2] == "gene":
                if gid not in wanted and not any(left <= hi and right >= lo for lo, hi in regions.get(c, ())):
                    continue
                if not gid or gid in genes:
                    raise ValueError(f"Invalid or duplicate gene in GFF3: {raw_id}")
                note = unquote(raw.get("Note", "") or raw.get("Description", ""))
                te = bool(re.search(r"transpos|retroelement|retroviral", note, re.I))
                genes[gid] = dict(Gene_ID=gid, CHR=c, Start=left, End=right, Strand=cols[6],
                                  Note=note, Is_TE=te, exons=set(), transcripts={})
            elif cols[2] in ("mRNA", "transcript") and parent_gene in genes:
                if not gid or gid in parents:
                    raise ValueError(f"Invalid or duplicate transcript ID: {gid}")
                parents[gid] = parent_gene
                genes[parent_gene]["transcripts"][gid] = set()
            elif cols[2] == "exon":
                for transcript in raw.get("Parent", "").split(","):
                    gene = parents.get(transcript) or canonical_gene_id(transcript)
                    if gene in genes:
                        genes[gene]["exons"].add((left, right))
                        if transcript in parents:
                            genes[gene]["transcripts"][transcript].add((left,right))
    for gene in genes.values():
        gene["exons"] = sorted(gene["exons"])
        transcripts = gene.pop("transcripts")
        primary = next((tx for tx in transcripts if tx.endswith(".1")), next(iter(transcripts), ""))
        gene["Primary_Transcript"] = primary or "NA"
        gene["Transcript_Count"] = len(transcripts)
        gene["primary_exons"] = sorted(transcripts[primary]) if primary else gene["exons"]
    missing = set(wanted) - genes.keys()
    if missing:
        raise ValueError(f"Unknown requested genes: {sorted(missing)}")
    return genes


def local_genes(genes, c, bp, atlas):
    result = []
    for gid, g in genes.items():
        if g["CHR"] != c:
            continue
        distance = max(g["Start"]-bp, bp-g["End"], 0)
        if distance <= 50_000:
            kg = atlas.lookup_known(gid) if hasattr(atlas, "lookup_known") else atlas.known.get(gid)
            symbol = short_symbol(kg) if kg else "-"
            result.append(dict(g, Known_Symbol=symbol, Dist_to_Lead_kb=distance/1000, Role="Nearby"))
    result.sort(key=lambda r: (r["Dist_to_Lead_kb"], r["Gene_ID"]))
    featured = [r for r in result if not r["Is_TE"]][:3] or result[:2]
    for g in featured:
        g["Role"] = "Gene_track"
    return result


def posterior(batch, t, panel):
    base = batch.base(t)
    _, windows = table(base/"Stage08_Consensus/tier12_windows.tsv", ["name", "QTL_ID"])
    path = base/"Stage09_FineMapping_Audit/susie_inf/susie_all_pips.tsv"
    source = gene_labels(source_labels(batch.cfg, t), batch.mode)
    conv, _, _ = read_susie(path, {w["name"]: w["QTL_ID"] for w in windows}, source)
    results = defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            idx = panel.index(row["SNP"], row["CHR"], row["POS"])
            if (row["Effect_Allele"], row["Other_Allele"]) != (panel.a1[idx], panel.a2[idx]):
                raise ValueError(f"Stage09 alleles disagree with BIM: {row['SNP']}")
            results[row["QTL_ID"]].append(row)
    return results, conv
