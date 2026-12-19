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


GENE_FIELDS = "Role Gene_ID Known_Symbol CHR Start End Strand Dist_to_Lead_kb Is_TE Note".split()
VARIANT_FIELDS = "Gene_ID CHR BP SNP Impact Effect Change".split()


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
            raise ValueError(f"Position beyond MSU7 chromosome {c}: {bp}")
        matches = [r["QTL_ID"] for r in peaks if int(r["CHR"]) == c and int(r["Start"]) <= bp <= int(r["End"])]
        qid = matches[0] if len(matches) == 1 else ""
        targets.append(LocusTarget(c, bp, kb, qid, opts.locus_labels.get(request, "Custom")))
    return targets


def gene_models(gff, windows):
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
            chrom = cols[0].lower().removeprefix("chr")
            if not chrom.isdigit() or int(chrom) not in regions:
                continue
            c, left, right = int(chrom), int(cols[3]), int(cols[4])
            raw = dict(v.split("=", 1) for v in cols[8].split(";") if "=" in v)
            gid = raw.get("ID")
            if cols[2] == "gene":
                if not any(left <= hi and right >= lo for lo, hi in regions[c]):
                    continue
                if not gid or gid in genes:
                    raise ValueError(f"Invalid or duplicate gene in GFF3: {gid}")
                note = unquote(raw.get("Note", ""))
                te = bool(re.search(r"transpos|retroelement|retroviral", note, re.I))
                genes[gid] = dict(Gene_ID=gid, CHR=c, Start=left, End=right, Strand=cols[6],
                                  Note=note, Is_TE=te, exons=set())
            elif cols[2] in ("mRNA", "transcript") and raw.get("Parent") in genes:
                parents[gid] = raw["Parent"]
            elif cols[2] == "exon":
                for transcript in raw.get("Parent", "").split(","):
                    gene = parents.get(transcript, transcript)
                    if gene in genes:
                        genes[gene]["exons"].add((left, right))
    for gene in genes.values():
        gene["exons"] = sorted(gene["exons"])
    return genes


def local_genes(genes, c, bp, atlas):
    result = []
    for gid, g in genes.items():
        if g["CHR"] != c:
            continue
        distance = max(g["Start"]-bp, bp-g["End"], 0)
        if distance <= 50_000:
            symbol = short_symbol(atlas.known[gid]) if gid in atlas.known else "-"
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


def mutations(batch, t, expected, panel):
    """Use the same gene identifier and impact criterion as gene_triangulation.read_functional."""
    path = batch.base(t)/"Stage10_Functional_MultiOmics/snpeff/tier12_all.ann.vcf"
    variants = defaultdict(dict)
    with path.open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, pos, sid, ref, alt, _, _, info = line.rstrip().split("\t", 8)[:8]
            c = int(chrom.lower().removeprefix("chr"))
            m = re.search(r"ANN=([^;\s]+)", info)
            if not m:
                continue
            for entry in m.group(1).split(","):
                fields = entry.split("|")
                if len(fields) < 5 or fields[2] not in ("HIGH", "MODERATE"):
                    continue
                gid = fields[4]
                i = panel.index(sid, c, pos)
                if {ref, alt} != {panel.a1[i], panel.a2[i]}:
                    raise ValueError(f"SnpEff alleles disagree with BIM: {sid}")
                fields += [""]*11
                if sid in variants[gid] and variants[gid][sid]["Impact"] == "HIGH":
                    continue
                variants[gid][sid] = dict(Gene_ID=gid, CHR=c, BP=int(pos), SNP=sid, Impact=fields[2],
                                          Effect=fields[1], Change=fields[10] or fields[9])
    for r in expected:
        if len(variants[r["Gene_ID"]]) != int(r["N_High_Mod"]):
            raise ValueError(f"Stage10/11 mutation count differs for {t} {r['Gene_ID']}")
    return {gid: list(items.values()) for gid, items in variants.items()}
