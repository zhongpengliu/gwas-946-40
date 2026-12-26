"""Annotate existing candidates without refitting, changing ranks or correcting a plot subset."""
from collections import defaultdict

from workflow.tables import gene_labels, source_labels, table
from workflow.scripts.downstream.integrate_known_genes_and_candidates import (
    parse_haplotype_summary, priority_class,
)
from workflow.scripts.downstream.table_io import parse_float
from workflow.models import V49_SOURCES
from workflow.scripts.stage13.candidate_review import FIELDS, WINDOW_FIELDS, unique
from .annotations import short_symbol


KNOWN_FIELDS = """Trait QTL_ID Evidence_Tier CHR Rep_SNP Rep_BP Rep_P Rep_P_Model Min_P Min_P_SNP Min_P_Model MSUID Known_Symbol RAPID
Start Stop Distance_kb Known_Traits Trait_Category_Match Known_Annotation_CN In_Selected_Candidates
Max_PIP QK_Net_Contrast_P BH_Planned RiceData_URL""".split()
EXTRA = """CHR Start End Strand Priority_Class QTL_Has_Known_Gene Nearby_Known_Genes
Major_Hap_Effect_Summary Coding_Changes MAGMA_P Catalog_Hit Catalog_Symbol Catalog_Traits
Trait_Category_Match Independent_Validation Scoring_Annotation_Coverage""".split()
CANDIDATE_FIELDS = FIELDS + EXTRA


def category_match(atlas, trait, gene):
    if not gene or not atlas.meta.get(trait, {}).get("Category") or not gene.get("Known_Traits"):
        return "Not_assessed"
    return "Yes" if atlas.matches(trait, gene) else "No"


def mutation_label(changes):
    labels = [f"{m['CHR']}:{m['BP']} [{m['Impact']} | {m['Effect']} | {m['Change']}]"
              for m in sorted(changes, key=lambda r: (r["Impact"], r["BP"]))]
    return " / ".join(labels[:5])+(f" (+{len(labels)-5} more)" if len(labels) > 5 else "") or "-"


def candidate_haplotypes(rows, candidates, cfg):
    """Stage11 also reports configured reference genes outside the Stage13 testing family."""
    controls = {(f"Anchor_{r['name']}", r["gene_id"])
                for r in cfg["finemapping"].get("conditional_anchors") or []}
    selected = []
    for row in rows:
        key = row["QTL_ID"], row["Gene_ID"]
        if key in candidates:
            selected.append(row)
        elif key not in controls:
            raise ValueError(f"Unknown Stage11 haplotype target: {key}")
    return selected


def check_windows(version, gene, candidate):
    """4.8.1 stored three fields in Stage11 only. Stage13 added all four in 4.9.0."""
    fields = WINDOW_FIELDS if version in V49_SOURCES else WINDOW_FIELDS[:3] if version == "4.8.1" else ()
    for key in fields:
        if key not in gene or key not in candidate or gene[key] != candidate[key]:
            raise ValueError(f"Missing or inconsistent Stage11 window evidence for {version}: {key}")


class Evidence:
    def __init__(self, batch, t, atlas, qtls):
        self.trait = t
        root = batch.base(t)/"Stage11_Gene_Haplotype_Valid"
        final = batch.base(t)/"Stage12_Final_Delivery"
        source = source_labels(batch.cfg, t)
        gene_source = gene_labels(source, batch.mode)
        self.gene_fields, self.genes = table(root/"Master_Gene_Prioritization_All.tsv",
                                             ["QTL_ID", "Gene_ID", "N_High_Mod"], gene_source)
        by_gene = unique(self.genes, ["QTL_ID", "Gene_ID"])
        self.hap_fields, self.haps = table(root/"Top_Gene_Haplotypes_Stratified.tsv",
                                          ["QTL_ID", "Gene_ID", "N", "Mean_Trait"], {"Trait_Name": t})
        hap = final/"Top_Gene_Haplotypes_Stratified.tsv"
        if hap.read_bytes() != (root/hap.name).read_bytes():
            raise ValueError(f"Stage11/12 haplotype summaries differ: {t}")
        summary = parse_haplotype_summary(hap)
        self.pair_fields, self.pairs = table(root/"Candidate_Pairs.tsv",
                                              ["QTL_ID", "Gene_ID", "Other", "Model", "P", "Status"], {"Trait": t})
        selected = [r for r in batch.candidates if r["Trait"] == t]
        by_id = unique(selected, ["QTL_ID", "Gene_ID"])
        self.haps = candidate_haplotypes(self.haps, by_id, batch.cfg)
        for r in self.pairs:
            if ((r["QTL_ID"], r["Gene_ID"]) not in by_id
                    or (r["QTL_ID"], r["Other"]) not in by_id):
                raise ValueError(f"Unknown gene in Stage11 comparison: {t} {r['Gene_ID']}")
        self.known = []
        symbols = defaultdict(list)
        for q in qtls:
            qid = q["QTL_ID"]
            hits = {g["MSUID"] for g in atlas.near(q, flank=0)}
            for k, g in by_gene:
                if k == qid:
                    kg_hit = atlas.lookup_known(g)
                    if kg_hit:
                        hits.add(kg_hit["MSUID"])
            for gid in sorted(hits):
                kg = atlas.known[gid]
                alt_ids = atlas.identifiers(gid)
                ref = next((by_gene[(qid, aid)] for aid in alt_ids if (qid, aid) in by_gene), {})
                top = next((by_id[(qid, aid)] for aid in alt_ids if (qid, aid) in by_id), {})
                bp = int(q["Rep_BP"])
                distance = "NA"
                if kg["Start"] and kg["Stop"]:
                    distance = max(0, kg["Start"]-bp, bp-kg["Stop"])/1000
                record = {k: q[k] for k in ("Trait", "QTL_ID", "Evidence_Tier", "Rep_SNP", "Rep_BP", "Min_P")}
                record.update({k: q.get(k, "NA") for k in ("Rep_P", "Rep_P_Model", "Min_P_SNP", "Min_P_Model")})
                record.update({k: kg.get(k, "") for k in ("MSUID", "Known_Symbol", "RAPID", "Start", "Stop",
                               "Known_Traits", "Known_Annotation_CN", "RiceData_URL")}, CHR=q["CHR"], Distance_kb=distance,
                              Trait_Category_Match=category_match(atlas,t,kg),
                              In_Selected_Candidates="Yes" if top else "No", Max_PIP=ref.get("Max_PIP", "NA"),
                              QK_Net_Contrast_P=top.get("QK_Net_Contrast_P", "NA"), BH_Planned=top.get("BH_Planned", "NA"))
                self.known.append(record)
                symbols[qid].append(short_symbol(kg))
        self.candidates = []
        for r in selected:
            qid, gid = r["QTL_ID"], r["Gene_ID"]
            g = by_gene[(qid, gid)]
            check_keys = ["Max_PIP", "In_CS", "Evidence_Dimensions_Met", "N_High_Mod", "MAGMA_FDR"]
            check_windows(batch.cfg["pipeline_version"], g, r)
            for key in check_keys:
                if r[key] != g[key]:
                    raise ValueError(f"Stage11/13 differ for {t} {qid} {gid}: {key}")
            # Use only the formally delivered planned correction. A missing catalog cannot establish novelty.
            catalog = atlas.lookup_known(gid) or {}
            group = priority_class(bool(catalog), parse_float(r["QK_Net_Contrast_P"]),
                                   parse_float(r["BH_Planned"]), int(r["Evidence_Dimensions_Met"]),
                                   int(r["N_High_Mod"])) if atlas.known else "No_Catalog"
            label = "Yes" if symbols[qid] else ("No" if atlas.known else "NA")
            self.candidates.append(dict(r, Catalog_Hit="Yes" if catalog else ("No" if atlas.known else "NA"),
                                        Catalog_Symbol=catalog.get("Known_Symbol","-"),
                                        Catalog_Traits=catalog.get("Known_Traits","-"),
                                        Trait_Category_Match=category_match(atlas,t,catalog),
                                        Independent_Validation="Not_assessed", CHR=g["CHR"], Start=g["Start"], End=g["End"], Strand=g["Strand"],
                                        Priority_Class=group, QTL_Has_Known_Gene=label, MAGMA_P=g["MAGMA_P"],
                                        Nearby_Known_Genes="; ".join(symbols[qid]) or "-",
                                        Major_Hap_Effect_Summary=summary.get((qid, gid), "NA"),
                                        Coding_Changes="Not_requested"))

    def annotate_variants(self, variants):
        for row in self.candidates:
            coverage = variants.scored.status(int(row["CHR"]), int(row["Start"]), int(row["End"]))
            row["Scoring_Annotation_Coverage"] = coverage
            scored = list(variants.ranked[row["Gene_ID"]].values())
            row["Coding_Changes"] = mutation_label(scored) if scored or coverage=="FULL" else "Incomplete_coverage"


def describe_regions(regions, qtls, known, candidates, atlas):
    for h in regions:
        ids = {(q["Trait"], q["QTL_ID"]) for q in qtls if int(q["CHR"]) == h["CHR"]
               and int(q["Start"]) <= h["End"] and int(q["End"]) >= h["Start"]}
        symbols = [short_symbol(r) for r in known if (r["Trait"], r["QTL_ID"]) in ids]
        tier_a = [r["Gene_ID"] for r in candidates if (r["Trait"], r["QTL_ID"]) in ids
                  and r["Priority_Class"] == "Novel_Star_TierA"]
        categories = {atlas.meta.get(t, {}).get("Category") for t, qid in ids} - {None, ""}
        tier1 = sum((q["Trait"], q["QTL_ID"]) in ids and q["Evidence_Tier"] == "Tier 1" for q in qtls)
        h.update(Span_kb=(h["End"]-h["Start"]+1)/1000, N_Tier1_QTLs=tier1,
                 Categories="; ".join(sorted(categories)) or "-", N_Categories=len(categories),
                 Known_Genes_In_Hotspot="; ".join(dict.fromkeys(symbols)) or "-",
                 Novel_Star_TierA_In_Hotspot="; ".join(dict.fromkeys(tier_a)) or "-")
