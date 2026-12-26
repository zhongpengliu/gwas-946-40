"""Keep positional annotations for plots separate from the Tier 1/2 counts used by Stage11."""
from collections import defaultdict
import re

from workflow.genome_meta import canonical_gene_id, parse_rice_chrom
from workflow.models import V46_SOURCES
from .genome import LENGTH


class Coverage:
    """All coordinates exposed to figures are one-based, inclusive."""
    def __init__(self, bed, chrom_map=None):
        self.ranges = defaultdict(list)
        spans = []
        for line in bed.read_text().splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            c, start, stop = line.split()[:3]
            number = parse_rice_chrom(c, chrom_map)
            if number is None:
                raise ValueError(f"Unknown chromosome in Stage08 BED: {c}")
            spans.append((number, int(start)+1, int(stop)))
        for c, left, right in sorted(spans):
            group = self.ranges[c]
            if not 1 <= left <= right:
                raise ValueError("Invalid Stage08 interval")
            if group and left <= group[-1][1]+1:
                group[-1][1] = max(right,group[-1][1])
            else:
                group.append([left,right])

    def status(self, chrom, left, right):
        for start, stop in self.ranges[chrom]:
            if start <= left and right <= stop:
                return "FULL"
            if start <= right and left <= stop:
                return "PARTIAL"
        return "NONE"


def consequences(c, bp, sid, ref, alt, info):
    match = re.search(r"(?:^|;)ANN=([^;\s]+)", info)
    if not match:
        return
    for entry in match[1].split(","):
        fields = entry.split("|")
        if len(fields)<5 or fields[2] not in ("HIGH","MODERATE"):
            continue
        fields += [""]*11
        yield dict(Gene_ID=canonical_gene_id(fields[4]), CHR=c, BP=bp, SNP=sid, REF=ref, ALT=alt,
                   Impact=fields[2], Effect=fields[1], Transcript=fields[6] or "-",
                   Change=fields[10] or fields[9] or "-")


def parse_site(line, panel, chrom_map=None):
    chrom, pos, sid, ref, alt, _, _, info = line.rstrip().split("\t",8)[:8]
    c = parse_rice_chrom(chrom, chrom_map)
    if c is None:
        raise ValueError(f"Unknown SnpEff chromosome: {chrom}")
    i = panel.index(sid,c,pos)
    if {ref,alt} != {panel.a1[i],panel.a2[i]}:
        raise ValueError(f"SnpEff alleles disagree with BIM: {sid}")
    return i, consequences(c, int(pos), sid, ref, alt, info)


class VariantContext:
    def __init__(self, batch, trait, expected, panel):
        base = batch.base(trait)
        self.panel = panel
        self.chrom_map = getattr(batch, "chrom_map", None)
        self.scored = Coverage(base/"Stage08_Consensus/tier12_all.bed", self.chrom_map)
        self.index = batch.out/"Stage10_SnpEff_DB/panel" if batch.cfg["pipeline_version"] in V46_SOURCES else None
        self.source = "PANEL" if self.index else "TIER12"
        self.by_gene = defaultdict(list)
        # Preserve the Stage11 convention of one record per gene / marker, HIGH first.
        self.ranked = defaultdict(dict)
        with (base/"Stage10_Functional_MultiOmics/snpeff/tier12_all.ann.vcf").open() as stream:
            for line in stream:
                if line.startswith("#"):
                    continue
                _, records = parse_site(line, panel, self.chrom_map)
                for row in records:
                    gene, sid = row["Gene_ID"], row["SNP"]
                    self.by_gene[gene].append(row)
                    if self.ranked[gene].get(sid, {}).get("Impact") != "HIGH":
                        self.ranked[gene][sid] = row
        for r in expected:
            if len(self.ranked[r["Gene_ID"]]) != int(r["N_High_Mod"]):
                raise ValueError(f"Stage10/11 mutation count differs for {trait} {r['Gene_ID']}")

    def status(self, c, left, right):
        if self.index is not None:
            return "FULL"
        return self.scored.status(c, max(1,left), min(LENGTH[c],right))

    def read_interval(self, chrom, left, right):
        """Read all panel sites for the interval and verify their IDs and alleles against BIM."""
        import pysam
        path = self.index/f"Chr{chrom}.ann.vcf.gz"
        records = defaultdict(list)
        seen = []
        with pysam.TabixFile(str(path)) as archive:
            if len(archive.contigs) != 1 or parse_rice_chrom(archive.contigs[0], self.chrom_map) != chrom:
                raise ValueError(f"Wrong chromosome in {path}")
            for line in archive.fetch(archive.contigs[0],left-1,right):
                i, changes = parse_site(line, self.panel, self.chrom_map)
                seen.append(i)
                for row in changes:
                    records[row["Gene_ID"]].append(row)
        if sorted(seen) != self.panel.region(chrom,left,right).tolist():
            raise ValueError(f"Missing or duplicated SnpEff sites in {path} at {left}-{right}")
        return records

    def annotate(self, genes, anchor):
        """One row per consequence and transcript. Keep all impacts separate from the primary view."""
        if not genes:
            return {}
        records = self.by_gene
        if self.index is not None:
            records = self.read_interval(genes[0]["CHR"], min(g["Start"] for g in genes),
                                         max(g["End"] for g in genes))
        result = {}
        for g in genes:
            gid = g["Gene_ID"]
            g["SnpEff_Coverage"] = self.status(g["CHR"], g["Start"], g["End"])
            g["SnpEff_Source"] = self.source
            result[gid] = [dict(v, Distance_From_Anchor_BP=v["BP"]-anchor,
                           Transcript_Role="Primary" if v["Transcript"]==g["Primary_Transcript"] else "Other")
                           for v in records.get(gid,[]) if g["Start"]<=v["BP"]<=g["End"]]
        return result
