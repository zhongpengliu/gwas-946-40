"""Small init-only fixtures. Tests that verify FASTA sequence lengths use real sequences."""
import csv

from workflow.genome_meta import NIPPONBARE_LENGTHS


def indexed_site(cfg, root):
    site = root / "site"
    site.mkdir(exist_ok=True)
    (site / "chrom.mapid").write_text("".join(f"Chr{c}\t{c}\n" for c in NIPPONBARE_LENGTHS))
    (site / "reference.fa").touch()
    (site / "reference.fa.fai").write_text("".join(f"Chr{c}\t{n}\t0\t60\t61\n"
                                                    for c, n in NIPPONBARE_LENGTHS.items()))
    (site / "genes.gff3").touch()
    cfg["input"].update(chrom_map=str(site / "chrom.mapid"), ref_fasta=str(site / "reference.fa"),
                        ref_gff3=str(site / "genes.gff3"))
    return cfg


def empty_ricepilaf(root, windows):
    """Represent a verified empty RicePilaf reference in isolated scoring tests."""
    (root/"ricepilaf_top_genes.tsv").write_text("name\tQTL_ID\tinterval\trank\tGene\tcombined_score\n")
    header = "name\tQTL_ID\tinterval\tReference_Genes\tScored_Genes\tTop_Genes\tStatus\n"
    with windows.open() as stream:
        labels = [f"{w['name']}\t{w['QTL_ID']}\tChr{int(w['chrom']):02d}:{w['start']}-{w['end']}"
                  for w in csv.DictReader(stream, delimiter="\t")]
    (root/"ricepilaf_window_qc.tsv").write_text(header+"".join(
        label + "\t0\t0\t0\tNO_REFERENCE_GENES\n" for label in labels))
