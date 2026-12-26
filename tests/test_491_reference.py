"""Reference and VCF names must agree across the analysis and publication stages."""
import tempfile
import unittest
from pathlib import Path

import pysam

from workflow import genome_meta as meta
from workflow.scripts.stage03.panel import vcf_ids
from workflow.scripts.stage11.gene_triangulation import interval_genes
from workflow.scripts.stage15 import genome
from workflow.scripts.stage15.local_data import gene_models
from workflow.scripts.stage15.variant_context import Coverage


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(genome.configure_genome_lengths)
        self.root = Path(tmp.name)
        self.cmap = self.root / "names"
        self.cmap.write_text("MH63_Chr01\t1\n")
        self.mapping = {"MH63_Chr01": 1}

    def test_no_implicit_coordinate_exception(self):
        self.assertTrue(meta.is_nipponbare_coordinate_system(meta.NIPPONBARE_LENGTHS)[0])
        for lengths in ({}, {1: 42}, {c: 100 for c in range(1, 13)},
                        {c: n for c, n in meta.NIPPONBARE_LENGTHS.items() if c < 12},
                        {**meta.NIPPONBARE_LENGTHS, 1: meta.NIPPONBARE_LENGTHS[1] - 1}):
            with self.subTest(lengths=lengths):
                self.assertFalse(meta.is_nipponbare_coordinate_system(lengths)[0])

    def test_ambiguous_map_and_reference(self):
        for line in ("a 1\na 2\n", "a 1\nb 1\n", "Chr01 2\n", "a 13\n", "a 1 2\n"):
            self.cmap.write_text(line)
            with self.subTest(line=line), self.assertRaises(ValueError):
                meta.read_chrom_map(self.cmap)
        fa = self.root / "ref.fa"
        fa.write_text(">Chr1\nACGT\n>Chr01\nACGT\n")
        with self.assertRaises(ValueError):
            meta.read_fasta_chrom_lengths(fa)
        fa.write_text(">Chr1\nACGT\n")
        Path(str(fa)+".fai").write_text("Chr1\t99\t6\t4\t5\n")
        with self.assertRaisesRegex(ValueError, "FASTA"):
            meta.read_fasta_chrom_lengths(fa, verify=True)

    def test_panel_uses_literal_index_not_marker_spelling(self):
        for name in ("Chr01", "1", "MH63_Chr01"):
            vcf = self.root / f"{name}.vcf"
            vcf.write_text('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                           f"{name}\t10\tm1\tA\tT\t.\tPASS\t.\tGT\t0/1\n")
            path = pysam.tabix_index(str(vcf), preset="vcf")
            names = {}
            self.assertEqual(vcf_ids(path, {1: [(10, "m1", "T", "A")]}, True, self.mapping, names), ["S"])
            self.assertEqual(names, {1: name})
            self.assertEqual(meta.vcf_chrom({"panel_contigs":{"clean": names}}, 1), name)
        with self.assertRaises(ValueError):
            meta.indexed_chromosomes(["Chr1", "Chr01"], self.mapping)

    def test_dotted_contig_remains_part_of_the_shard_name(self):
        from workflow.scripts.stage01.merge_raw import merge
        prefix = self.root / "assembly"
        for c in (1, 2):
            stem = f"NC_00000{c}.1"
            (self.root/f"{stem}.fam").write_text("S S 0 0 0 -9\n")
            (self.root/f"{stem}.bim").write_text(f"{c} m{c} 0 10 A T\n")
            (self.root/f"{stem}.counts").write_text("1\t0\t0\n")
            (self.root/f"{stem}.bed").write_bytes(b"\x6c\x1b\x01\x00")
        merge(self.root, str(prefix), [("NC_000001.1", "1"), ("NC_000002.1", "2")], self.root/"counts")
        self.assertEqual((self.root/"assembly.bed").read_bytes(), b"\x6c\x1b\x01\x00\x00")
        self.assertEqual(len((self.root/"assembly.bim").read_text().splitlines()), 2)

    def test_custom_annotation_and_intervals(self):
        gff = self.root / "genes.gff3"
        gff.write_text("MH63_Chr01\t.\tgene\t10\t20\t.\t+\t.\tID=gene:MH63_G0010\n")
        qtls = {"Q1": [(1, 5, 25, "w1")]}
        self.assertIn(("Q1", "MH63_G0010"), interval_genes(gff, qtls, chrom_map=self.mapping))
        self.assertIn("MH63_G0010", gene_models(gff, [(1, 5, 25)], chrom_map=self.mapping))
        bed = self.root / "target.bed"
        bed.write_text("MH63_Chr01\t4\t25\n")
        self.assertEqual(Coverage(bed, self.mapping).status(1, 5, 25), "FULL")

    def test_no_fasta_expands_prior_to_locus_validation(self):
        prefix = self.root / "panel.final_clean"
        Path(str(prefix)+".bim").write_text("1 m1 0 44500001 A T\n")
        genome.configure_source_geometry(prefix)
        self.assertEqual(genome.LENGTH[1], 44500001)
        self.assertEqual(genome.OFFSET[2], 48500001)
        from workflow.scripts.stage15.options import choices
        opts = choices({"loci":"T1:MH63_Chr01:44500001:50"}, ["T1"], ["gemma_lmm"], self.mapping)
        self.assertEqual(opts.loci, [("T1", 1, 44500001, 50)])
        with self.assertRaises(ValueError):
            choices({"loci":"T1:MH63_Chr01:44500002:50"}, ["T1"], ["gemma_lmm"], self.mapping)
        fa = self.root / "incomplete.fa"
        fa.write_text(">Chr1\nACTG\n")
        with self.assertRaises(ValueError):
            genome.configure_source_geometry(prefix, fa)
