"""Exercise annotation retries, normalized input copies and RicePilaf completeness."""
import csv
from pathlib import Path
import sqlite3
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from workflow.scripts.stage10 import run_ricepilaf_summary as rp
from workflow.scripts.stage11.gene_triangulation import read_ricepilaf

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts/stage10"


class AnnotationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_native_reference_copies_are_consistent(self):
        from workflow.scripts.stage10.prepare_reference import prepare, validate_reference
        names = {c: f"Chr{c:02d}" for c in range(1, 13)}
        cmap = {f"Panel_Chr{c:02d}": c for c in names}
        fasta, gff = self.root/"a.fa", self.root/"a.gff3"
        fasta.write_text("".join(f">Chr{c} original\nACGT\n" for c in names) + ">ChrUn\nGG\n")
        text = "##gff-version 3\n##sequence-region Panel_Chr01 1 4\n"
        text += "".join(f"{s}\t.\tgene\t1\t4\t.\t+\t.\tID=G{n};Name={s}\n" for s, n in cmap.items())
        gff.write_text(text)
        target = self.root / "db"
        self.assertEqual(validate_reference(fasta, gff, cmap, names), dict.fromkeys(names, 4))
        prepare(fasta, gff, cmap, names, target)
        self.assertIn(">Chr01 original\nACGT", (target/"sequences.fa").read_text())
        self.assertIn(">ChrUn\n", (target/"sequences.fa").read_text())
        self.assertIn("##sequence-region Chr01 1 4\nChr01\t", (target/"genes.gff").read_text())
        self.assertIn("Name=Panel_Chr01", (target/"genes.gff").read_text())
        self.assertEqual(gff.read_text(), text)
        with self.assertRaises(FileExistsError):
            prepare(fasta, gff, cmap, names, target)
        for n, bad in enumerate((text.replace("Panel_Chr01","Unknown"),text.replace("\t1\t4\t","\t1\t5\t"),
                                 text.replace("Panel_Chr02", "Chr01"))):
            gff.write_text(bad)
            with self.assertRaises(ValueError):
                validate_reference(fasta, gff, cmap, names)
            with self.assertRaises(ValueError):
                prepare(fasta, gff, cmap, names, self.root/f"bad{n}")

    def test_snpeff_interruption_and_retry_without_links(self):
        database = self.root / "db"
        database.mkdir()
        (database / "snpEff.config").touch()
        (database / "data").mkdir()
        work = self.root/"work"
        work.mkdir()
        vcf = work/"tier12.vcf"
        vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nChr01\t10\tm1\tA\tG\t.\t.\t.\n")
        bed = self.root/"tier12.bed"
        bed.write_text("Chr01\t9\t11\tQ1\n")
        out = self.root/"tier12_all.ann.vcf"
        runner = self.root/"fake_container"
        runner.write_text("#!/bin/bash\nexit 23\n")
        runner.chmod(0o700)
        cmd = ["bash", SCRIPTS/"run_tier12_snpeff.sh","image","bind",bed,vcf,database,out,"2",runner]
        run = subprocess.run(cmd, capture_output=True)
        self.assertEqual(run.returncode,23)
        self.assertFalse(out.exists())
        runner.write_text('#!/bin/bash\nset -eu\ntest -f snpEff.config\nwhile (( $# > 1 )); do\n'
                          'case "$1" in -csvStats|-htmlStats) echo stats > "$2";; esac\nshift\ndone\ncat "$1"\n')
        again = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(again.returncode,0,again.stderr)
        self.assertEqual(out.read_text(),vcf.read_text())
        self.assertFalse((work/"data").is_symlink())
        self.assertTrue((work/"tier12_ann.html").is_file())
        self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode,0)

    def test_tier12_checks_bed_bounds_and_exact_record_identity(self):
        from workflow.scripts.stage10.check_tier12 import validate
        bed, source, output = (self.root / p for p in ("a.bed", "a.vcf", "ann.vcf"))
        bed.write_text("Chr01\t9\t10\tq1\nChr01\t10\t11\tq2\n")
        raw = "Chr01\t10\tm1\tA\tC\t.\t.\t.\nChr01\t11\tm2\tG\tT\t.\t.\t.\n"
        source.write_text(raw)
        valid = raw.replace("\t.\n", "\tANN=ok\n")
        output.write_text(valid)
        validate(bed, source, output)
        for bad in (valid.replace("m1", "m2"), valid.splitlines(True)[0],
                    valid.replace("ANN=ok", "ANN=ERROR_CHROMOSOME_NOT_FOUND"),
                    valid.replace("ANN=ok", "ANN=ERROR_OUT_OF_CHROMOSOME_RANGE")):
            output.write_text(bad)
            with self.assertRaises(ValueError):
                validate(bed, source, output)
        output.write_text(valid)
        for interval in ("Chr01\t11\t12", "Chr01\t8\t9", "Chr1\t9\t10"):
            bed.write_text(interval + "\n")
            with self.assertRaisesRegex(ValueError, "No variants"):
                validate(bed, source, output)

    @patch("workflow.scripts.vcf_depth.subprocess.run")
    def test_same_position_uses_variant_id_and_native_contig(self, run):
        from workflow.scripts.vcf_depth import region_calls
        run.return_value.stdout = "a\t5\tA\tC\tx=0/0:10\nb\t5\tA\tT\tx=1/1:20\n"
        args = ([], "raw.vcf.gz", "Panel_Chr01:5-5", ["x"], True)
        self.assertEqual(region_calls(*args, expected_id="b"), ({"x":["2"]}, {"x":[20]}, 1))
        command = run.call_args.args[0]
        self.assertIn(args[2], command)
        self.assertIn("%ID", command[command.index("-f") + 1])
        self.assertEqual(region_calls(*args, expected_id="missing"), ({"x":[]}, {"x":[]}, 0))

    def test_empty_is_valid_only_with_matching_window_evidence(self):
        (self.root/"ricepilaf_top_genes.tsv").write_text("name\tQTL_ID\tinterval\trank\tGene\tcombined_score\n")
        with self.assertRaisesRegex(ValueError, "RicePilaf"):
            read_ricepilaf(self.root, {"w":"q"})
        qc = self.root/"ricepilaf_window_qc.tsv"
        header = "name\tQTL_ID\tinterval\tReference_Genes\tScored_Genes\tTop_Genes\tStatus\n"
        qc.write_text(header+"w\tq\tChr01:10-20\t0\t0\t0\tNO_REFERENCE_GENES\n")
        self.assertEqual(read_ricepilaf(self.root, {"w":"q"}), {})
        for invalid in ("w\tq\tChr01:10-20\t1\t0\t0\tNO_REFERENCE_GENES\n",
                        "w\tq\tChr01:10-20\t1\t1\t1\tSCORED\n",
                        "w\ta\tChr01:10-20\t0\t0\t0\tNO_REFERENCE_GENES\n"):
            qc.write_text(header+invalid)
            with self.assertRaises(ValueError):
                read_ricepilaf(self.root, {"w":"q"})

    def test_nonempty_ricepilaf_ranks_match_interval_cutoff_and_order(self):
        folder = self.root
        qc = folder/"ricepilaf_window_qc.tsv"
        ranks = folder/"ricepilaf_top_genes.tsv"
        interval = "Chr01:100-200"
        prefix = f"w\tq\t{interval}\t"
        qc.write_text("name\tQTL_ID\tinterval\tReference_Genes\tScored_Genes\tTop_Genes\tStatus\n"
                      + prefix + "3\t3\t2\tSCORED\n")
        header = "name\tQTL_ID\tinterval\trank\tGene\tcombined_score\n"
        first = prefix + "1\tA\t0.9\n"
        second = prefix + "2\tB\t0.1\n"
        def read(top=2):
            return read_ricepilaf(folder, {"w":"q"}, intervals={"w":interval}, top_n=top, require_qc=True)
        ranks.write_text(header + first + second)
        self.assertEqual(read(), {("q","A"):(1,0.9), ("q","B"):(2,0.1)})
        with self.assertRaisesRegex(ValueError, "window QC"):
            read(3)
        for wrong in ("", first, second.replace("2\tB", "3\tB"), second.replace("2\tB", "2\tA"),
                      second.replace("100-200", "99-200"), second.replace("0.1", "NaN")):
            ranks.write_text(header + first + wrong)
            with self.assertRaises(ValueError):
                read()

    def test_independent_gene_count_detects_silent_drop(self):
        db = self.root/"genes.db"
        with sqlite3.connect(db) as con:
            con.execute("CREATE TABLE features (id, seqid, featuretype, start INTEGER, end INTEGER)")
            con.execute("INSERT INTO features VALUES ('g','Chr01','gene',10,20)")
        self.assertEqual(rp.reference_genes(db, "Chr01", 20, 35), {"g"})
        self.assertEqual(rp.reference_genes(db, "Chr01", 21, 35), set())
        with self.assertRaises(ValueError):
            rp.reference_genes(db, "Chr02", 21, 35)
        with self.assertRaises(ValueError):
            rp.check_genes({"g"}, [], "Chr01:10-20")
        with self.assertRaises(ValueError):
            rp.check_genes({"g"}, ["other"], "Chr01:10-20")
