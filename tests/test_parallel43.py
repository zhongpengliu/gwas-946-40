"""Public run configuration, chromosome scans, and serial/parallel equivalence."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml

from reference_fixture import indexed_site
from gwas import initialize, ROOT


class BatchModes(unittest.TestCase):
    def test_default_and_explicit_magma_modes(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            table = root / "new.tsv"
            table.write_text("ID\tHeight\n" + "".join(f"s{i}\t{i}\n" for i in range(50)))
            site_cfg = root/"defaults.yaml"
            site_cfg.write_text(yaml.safe_dump(indexed_site(yaml.safe_load((ROOT/"config/config.yaml").read_text()), root)))
            args = argparse.Namespace(site=site_cfg, panel=None, table=table,
                                      traits=None, bpea=None, vcf=root/"vcf.gz", keep_samples=root/"keep",
                                      heritability=None, study_size=None)
            for label, mode in [("default", "chromosome"), ("serial", "serial")]:
                if label == "serial":
                    args.magma_mode = label
                    args.finemap_mode = "wald"
                    args.finemap_solver = "original"
                    args.fast3_qtn = True
                    args.fast3_calibration = "original"
                initialize(args, root/label)
                cfg = yaml.safe_load((root/label/"config/config.yaml").read_text())
                self.assertEqual(cfg["magma"]["mode"], mode)
                self.assertEqual(cfg["finemapping"]["input_mode"], "wald" if label == "serial" else "matched")
                self.assertEqual(cfg["slurm"]["max_threads"], 12)
                self.assertEqual(cfg["pipeline_version"], "4.9.1")
                self.assertEqual(cfg["fast3"]["calibration"], "original" if label == "serial" else "full")
                self.assertEqual(cfg["finemapping"]["solver"], "original" if label == "serial" else "profile")
                site = (root / "site").absolute()
                for key in ("chrom_map", "ref_fasta", "ref_gff3"):
                    self.assertTrue(Path(cfg["input"][key]).is_relative_to(site), key)
                for key in ("sif", "host_plink", "ricepilaf_dir", "susie_inf_dir", "r_libs_dir"):
                    self.assertTrue(Path(cfg["runtime"][key]).is_relative_to(site), key)
            args.magma_mode = "unknown"
            with self.assertRaisesRegex(ValueError, "magma.mode"):
                initialize(args, root/"invalid")
            self.assertFalse((root/"invalid").exists())


class MagmaScan(unittest.TestCase):
    """Minimal command-line fixture for MAGMA's numbered batches and --merge."""
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        (self.work/"assoc").write_text("SNP\tP\ns1\t0.01\ns2\t0.02\ns3\t0.5\n")
        (self.work/"genes").write_text("# nonhuman = 1\na\t1:1:10\ts1\nb\t1:11:20\ts2\nc\t2:1:20\ts3\n")
        (self.work/"cmd.py").write_text(r"""
from pathlib import Path
import sys

args = sys.argv[1:]
out = args[args.index('--out') + 1]
rows = ['a 1 50 0.01', 'b 1 50 0.02', 'c 2 50 0.5']
if '--batch' in args:
    chrom = args[args.index('--batch') + 1]
    assert args[args.index('--batch') + 2] == 'chr'
    out += f'.batch{chrom}_chr'
    rows = [r for r in rows if r.split()[1] == chrom]
    if chrom == '2' and Path('fail').exists():
        raise SystemExit(22)
    if chrom == '1' and Path('missing').exists():
        rows = rows[:1]
elif '--merge' in args:
    prefix = args[args.index('--merge') + 1]
    assert all(Path(prefix + f'.batch{i}_chr.genes.raw').exists() for i in (1,2))
    if Path('badmerge').exists():
        rows[0] = rows[0].replace('0.01', '0.1')
else:
    assert 'N=50' in args
for ext,header in [('out','GENE CHR N P'), ('raw','# VERSION = 110')]:
    Path(out + '.genes.' + ext).write_text('\n'.join([header, *rows]) + '\n')
""")
        self.script = ROOT/"workflow/scripts/stage07/score_genes.py"

    def test_low_n_refused_before_serial_or_chromosome_scans(self):
        for mode in ("serial", "chromosome"):
            result = self.scan(mode, 49)
            self.assertEqual(result.returncode, 2)
            self.assertIn("N >= 50", result.stderr)

    def scan(self, mode, n=50):
        return subprocess.run([sys.executable, str(self.script), "--mode", mode, "--workers", "2",
                               "--bfile", "panel", "--gene-annot", "genes", "--pval", "assoc", "--n", str(n),
                               "--out", mode, "--command", sys.executable, "cmd.py"],
                              cwd=self.work, text=True, capture_output=True, timeout=30)

    def test_same_global_results_as_serial(self):
        for mode in ("chromosome", "serial"):
            result = self.scan(mode)
            self.assertEqual(result.returncode, 0, result.stderr)
            subprocess.run([sys.executable, str(self.script.with_name("add_magma_fdr.py")),
                            "--genes-out", f"{mode}.genes.out", "--out-tsv", f"{mode}.tsv"],
                           cwd=self.work, check=True)
        self.assertEqual((self.work/"serial.tsv").read_bytes(), (self.work/"chromosome.tsv").read_bytes())
        with (self.work/"serial.tsv").open() as f:
            self.assertEqual([float(r["BH_FDR"]) for r in csv.DictReader(f, delimiter="\t")], [.03,.03,.5])
        self.assertTrue((self.work/"chromosome.batches/scan.batch2_chr.genes.out").exists())

    def test_no_partial_merge(self):
        for failure in ("missing", "fail", "badmerge"):
            with self.subTest(failure=failure):
                (self.work/failure).touch()
                res = self.scan("chromosome")
                self.assertNotEqual(res.returncode, 0)
                self.assertFalse((self.work/"chromosome.genes.out").exists())
                (self.work/failure).unlink()
                (self.work/"chromosome.batches").rename(self.work/(failure+"_evidence"))


class GemmaPartition(unittest.TestCase):
    def test_contiguous_bed_records_and_no_overwrite(self):
        from workflow.scripts.stage04.split_chromosomes import split_panel
        with tempfile.TemporaryDirectory() as folder:
            panel = Path(folder)/"full"
            dest = Path(folder)/"parts"
            fam = "".join(f"f {n} 0 0 0 -9\n" for n in range(5))
            rows = ["1 m1 0 10 C A\n", "1 m2 0 20 G A\n", "12 m3 0 30 A G\n"]
            header = b"\x6c\x1b\x01"
            panel.with_suffix(".fam").write_text(fam)
            panel.with_suffix(".bim").write_text("".join(rows))
            panel.with_suffix(".bed").write_bytes(header + b"abcdef")
            split_panel(panel, dest)
            for chrom, part, block in ((1, rows[:2], b"abcd"), (12, rows[2:], b"ef")):
                prefix = dest / f"chr{chrom}"
                self.assertEqual(prefix.with_suffix(".bim").read_text(), "".join(part))
                self.assertEqual(prefix.with_suffix(".fam").read_text(), fam)
                self.assertEqual(prefix.with_suffix(".bed").read_bytes(), header + block)
            with self.assertRaises(FileExistsError):
                split_panel(panel, dest)
            panel.with_suffix(".bed").write_bytes(header + b"abcde")
            with self.assertRaises(ValueError):
                split_panel(panel, Path(folder)/"truncated")
            panel.with_suffix(".bed").write_bytes(header + b"abcdef")
            panel.with_suffix(".bim").write_text("".join([rows[0], rows[2], rows[1]]))
            with self.assertRaises(ValueError):
                split_panel(panel, Path(folder)/"interleaved")

    def test_chromosomes_share_one_null_model_for_matched_inputs(self):
        from workflow.scripts.stage04.run_gemma import join_results
        from workflow.scripts.stage04.standardize_gwas import gemma_null
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            trait = d/"trait"
            trait.write_text("a 1\nb NA\nc 3\n")
            header = ("## Command Line Input = gemma -p pheno -k K -c C -lmm 1\n"
                      "## number of total individuals = 3\n## number of analyzed individuals = 2\n"
                      "## number of total SNPs/var = 1\n## number of analyzed SNPs/var = 1\n"
                      "## pve estimate in the null model = 0.88\n## vg estimate in the null model = 1.2\n")
            text = header + "## ve estimate in the null model = 2.4\n"
            for c in (1, 2):
                (d/f"chr{c}.assoc.txt").write_text(f"chr\trs\tps\tp_wald\n{c}\tm{c}\t1\t0.01\n")
                (d/f"chr{c}.log.txt").write_text(text)
            join_results(d, [1, 2], trait, d/"out", require_null=True)
            self.assertEqual(gemma_null(d/"out.log.txt"), (1.2, 2.4))
            self.assertEqual(gemma_null(d/"chr1.log.txt"), (1.2, 2.4))
            duplicate = text + "## ve estimate in the null model = 2.4\n"
            for i, bad in enumerate([header, duplicate, text.replace("2.4", "nan"),
                                     text.replace("2.4", "0"), text.replace("1.2", "-1"),
                                     text.replace("1.2", "1.21"), text.replace("-p pheno", "-p other")]):
                with self.subTest(i=i), self.assertRaisesRegex(ValueError, "null model"):
                    (d/"chr2.log.txt").write_text(bad)
                    join_results(d, [1, 2], trait, d/f"bad{i}", require_null=True)

    def test_joint_counts_validate_every_chromosome(self):
        from workflow.scripts.stage04.run_gemma import join_results
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            trait = d/"trait"
            trait.write_text("a 1\nb NA\nc 3\n")
            head = "chr\trs\tps\tp_wald\n"
            for c in [1, 2]:
                (d/f"chr{c}.assoc.txt").write_text(head+f"{c}\tm{c}\t1\t0.{c}\n")
                (d/f"chr{c}.log.txt").write_text("number of total individuals = 3\nnumber of analyzed individuals = 2\n"
                                                "number of total SNPs/var = 2\nnumber of analyzed SNPs/var = 1\n")
            join_results(d, [1, 2], trait, d/"out")
            self.assertEqual((d/"out.assoc.txt").read_text(), head+"1\tm1\t1\t0.1\n2\tm2\t1\t0.2\n")
            self.assertIn("number of analyzed SNPs/var = 2", (d/"out.log.txt").read_text())
            (d/"chr2.assoc.txt").write_text(head+"1\tm2\t1\t0.2\n")
            with self.assertRaisesRegex(ValueError, "chromosome"):
                join_results(d, [1, 2], trait, d/"bad")
            self.assertFalse((d/"bad.assoc.txt").exists())
            (d/"chr2.assoc.txt").write_text(head)
            with self.assertRaisesRegex(ValueError, "count"):
                join_results(d, [1, 2], trait, d/"short")
            # A successful scan can filter all markers on just one chromosome.
            log = d/"chr2.log.txt"
            log.write_text(log.read_text().replace("analyzed SNPs/var = 1", "analyzed SNPs/var = 0"))
            join_results(d, [1, 2], trait, d/"filtered")
            self.assertEqual((d/"filtered.assoc.txt").read_bytes(), (d/"chr1.assoc.txt").read_bytes())
            with self.assertRaisesRegex(ValueError, "empty"):
                join_results(d, [2], trait, d/"empty")
            self.assertFalse((d/"empty.assoc.txt").exists())


class ParallelPhenotypes(unittest.TestCase):
    def test_equal_exports_and_exception_in_later_trait(self):
        script = ROOT/"workflow/scripts/stage02/align_curated_phenotypes.py"
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base/"fam").write_text("".join(f"0 {i:03} 0 0 0 0\n" for i in range(65)))
            table = base/"input.tsv"
            table.write_text("ID\tA\tA_BLUP\n" + "".join(
                f"{i:03}\t{i-9}\t{('NA' if i%5==0 else repr(i/8))}\n" for i in reversed(range(65))))
            cmd = [sys.executable, str(script), "--traits-table", "input.tsv", "--clean-fam", "fam",
                   "--traits-csv", "A,A_BLUP"]
            def run(n, dst):
                return subprocess.run([*cmd, "--workers", str(n), "--out-dir", dst], cwd=base,
                                      text=True, capture_output=True)
            for n in (1,4):
                result = run(n, str(n))
                self.assertEqual(result.returncode, 0, result.stderr)
            for p in (base/"1").rglob("*"):
                if p.is_file():
                    self.assertEqual(p.read_bytes(), (base/"4"/p.relative_to(base/"1")).read_bytes())
            table.write_text(table.read_text().replace("NA", "invalid"))
            self.assertNotEqual(run(2, "err").returncode, 0)
            self.assertFalse((base/"err"/"phenotype_audit.json").exists())


class VariantQC(unittest.TestCase):
    def test_scan_multiple_blocks_in_input_order_and_reject_truncated_reports(self):
        script = ROOT/"workflow/scripts/stage01/filter_selfing_variants.py"
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            with (d/"f").open("w") as fr, (d/"m").open("w") as mi:
                print("CHR SNP A1 A2", file=fr)
                print("CHR SNP N_MISS N_GENO F_MISS", file=mi)
                for i in range(33001):
                    pair = "1 0 14" if i%3==0 else "10 0 5"
                    print(f"1 snp{i} A T {pair} 0 0 0", file=fr)
                    print(f"1 snp{i} 0 15 0", file=mi)
            def scan(n, out):
                cmd = [sys.executable, str(script), "--workers", str(n), "--frqx", "f", "--lmiss", "m",
                       "--out-snplist", out+"s", "--out-stats", out+"t", "--out-fdist", out+"d"]
                return subprocess.run(cmd, cwd=d, text=True, capture_output=True)
            for n in (1,4):
                r = scan(n,str(n))
                self.assertEqual(r.returncode, 0, r.stderr)
            for suffix in "std":
                self.assertEqual((d/("1"+suffix)).read_bytes(), (d/("4"+suffix)).read_bytes())
            self.assertEqual((d/"4s").read_text().splitlines(), [f"snp{i}" for i in range(33001) if i%3])
            with (d/"m").open("a") as mis:
                print("1 extra 0 15 0", file=mis)
            self.assertNotEqual(scan(4,"bad").returncode, 0)
            self.assertFalse((d/"bads").exists())


class RicePilafTests(unittest.TestCase):
    def test_independent_maps_and_ordered_merge(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            install = root / "app"
            import sqlite3
            db_dir = install / "static/app_data/annotations/Nb"
            db_dir.mkdir(parents=True)
            with sqlite3.connect(db_dir/"IRGSPMSU.gff.db") as db:
                db.execute("CREATE TABLE features(id, seqid, featuretype, start INTEGER, end INTEGER)")
                for chrom, interval in (("Chr12","Chr12:20-40"),("Chr02","Chr02:30-31")):
                    db.executemany("INSERT INTO features VALUES(?,?,'gene',30,31)",
                                   [(gene, chrom) for gene in [interval,"ref","zzz"]])
            lift = install / "callbacks/lift_over"
            summary = install / "callbacks/summary"
            lift.mkdir(parents=True)
            summary.mkdir(parents=True)
            (lift / "util.py").write_text(
                "import pandas as pd\n"
                "other_ref_genomes = {'Nipponbare':1, 'IR64':2}\n"
                "def is_error(value): return False\n"
                "def get_genomic_intervals_from_input(value): return value\n"
                "def get_genes_in_Nb(value):\n"
                "    return pd.DataFrame({'OGI':['g']*3,'Name':['ref',value,'zzz']}), [value,'ref','zzz']\n"
                "def get_genes_in_other_ref(ref, value):\n"
                "    assert ref == 'IR64'\n"
                "    return pd.DataFrame({'OGI':['g','g'], 'Name':['orth','orth']})\n")
            (summary / "util.py").write_text(
                "from pathlib import Path\nimport pandas as pd\n"
                "NULL_PLACEHOLDER='–'\n"
                "def get_liftover_summary(rows):\n"
                "    rows=list(rows)\n"
                "    assert len(rows)==3 and all(set(r[2:])=={'orth'} for r in rows)\n"
                "    return pd.DataFrame({'Name':[r[1] for r in rows],'lift':[1]*3})\n"
                "def get_qtl_summary(value): return pd.DataFrame({'Name':['ref',value,'zzz'],'qtl':[1,1,0]})\n"
                "def get_pubmed_summary(value): return pd.DataFrame({'Name':['ref',value,'zzz'],'lit':[0]*3})\n"
                "def get_coexpression_summary(interval,genes,other,network,algorithm,size):\n"
                "    assert Path('static/app_data').is_dir()\n"
                "    assert not Path('static/temp').is_symlink()\n"
                "    Path('static/temp').mkdir(exist_ok=True)\n"
                "    Path('static/temp/private').touch()\n"
                "    return pd.DataFrame({'Name':['ref',genes[0],'zzz'],'score':[1,1,0]})\n")
            table = root / "windows"
            table.write_text("name\tQTL_ID\tchrom\tstart\tend\n"
                             "z\tq2\t12\t20\t40\na\tq1\t2\t30\t31\n")
            command = [sys.executable, ROOT / "workflow/scripts/stage10/run_ricepilaf_summary.py",
                       "--install-dir", install, "--windows-tsv", table, "--top-n", "1"]
            for workers in ("1", "2"):
                subprocess.run(command + ["--workers", workers, "--out-dir", root / workers],
                               check=True, cwd=root, capture_output=True, timeout=90)
            for path in ("by_interval/z.tsv", "by_interval/a.tsv", "ricepilaf_window_qc.tsv", "ricepilaf_top_genes.tsv", "ricepilaf_boundary_ties.tsv"):
                self.assertEqual((root / "1" / path).read_bytes(), (root / "2" / path).read_bytes())
            lines = (root / "2/ricepilaf_top_genes.tsv").read_text().splitlines()
            self.assertTrue(lines[1].startswith("z\tq2\tChr12:20-40\t1\tChr12:20-40\t3"))
            self.assertTrue(lines[2].startswith("a\tq1\tChr02:30-31"))
            with (root / "2/ricepilaf_boundary_ties.tsv").open() as stream:
                ties = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual([(row["Gene"], row["Selected"]) for row in ties],
                             [("Chr12:20-40", "Yes"), ("ref", "No"), ("Chr02:30-31", "Yes"), ("ref", "No")])
            again = subprocess.run(command + ["--out-dir", root / "2"], cwd=root, capture_output=True)
            self.assertNotEqual(again.returncode, 0)
            self.assertFalse((install / "static/temp").exists())
            for defect in ("a\tq1\t1\t70\t80", "bad\tq3\t13\t80\t81"):
                target = root / defect.split("\t")[0]
                table.write_text("name\tQTL_ID\tchrom\tstart\tend\na\tq1\t2\t30\t31\n" + defect + "\n")
                result = subprocess.run(command + ["--workers", "2", "--out-dir", target],
                                        capture_output=True, cwd=root, timeout=90)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse((target / "ricepilaf.done").exists())


class CandidateFamilyTests(unittest.TestCase):
    def test_merge_before_correction_and_preserve_trait_order(self):
        from workflow.scripts.stage13.candidate_review import FIELDS
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for trait, p in [("z", "0.01"), ("a", "NA")]:
                s08 = root / trait / "run/Stage08_Consensus"
                s11 = root / trait / "run/Stage11_Gene_Haplotype_Valid"
                s08.mkdir(parents=True)
                s11.mkdir(parents=True)
                (s08 / "Master_QTL_Consensus.tsv").write_text("QTL_ID\tN_Pheno\nq\t30\n")
                record = dict.fromkeys(FIELDS, "NA")
                record.update(QTL_ID="q", Gene_ID="g", Is_TE="No", N_Pheno=30)
                with (s11 / "Top_Candidate_Genes_Per_QTL.tsv").open("w") as f:
                    writer = csv.DictWriter(f, record.keys(), delimiter="\t")
                    writer.writeheader()
                    writer.writerow(record)
                (s11 / "Top_Gene_Haplotype_Contrasts.tsv").write_text(
                    "QTL_ID\tGene_ID\tN_Typed_Pheno\tHap_Test_Status\tQK_Net_Contrast_P\n"
                    f"q\tg\t20\t{'OK' if p != 'NA' else 'NOT_ESTIMABLE'}\t{p}\n")
            for n in ("1", "2"):
                subprocess.run([sys.executable, ROOT / "workflow/scripts/stage13/candidate_review.py",
                                "--traits", "z", "a", "--root", root, "--tag", "run",
                                "--workers", n, "--out", root / n], check=True, capture_output=True)
            self.assertEqual((root / "1").read_bytes(), (root / "2").read_bytes())
            with (root / "2").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([(r["Trait"], r["BH_Planned"]) for r in rows], [("z", "0.02"), ("a", "NA")])


class EmmaxPartitionTests(unittest.TestCase):
    def test_emmax_does_not_overwrite_an_orphan_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "chr1.tped").touch()
            saved = root / "trait.ps"
            saved.write_text("old scan")
            run = subprocess.run([sys.executable, ROOT / "workflow/scripts/stage04/run_emmax.py",
                                  "--parts", root, "--bim", root / "a.bim", "--out", root / "trait",
                                  "--workers", "1", "--command", "unused-command"], capture_output=True)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn(b"FileExistsError", run.stderr)
            self.assertEqual(saved.read_text(), "old scan")
            self.assertFalse((root / "trait.chromosomes").exists())

    def test_emmax_keeps_numeric_order_and_one_whole_panel_fit(self):
        from workflow.scripts.stage04.run_emmax import join_results
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "markers.bim").write_text("2 x 0 20 A G\n10 y 0 60 G T\n")
            for name, sid in (("chr2", "x"), ("chr10", "y")):
                (d / (name + ".ps")).write_text(sid + "\t1\t0.01\n")
                (d / (name + ".reml")).write_text("-41\n-44\n2\n")
            join_results(d, [2, 10], d / "markers.bim", d / "ok")
            self.assertEqual((d / "ok.ps").read_text(), "x\t1\t0.01\ny\t1\t0.01\n")
            self.assertEqual((d / "ok.reml").read_bytes(), (d / "chr2.reml").read_bytes())
            for f, content in [("chr10.reml", "-45\n"), ("chr10.ps", ""), ("chr2.ps", "y\t1\t0.01\n")]:
                path = d / f
                saved = path.read_text()
                path.write_text(content)
                with self.assertRaises(ValueError):
                    join_results(d, [2, 10], d / "markers.bim", d / ("bad_" + f))
                self.assertFalse((d / ("bad_" + f + ".ps")).exists())
                path.write_text(saved)
