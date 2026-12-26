"""Round-trip the Stage03 adapters and a new trait batch without any raw VCF."""
import argparse
import pysam
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from reference_fixture import indexed_site
from gwas import ROOT, initialize


class PanelTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.geno = self.root / "Stage01_GenotypeQC"
        self.structure = self.root / "Stage03_StructureLD"
        self.pc = self.structure / "covariates"
        self.kin = self.structure / "kinship"
        self.kin.mkdir(parents=True)
        ids = [f"{i:03}" for i in range(51)]
        self.ids = ids
        for folder, file in ((self.geno, "03.variant_qc/variant_qc_stats.tsv"),
                             (self.structure, "ld_decay/ld_decay.summary.tsv"),
                             (self.structure, "ldblock/global_ldblock.done")):
            path = folder / file
            path.parent.mkdir(parents=True)
            path.write_text("data\n")
        (self.geno / "03.variant_qc/variant_qc_stats.tsv").write_text(
            "SNP\tN_HOM_MINOR\tF_MISS\n" "snp\t3\t0\n")
        qc = dict(n_samples=len(ids), n_snps_M=1, panel30k_snps=1, random_seed=2026,
                  m_eff=1, bonf_alpha=.05, sugg_alpha=1.0, bonf_p=.05, sugg_p=1.0,
                  p_eff=.05, variant_max_missing_geno=.25)
        (self.geno / "qc_metrics.json").write_text(json.dumps(qc))
        for stem in ("final_clean", "ldprune_30k"):
            (self.geno / f"rice946.{stem}.fam").write_text("".join(f"F {i} 0 0 0 -9\n" for i in ids))
            (self.geno / f"rice946.{stem}.bim").write_text("1 snp 0 1 A T\n")
            (self.geno / f"rice946.{stem}.bed").write_bytes(b"\x6c\x1b\x01" + bytes((len(ids)+3)//4))
        self.vcf("final_clean", ids)
        self.vcf("keep", ids + ["extra"])
        (self.structure / "admixture").mkdir()
        (self.structure / "admixture/sample_subpop.tsv").write_text(
            "Sample\tSubpop\n" + "".join(f"{i}\tA\n" for i in ids))
        (self.kin / "kinship.ids.tsv").write_text("".join(f"F\t{i}\n" for i in ids))
        (self.kin / "kinship.sXX.txt").write_text(
            "".join(" ".join(str(int(i == j)) for i in ids) + "\n" for j in ids))
        eigen = self.root / "pca"
        eigen.write_text("".join(f"F {i} {int(i)} 1 2 3\n" for i in reversed(ids)))
        subprocess.run([sys.executable, ROOT / "workflow/scripts/stage03/export_covariates.py",
                        "--fam", self.geno / "rice946.final_clean.fam", "--eigenvec", eigen,
                        "--out-dir", self.pc], capture_output=True, check=True)
        self.table = self.root / "data.tsv"
        self.table.write_text("ID\tHeight\n" + "".join(f"{i}\t{int(i)}\n" for i in reversed(ids)))
        defaults = self.root / "defaults.yaml"
        defaults.write_text(yaml.safe_dump(indexed_site(yaml.safe_load((ROOT/"config/config.yaml").read_text()), self.root)))
        self.args = argparse.Namespace(table=self.table, panel=self.root, site=defaults,
                                       traits=None, study_size=None, bpea=None, heritability=None)

    def vcf(self, stem, ids):
        path = self.geno / f"rice946.{stem}.vcf"
        path.write_text('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids)
                        + "\nChr1\t1\tsnp\tA\tT\t.\tPASS\t.\tGT" + "\t0/0" * len(ids) + "\n")
        pysam.tabix_index(str(path), preset="vcf", force=True)

    def test_switching_tables_needs_only_the_default_site_and_table(self):
        cfg = yaml.safe_load(self.args.site.read_text())
        self.assertTrue(cfg["panel_dir"].endswith("/panel"))
        self.assertEqual(set(cfg["input"]), {"chrom_map", "ref_fasta", "ref_gff3"})
        cfg["panel_dir"] = str(self.root)
        del cfg["finemapping"]["susie_source_model"]
        del cfg["consensus"]["study_wide_primary_model"], cfg["consensus"]["tier1_min_lead_r2"]
        cfg["models"].update(blink=False, mlmm=False, remmax=False, fast3_qtn=False, blupmrllm=False)
        for key in ("blink_rscript", "r_libs_dir", "remmax_conda_env", "fast3_conda_env", "bpea_bin"):
            cfg["runtime"].pop(key)
        self.args.site = self.root / "site.yaml"
        self.args.site.write_text(yaml.safe_dump(cfg))
        self.args.panel = None
        initialize(self.args, self.root / "reuse")
        effective = yaml.safe_load((self.root / "reuse/config/config.yaml").read_text())
        self.assertEqual(effective["panel_dir"], str(self.root))
        self.assertEqual(effective["finemapping"]["susie_source_model"], "gemma_lmm")
        self.assertEqual(effective["magma"]["source_model"], "gemma_lmm")
        self.assertEqual(effective["consensus"]["study_wide_primary_model"], "gemma_lmm")
        self.assertEqual(effective["consensus"]["tier1_min_lead_r2"], .6)
        self.assertNotIn("host_rscript", effective["runtime"])

    def test_broken_site_and_missing_enabled_paths_fail_early(self):
        for key in ("host_plink", "r_libs_dir", "ricepilaf_dir", "susie_inf_dir", "fast3_conda_env"):
            cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
            del cfg["runtime"][key]
            self.args.site = self.root / "site.yaml"
            self.args.site.write_text(yaml.safe_dump(cfg))
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                initialize(self.args, self.root / key)
            self.assertFalse((self.root / key).exists())

    def test_reuse_does_not_follow_external_panel_links(self):
        with tempfile.TemporaryDirectory() as old:
            for pos, path in enumerate([self.kin / "kinship.ids.tsv", self.pc / "q_gapit.tsv",
                                        self.geno / "rice946.keep.vcf.gz", self.geno / "qc_metrics.json"]):
                target = Path(old) / path.name
                path.rename(target)
                path.symlink_to(target)
                with self.subTest(path=path.name), self.assertRaisesRegex(ValueError, "external"):
                    initialize(self.args, self.root / str(pos))
                path.unlink()
                target.rename(path)

    def test_disabled_model_cannot_supply_magma(self):
        cfg = yaml.safe_load(self.args.site.read_text())
        cfg["models"].update(emmax=False, emmax_cov=False)
        cfg["magma"]["source_model"] = "emmax_cov"
        self.args.site = self.root / "site.yaml"
        self.args.site.write_text(yaml.safe_dump(cfg))
        with self.assertRaisesRegex(ValueError, "magma.source_model"):
            initialize(self.args, self.root / "disabled")

    def test_explicit_new_panel_inputs(self):
        self.args.vcf = self.root / "raw.vcf.gz"
        with self.assertRaisesRegex(ValueError, "keep"):
            initialize(self.args, self.root / "incomplete")
        self.args.keep_samples = self.root / "keep.txt"
        with self.assertRaisesRegex(ValueError, "panel"):
            initialize(self.args, self.root / "conflict")
        self.args.panel = None
        initialize(self.args, self.root / "build")
        cfg = yaml.safe_load((self.root / "build/config/config.yaml").read_text())
        self.assertNotIn("panel_dir", cfg)
        self.assertEqual(cfg["input"]["vcf"], str(self.args.vcf))

    def test_raw_standard_names_and_custom_annotation_have_separate_maps(self):
        cfg = yaml.safe_load(self.args.site.read_text())
        cmap = Path(cfg["input"]["chrom_map"])
        cmap.write_text("".join(f"Rice_{c}.1\t{c}\n" for c in range(1, 13)))
        path = self.root/"other.vcf"
        path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
                        "".join(f"Chr{c:02d}\t1\tm{c}\tA\tT\t.\tPASS\t.\n" for c in range(1,13)))
        self.args.vcf = Path(pysam.tabix_index(str(path), preset="vcf"))
        self.args.keep_samples = self.root/"keep.txt"
        self.args.panel = None
        initialize(self.args,self.root/"names")
        frozen = yaml.safe_load((self.root/"names/config/config.yaml").read_text())
        self.assertEqual(frozen["panel_contigs"]["keep"][1], "Chr01")
        self.assertEqual(frozen["input"]["chrom_map"], str(cmap))
        self.assertEqual(Path(frozen["input"]["vcf_chrom_map"]).read_text(),
                         "".join(f"Chr{c:02d}\t{c}\n" for c in range(1, 13)))
        self.assertTrue(cmap.read_text().startswith("Rice_1.1\t1"))

    def test_missing_and_inconsistent_thresholds(self):
        path = self.geno / "qc_metrics.json"
        qc = json.loads(path.read_text())
        for key in qc:
            bad = qc.copy()
            del bad[key]
            path.write_text(json.dumps(bad))
            with self.subTest(key=key), self.assertRaises(ValueError):
                initialize(self.args, self.root / key)
        for key, value in [("m_eff", 4), ("bonf_p", .01), ("sugg_p", 0), ("p_eff", float("nan")),
                           ("random_seed", True), ("variant_max_missing_geno", 1.01)]:
            path.write_text(json.dumps(dict(qc, **{key: value})))
            with self.subTest(key=key), self.assertRaises(ValueError):
                initialize(self.args, self.root / f"bad_{key}")

    def test_bim_and_vcf_content_checked_before_init(self):
        for stem in ("final_clean", "ldprune_30k"):
            path = self.geno / f"rice946.{stem}.bim"
            for bad in ("1 snp 0 1 A T\n1 s2 0 2 T C\n", "1 snp 0 2 A T\n", "1 snp 0 1 A A\n"):
                original = path.read_text()
                path.write_text(bad)
                with self.subTest(stem=stem, bad=bad), self.assertRaises(ValueError):
                    initialize(self.args, self.root / "invalid")
                path.write_text(original)
        index = self.geno / "rice946.keep.vcf.gz.tbi"
        index.write_bytes(b"not a tabix index")
        with self.assertRaisesRegex(ValueError, "VCF|index"):
            initialize(self.args, self.root / "invalid")

    def test_round_trip_and_adapter_permutations(self):
        initialize(self.args, self.root / "good")
        for path in [*self.pc.iterdir(), self.kin / "kinship.ids.tsv", self.geno / "rice946.ldprune_30k.fam"]:
            with self.subTest(file=path.name):
                original = path.read_text()
                lines = original.splitlines(keepends=True)
                lines[-2:] = reversed(lines[-2:])
                path.write_text("".join(lines))
                with self.assertRaises(ValueError):
                    initialize(self.args, self.root / path.stem)
                path.write_text(original)

    def test_only_panel_samples_count_and_raw_files_are_not_required(self):
        initialize(self.args, self.root / "ok")
        cfg = yaml.safe_load((self.root / "ok/config/config.yaml").read_text())
        self.assertNotIn("vcf", cfg["input"])
        self.assertNotIn("keep_samples_list", cfg["input"])
        self.table.write_text("ID\tHeight\n" + "".join(f"{i}\t{int(i)}\n" for i in self.ids[:49])
                              + "049\tNA\n050\tNA\nextra\t3\n")
        with self.assertRaisesRegex(ValueError, "Height.*49.*MAGMA.*50"):
            initialize(self.args, self.root / "bad")

    def test_inclusion_counts_and_explicit_missing_code(self):
        import contextlib
        import io
        self.table.write_text(self.table.read_text().replace("000\t0", "000\t-9")
                              + "extra\t4\nextra2\tNA\n")
        run = self.root / "counted"
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            initialize(self.args, run)
        self.assertIn("input_rows=53 panel_samples=51 excluded_rows=2", log.getvalue())
        self.assertIn("Height n_valid=51 excluded_observed=1", log.getvalue())
        self.assertIn("000\t-9\n", (run / "input/traits.tsv").read_text())
        self.args.missing_code = [-9.0]
        with contextlib.redirect_stdout(log):
            initialize(self.args, self.root / "coded")
        self.assertIn("Height n_valid=50 excluded_observed=1", log.getvalue())
        self.assertIn("000\tNA\n", (self.root / "coded/input/traits.tsv").read_text())

    def test_reject_incomplete_records_and_wrong_metrics_shape(self):
        for path, invalid in (
            (self.geno / "rice946.final_clean.fam", "F 000\n"),
            (self.geno / "rice946.ldprune_30k.fam", "F 000\n"),
            (self.kin / "kinship.ids.tsv", "F 000 extra\n"),
            (self.geno / "qc_metrics.json", "[]\n"),
        ):
            with self.subTest(path=path):
                source = path.read_text()
                remainder = source.partition("\n")[2] if path.suffix != ".json" else ""
                path.write_text(invalid + remainder)
                with self.assertRaises(ValueError):
                    initialize(self.args, self.root / path.name.replace(".", "_"))
                path.write_text(source)

    def test_invalid_configuration_cannot_leave_partial_run(self):
        original = self.args.site
        self.args.site = self.root / "site.yaml"
        for section, key, value in (("structure", "pca_num_pcs", "4"),
                                    ("consensus", "tier1_min_lead_r2", 0),
                                    ("fast3", "n_threads", -1),
                                    ("ricepilaf", "top_n", 2),
                                    ("gene_prioritization", "dim4_ricepilaf_top_n", 0),
                                    ("gene_prioritization", "top_genes_per_qtl", -1),
                                    ("blupmrllm", "cri_lod", None)):
            cfg = yaml.safe_load(original.read_text())
            cfg["models"]["fast3_qtn"] = True
            cfg[section][key] = value
            self.args.site.write_text(yaml.safe_dump(cfg))
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                initialize(self.args, self.root / key)
            self.assertFalse((self.root / key).exists())

    def test_vcf_order_and_corrupt_matrix(self):
        self.vcf("final_clean", self.ids[::-1])
        with self.assertRaisesRegex(ValueError, "VCF"):
            initialize(self.args, self.root / "bad_vcf")
        self.vcf("final_clean", self.ids)
        k = self.kin / "kinship.sXX.txt"
        k.write_text(k.read_text().replace("0", "nan", 1))
        with self.assertRaisesRegex(ValueError, "Kinship"):
            initialize(self.args, self.root / "bad_matrix")
