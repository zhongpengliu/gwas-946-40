"""Fresh phenotype batches, stage isolation and candidate testing on synthetic inputs."""
import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import yaml

from reference_fixture import indexed_site
from gwas import ROOT, initialize, select_traits, execute
from workflow.scripts.stage10.run_ricepilaf_summary import chrom_to_nb
from workflow.scripts.stage11.compare_candidates import shared_mask, write_pairs
from workflow.scripts.stage11.validate_gene_haplotypes import test_contrast as contrast
from workflow.scripts.stage13.candidate_review import correct, collect


class GeneralTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.table = self.root / "traits.tsv"
        self.table.write_text("ID\tRootLength\tMass_BLUP\nS1\t1.2\t2\nS2\tNA\t4\nS3\t3\tNA\n"
                              + "".join(f"S{i}\t{i}\t{i*2}\n" for i in range(4, 52)))

    def create(self, name, selected=None, total=None, panel=None, models=None, bpea=None, prefix="rice946", plan=None):
        run = self.root / name
        site = self.root / "site.yaml"
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        cfg["models"].update(models or {})
        cfg["prefix"] = prefix
        cfg["runtime"]["host_python"] = sys.executable
        cfg["runtime"]["snakemake_bin"] = shutil.which("snakemake") or "snakemake"
        site.write_text(yaml.safe_dump(indexed_site(cfg, self.root)))
        args = argparse.Namespace(site=site, table=self.table, traits=selected, study_size=total, study_plan=plan,
                                  panel=panel, bpea=bpea, heritability=None,
                                  vcf=None if panel else self.root / "raw.vcf.gz",
                                  keep_samples=None if panel else self.root / "keep.txt")
        initialize(args, run)
        return run

    def test_plan_is_frozen_separately_from_genome_wide_study_size(self):
        plan = self.root / "plan.tsv"
        plan.write_text("Study\tTrait\nGrowth\tMass_BLUP\nGrowth\tRootLength\n")
        first = self.create("first", ["RootLength"], 40, plan=plan)
        other = self.create("other", ["Mass_BLUP"], plan=plan)
        expected = {"name": "Growth", "traits": ["Mass_BLUP", "RootLength"]}
        for run, count in ((first, 40), (other, 2)):
            cfg = yaml.safe_load((run / "config/config.yaml").read_text())
            self.assertEqual(cfg["candidate_plan"], expected)
            self.assertEqual(cfg["consensus"]["study_wide_n_traits"], count)
        with self.assertRaises(ValueError):
            self.create("small", ["Mass_BLUP"], 1, plan=plan)
        for invalid in ["", "Growth\tRootLength\n", "Growth\tMass_BLUP\nGrowth\tMass_BLUP\n",
                        "bad/name\tMass_BLUP\n", "One\tMass_BLUP\nTwo\tRootLength\n"]:
            plan.write_text("Study\tTrait\n" + invalid)
            with self.assertRaises(ValueError):
                self.create("bad", ["Mass_BLUP"], plan=plan)
            self.assertFalse((self.root / "bad").exists())

    def test_input_names_and_ambiguous_sample_id(self):
        original = self.table.read_text()
        for text, message in [(original.replace("Mass_BLUP", "X" * 250), "100"),
                              (original.replace("S2\t", "NA\t"), "sample ID")]:
            self.table.write_text(text)
            with self.assertRaisesRegex(ValueError, message):
                self.create("invalid")
            self.assertFalse((self.root / "invalid").exists())
        self.table.write_text(original.replace("S2\t", "0002\t"))
        run = self.create("short")
        self.assertIn("\n0002\t", (run / "input/traits.tsv").read_text())

    def test_same_run_cannot_start_a_second_stage_controller(self):
        import fcntl
        from unittest.mock import patch
        run = self.create("race")
        args = argparse.Namespace(step="04", dry_run=True, local=None)
        with (run / "config/config.yaml").open("r+") as stream, patch("gwas.subprocess.run") as start:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaisesRegex(ValueError, "controller"):
                execute(args, run)
            start.assert_not_called()

    def test_isolated_batches(self):
        a = self.create("a")
        b = self.create("b", ["Mass_BLUP"], 20)
        with self.assertRaises(FileExistsError):
            self.create("a")
        with self.assertRaises(ValueError):
            self.create("bad", total=1)
        self.assertFalse((self.root / "bad").exists())
        for run, count in [(a, 2), (b, 20)]:
            config = yaml.safe_load((run / "config/config.yaml").read_text())
            self.assertEqual(config["consensus"]["study_wide_n_traits"], count)
            self.assertEqual(config["input"]["traits_table"], str(run / "input/traits.tsv"))
        self.assertEqual((b / "input/traits.tsv").read_text().splitlines()[0], "Taxa\tMass_BLUP")

    def test_cluster_plan_caps_threads_without_requesting_memory(self):
        from unittest.mock import patch
        run = self.create("scheduler")
        args = argparse.Namespace(step="04", dry_run=True, local=None)
        with patch("gwas.subprocess.run") as mock, self.assertRaises(SystemExit):
            mock.return_value.returncode = 0
            execute(args, run)
        cmd = mock.call_args.args[0]
        self.assertIn("--max-threads", cmd)
        self.assertEqual(int(cmd[cmd.index("--max-threads") + 1]), 12)
        self.assertFalse(any(arg.startswith("--mem") for arg in cmd))

    def test_local_mode_respects_the_slurm_allocation_before_creating_output(self):
        from unittest.mock import patch
        run = self.create("allocated")
        args = argparse.Namespace(step="00", dry_run=False, local=12)
        with patch.dict("os.environ", {"SLURM_JOB_ID": "51", "SLURM_CPUS_PER_TASK": "4"}), \
                patch("gwas.subprocess.run") as launch, self.assertRaisesRegex(ValueError, "SLURM_CPUS_PER_TASK"):
            execute(args, run)
        launch.assert_not_called()
        self.assertFalse((run / "Stage00").exists())

    def test_model_contract_before_initialization(self):
        for name, explicit, expected in [("default", None, True), ("off", False, False)]:
            run = self.create(name, models={"bpea": True}, bpea=explicit)
            cfg = yaml.safe_load((run / "config/config.yaml").read_text())
            self.assertIs(cfg["models"]["bpea"], expected)
        for key in ("gemma_lmm", "rmvp_mlm", "magma", "susie_inf", "snpeff",
                    "emmax", "typo_model"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                self.create("invalid", models={key: False})
            self.assertFalse((self.root / "invalid").exists())

    def test_names_shared_by_python_and_r(self):
        for name in ("2018", "NA", "NaN", "Inf", "TRUE", "false", "Taxa", "NULL", "2nd", "A B"):
            self.table.write_text("ID\t" + name + "\n" + "".join(f"S{i}\t{i}\n" for i in range(50)))
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "trait name"):
                select_traits(self.table, None)
        self.table.write_text("ID\tT1\tY2018_BLUP\n" + "".join(f"S{i}\t{i}\t{i+1}\n" for i in range(50)))
        self.assertEqual(select_traits(self.table, None)[0], ["T1", "Y2018_BLUP"])

    def test_rmvp_renamed_headers_stop_before_creating_a_batch(self):
        # R make.names() adds a dot to these otherwise legal ASCII identifiers.
        names = ("if", "else", "repeat", "while", "function", "for", "in", "next", "break",
                 "NA_integer_", "NA_real_", "NA_complex_", "NA_character_")
        for name in names:
            self.table.write_text(f"ID\t{name}\n" + "".join(f"S{i}\t{i}\n" for i in range(50)))
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "trait name"):
                self.create("renamed_" + name)
            self.assertFalse((self.root / ("renamed_" + name)).exists())
        for name in ("IF", "In", "Next", "NA_logical_", "Height_StdErr"):
            self.table.write_text(f"ID\t{name}\n" + "".join(f"S{i}\t{i}\n" for i in range(50)))
            self.assertEqual(select_traits(self.table, None)[0], [name])

    def test_bad_tables(self):
        for content in ("ID\tA\tA\n", "ID\tA\nx\t1\nx\t2\n", "ID\tA\nx\t1\ny\t1\n",
                        "ID\t../T\nx\t1\ny\t2\n", "ID\tA\nx\t1\ny\tInf\n", "ID\tA\nx\t1\ny\n"):
            self.table.write_text(content)
            with self.assertRaises((ValueError, SystemExit)):
                select_traits(self.table, None)

    def test_missing_panel(self):
        with self.assertRaises(ValueError):
            self.create("bad", panel=self.root)
        self.assertFalse((self.root / "bad").exists())

    def test_controller_protects_existing_outputs_before_scheduling(self):
        run = self.create("guard")
        args = argparse.Namespace(step="02", dry_run=False, local=None)
        with self.assertRaisesRegex(ValueError, "Stage 00"):
            execute(args, run)
        for step, dest in [("02", "Stage02_Phenotype"), ("05", "traits/Height/Stage05_MultiLocus_GWAS"),
                           ("09", "traits/Mass/no_bpea/Stage09_FineMapping_Audit"),
                           ("12", "AllTraits_Pipeline_Summary.no_bpea.tsv"),
                           ("14", "AllTraits_Tier_Robustness.no_bpea.tsv")]:
            path = run / "output" / dest
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("keep this result")
            args.step = step
            with self.subTest(step=step), self.assertRaisesRegex(ValueError, "Stage output exists"):
                execute(args, run)
            self.assertEqual(path.read_text(), "keep this result")
        (run / "Stage00").mkdir()
        args.step = "00"
        with self.assertRaises(FileExistsError):
            execute(args, run)

    def test_genotype_prefix_cannot_escape_the_batch(self):
        for prefix in ("../other", "/tmp/external", ".", "", "x y"):
            with self.subTest(prefix=prefix), self.assertRaisesRegex(ValueError, "prefix"):
                self.create("invalid_prefix", prefix=prefix)
            self.assertFalse((self.root / "invalid_prefix").exists())

    def test_magma_minimum_is_checked_before_batch_creation(self):
        for n in (14, 15, 49):
            self.table.write_text("ID\tMass\n" + "".join(f"S{i}\t{i}\n" for i in range(n)))
            with self.subTest(n=n), self.assertRaisesRegex(ValueError, f"Mass.*{n}.*MAGMA.*50"):
                self.create("too_small")
            self.assertFalse((self.root / "too_small").exists())
        self.table.write_text("ID\tMass\n" + "".join(f"S{i}\t{i}\n" for i in range(50)))
        self.assertTrue((self.create("boundary") / "input/traits.tsv").is_file())

    def test_distributed_example_has_enough_observations_for_both_traits(self):
        self.assertEqual(select_traits(ROOT / "examples/traits.tsv", None)[0], ["Height", "GrainWeight"])

    @unittest.skipUnless(shutil.which("snakemake"), "needs Snakemake")
    def test_stage02_is_standalone(self):
        run = self.create("align")
        cmd = ["snakemake", "-s", str(ROOT / "workflow/step.smk"), "selected_step",
               "--cores", "2", "--scheduler", "greedy", "--config", "step=s02"]
        def invoke():
            return subprocess.run(cmd, cwd=run, text=True, capture_output=True, timeout=60)
        result = invoke()
        self.assertIn("MissingInputException", result.stdout + result.stderr)
        self.assertFalse((run / "output/Stage01_GenotypeQC").exists())
        fam = run / "output/Stage01_GenotypeQC/rice946.final_clean.fam"
        fam.parent.mkdir(parents=True)
        fam.write_text("F S3\nF S2\nF S1\n" + "".join(f"F S{i}\n" for i in range(4, 52)))
        result = invoke()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        clean = run / "output/Stage02_Phenotype/traits.clean.tsv"
        self.assertEqual(clean.read_text().splitlines()[1], "S3\t3.0\tNA")
        self.assertFalse((run / "output/Stage03_StructureLD").exists())

    def test_ricepilaf(self):
        for value in ("1", "1.0", "Chr01", "chr1"):
            self.assertEqual(chrom_to_nb(value), "Chr01")
        for value in ("Nb_03", "Chr13", "1.9"):
            with self.assertRaises(ValueError):
                chrom_to_nb(value)

    def test_pair_alias_and_increment(self):
        a = np.repeat(["Hap_1", "Hap_2", "Hap_3"], 12)
        b = np.repeat(["Hap_1", "Hap_2", "Hap_2"], 12)
        y = np.random.default_rng(12).normal(size=36)
        table = self.root / "pairs"
        write_pairs(table, "Height", {"region": {"g1": a, "g2": b}}, y, np.zeros((36, 0)),
                    np.eye(36), 5, lambda _: ("s", None), contrast)
        parallel = self.root / "pairs_parallel"
        write_pairs(parallel, "Height", {"region": {"g1": a, "g2": b}}, y, np.zeros((36, 0)),
                    np.eye(36), 5, lambda _: ("s", None), contrast, workers=2)
        self.assertEqual(table.read_bytes(), parallel.read_bytes())
        with table.open() as f:
            rows = {(r["Gene_ID"], r["Model"]): r for r in csv.DictReader(f, delimiter="\t")}
        self.assertEqual(rows["g1", "given_other"]["Status"], "PARTIAL_ALIAS")
        self.assertEqual(rows["g1", "extra_given_other"]["DF"], "1")
        self.assertEqual(rows["g2", "extra_given_other"]["Status"], "NOT_ESTIMABLE")
        self.assertEqual(rows["g1", "given_peak"]["P"], "NA")
        b[:10] = "Untyped"
        self.assertEqual(shared_mask(np.ones(36, bool), a, b, 5).sum(), 24)

    def test_single_other_group_is_not_a_conditional_test(self):
        a = np.repeat(["Hap_1", "Hap_2"], 20)
        b = np.repeat(["Hap_1", "Hap_2"], [36, 4])  # second group drops out
        path = self.root / "pairs"
        write_pairs(path, "Height", {"q": {"a": a, "b": b}},
                    np.random.default_rng(3).normal(size=40), np.zeros((40, 0)),
                    np.eye(40), 5, lambda _: ("s", np.arange(40) % 2), contrast)
        with path.open() as f:
            results = {r["Model"]: r for r in csv.DictReader(f, delimiter="\t") if r["Gene_ID"] == "a"}
        for model in ("shared", "given_peak", "shared_peak_called"):
            self.assertEqual(results[model]["Status"], "OK")
        for model in ("given_other", "extra_given_other", "extra_given_other_and_peak"):
            self.assertEqual(results[model]["Status"], "MONOMORPHIC_OTHER")
            self.assertEqual(results[model]["N"], "36")
            self.assertEqual(results[model]["P"], "NA")

        # A constant peak already prevented the old joint test. Keep that diagnostic.
        both = self.root / "joint"
        write_pairs(both, "Height", {"q": {"a": a, "b": b}},
                    np.random.default_rng(4).normal(size=40), np.zeros((40, 0)),
                    np.eye(40), 5, lambda _: ("s", np.ones(40)), contrast)
        with both.open() as f:
            joint = next(r for r in csv.DictReader(f, delimiter="\t")
                         if r["Gene_ID"] == "a" and r["Model"] == "extra_given_other_and_peak")
        self.assertEqual(joint["Status"], "MONOMORPHIC_MARKER")

    def test_bh_denominator_includes_unavailable(self):
        rows = [dict(Hap_Test_Status=s, QK_Net_Contrast_P=p, BH_Planned="NA")
                for s, p in [("OK", .03), ("INSUFFICIENT_DATA", "NA"), ("OK", .005)]]
        correct(rows)
        self.assertEqual([r["BH_Planned"] for r in rows], [.045, "NA", .015])

    def test_empty_qtls_are_valid(self):
        s8 = self.root / "Stage08_Consensus"
        s11 = self.root / "Stage11_Gene_Haplotype_Valid"
        s8.mkdir()
        s11.mkdir()
        (s8 / "Master_QTL_Consensus.tsv").write_text("QTL_ID\tN_Pheno\n")
        (s11 / "Top_Candidate_Genes_Per_QTL.tsv").write_text("QTL_ID\tGene_ID\tIs_TE\n")
        (s11 / "Top_Gene_Haplotype_Contrasts.tsv").write_text("QTL_ID\tGene_ID\tHap_Test_Status\tQK_Net_Contrast_P\tN_Typed_Pheno\n")
        self.assertEqual(list(collect("Height", self.root)), [])
