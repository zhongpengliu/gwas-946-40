"""Exercise actual Stage 13 files and the public study command with tiny runs."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml

from gwas import ROOT
from workflow.scripts.stage13.candidate_review import FIELDS


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_rows(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


class StudyTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.plan = {"name": "Trial", "traits": ["Width", "Mass", "Zero", "Length"]}
        self.values = {"Width": ["0.03", "NA"], "Mass": ["0.005"], "Zero": [], "Length": ["0.03"]}

    def batch(self, name, traits, explicit=True, size=40, seed=2026, panel="panel", plan=None,
              partition="", revision="same", mode="matched"):
        run = self.root / "runs" / name
        config = run / "config/config.yaml"
        config.parent.mkdir(parents=True)
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        cfg.update(pipeline_version="4.6.0-rc.2", project_dir=str(self.root), output_dir=str(run / "output"),
                   random_seed=seed, panel_dir=str(self.root / panel), env_versions_file=str(run / "Stage00/env_versions.json"),
                   candidate_plan=(plan or self.plan) if explicit else None)
        cfg["slurm"]["partition"] = partition
        cfg["finemapping"]["input_mode"] = mode
        cfg["traits"].update(primary_trait=traits[0], gwas_traits=traits)
        cfg["consensus"]["study_wide_n_traits"] = size
        cfg["input"]["traits_table"] = str(run / "input/traits.tsv")
        config.write_text(yaml.safe_dump(cfg))
        (run / "Stage00").mkdir()
        Path(cfg["env_versions_file"]).write_text(json.dumps(dict(status="PASS", use_bpea=False, git_commit=revision, git_modified=False,
            config_sha256=hashlib.sha256(config.read_bytes()).hexdigest())))
        for trait in traits:
            base = run / "output/traits" / trait / "no_bpea"
            s8 = base / "Stage08_Consensus"
            s11 = base / "Stage11_Gene_Haplotype_Valid"
            s8.mkdir(parents=True)
            s11.mkdir()
            ps = self.values[trait]
            source = dict(Source_Batch=name, Source_Trait=trait)
            qtl = dict(QTL_ID="q", N_Pheno=30, **source)
            write_rows(s8 / "Master_QTL_Consensus.tsv", qtl.keys(), [qtl] if ps else [])
            genes, tests = [], []
            for i, p in enumerate(ps):
                gene = dict.fromkeys(FIELDS, "NA")
                gene.update(QTL_ID="q", Gene_ID=f"g{i}", N_Pheno=30, Is_TE="No", SuSiE_Input=mode)
                genes.append(gene)
                tests.append(dict(QTL_ID="q", Gene_ID=f"g{i}", N_Typed_Pheno=20,
                                  Hap_Test_Status="NOT_ESTIMABLE" if p == "NA" else "OK", QK_Net_Contrast_P=p))
            tests.append(dict(QTL_ID="Anchor_other", Gene_ID="anchor", N_Typed_Pheno=23,
                              Hap_Test_Status="OK", QK_Net_Contrast_P="0.0001"))
            for record in genes + tests:
                record.update(source)
            write_rows(s11 / "Top_Candidate_Genes_Per_QTL.tsv", [*FIELDS, "Is_TE", *source], genes)
            write_rows(s11 / "Top_Gene_Haplotype_Contrasts.tsv", tests[0].keys(), tests)

        dest = run / "output/Stage13_Candidates"
        result = subprocess.run([sys.executable, ROOT / "workflow/scripts/stage13/candidate_review.py",
            "--config", config, "--traits", *traits, "--root", run / "output/traits", "--tag", "no_bpea",
            "--workers", "2", "--out", dest / "Candidates.tsv", "--coverage", dest / "Trait_Coverage.tsv"],
            capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        return dest

    def test_all_empty_complete_family_keeps_every_trait(self):
        self.values = {key: [] for key in self.plan["traits"]}
        self.batch("a", ["Width", "Zero"])
        self.batch("b", ["Length", "Mass"])
        out = self.combine("a", "b")
        self.assertFalse(read_rows(out / "Candidates.tsv"))
        coverage = read_rows(out / "Trait_Coverage.tsv")
        self.assertEqual([r["Trait"] for r in coverage], self.plan["traits"])
        self.assertTrue(all(r["M_Planned"] == "0" and r["Correction_Scope"] == "COMPLETE" for r in coverage))

    def test_sources_are_attributed_before_stage13(self):
        from workflow.scripts.stage13.candidate_review import read_batch
        root = self.batch("a", ["Mass", "Length", "Zero"]).parent / "traits"
        for part in ("Stage08_Consensus/Master_QTL_Consensus.tsv",
                     "Stage11_Gene_Haplotype_Valid/Top_Candidate_Genes_Per_QTL.tsv",
                     "Stage11_Gene_Haplotype_Valid/Top_Gene_Haplotype_Contrasts.tsv"):
            wrong = root / "Mass/no_bpea" / part
            right = root / "Length/no_bpea" / part
            original = right.read_text()
            right.write_text(wrong.read_text())
            with self.assertRaisesRegex(ValueError, "source"):
                read_batch(root, "no_bpea", ["Length"], "a", 1)
            right.write_text(original)
        empty = root / "Zero/no_bpea/Stage11_Gene_Haplotype_Valid/Top_Gene_Haplotype_Contrasts.tsv"
        empty.write_text("QTL_ID\tGene_ID\tHap_Test_Status\tN_Typed_Pheno\tSource_Batch\tSource_Trait\n")
        with self.assertRaises(ValueError):
            read_batch(root, "no_bpea", ["Zero"], "a", 1)

    def test_reject_mixed_fine_mapping_batches_and_mislabeled_gene_table(self):
        a = self.batch("a", ["Mass", "Zero"])
        b = self.batch("b", ["Width", "Length"], mode="wald")
        for folder, mode in [(a,"matched"), (b,"wald")]:
            for filename in ["Candidates.tsv","Trait_Coverage.tsv"]:
                self.assertEqual({r["SuSiE_Input"] for r in read_rows(folder / filename)}, {mode})
        self.combine("a", "b", error="mismatch")
        self.batch("c", ["Width","Length"])
        genes = a.parent/"traits/Mass/no_bpea/Stage11_Gene_Haplotype_Valid/Top_Candidate_Genes_Per_QTL.tsv"
        genes.write_text(genes.read_text().replace("matched", "wald"))
        self.combine("a", "c", error="source")

    def test_batch_adjustment_and_explicit_scope(self):
        first = self.batch("a", ["Width", "Zero"])
        rows = read_rows(first / "Candidates.tsv")
        self.assertEqual([r["BH_Batch"] for r in rows], ["0.06", "NA"])
        self.assertTrue(all(r["BH_Planned"] == "NA" and r["Correction_Scope"] == "PENDING" for r in rows))
        coverage = read_rows(first / "Trait_Coverage.tsv")
        self.assertEqual([(r["Trait"], r["N_Candidates"]) for r in coverage], [("Width", "2"), ("Zero", "0")])
        self.assertEqual(coverage[0]["Stage08_N_Traits"], "40")
        self.assertEqual(coverage[0]["Planned_Traits"], "4")
        for size, scope, bh in [(40, "BATCH_ONLY", "NA"), (1, "COMPLETE", "0.005")]:
            dest = self.batch(f"b{size}", ["Mass"], explicit=False, size=size)
            rec = read_rows(dest / "Candidates.tsv")[0]
            self.assertEqual((rec["Correction_Scope"], rec["BH_Planned"]), (scope, bh))

    def combine(self, *batches, workers=2, error=None):
        import contextlib
        import io
        from unittest.mock import patch
        import gwas
        cmd = ["gwas.py", "combine", "Trial", *batches, "--workers", str(workers)]
        dest = self.root / "studies/Trial/Stage13_Candidates"
        with patch("gwas.ROOT", self.root), patch.object(sys, "argv", cmd):
            if error is None:
                gwas.main()
                return dest
            log = io.StringIO()
            with contextlib.redirect_stderr(log), self.assertRaises(SystemExit):
                gwas.main()
            self.assertIn(error, log.getvalue())
            if error != "exists":
                self.assertFalse(dest.parent.exists())

    def test_invalid_points_and_unrecognized_status_cannot_enter_the_family(self):
        from workflow.scripts.stage13.candidate_review import correct
        for state, number in (("OK", "NA"), ("OK", "NaN"), ("OK", "-0.2"), ("OK", "1.1"),
                              ("PARTIAL_ALIAS", ".03"), ("MISSING_COLUMN", "NA")):
            with self.assertRaises(ValueError):
                correct([{"Hap_Test_Status": state, "QK_Net_Contrast_P": number}])

    def test_plan_requires_stage00_and_agreeing_revisions_but_not_same_queue(self):
        self.batch("a", ["Width", "Mass"])
        self.batch("b", ["Length", "Zero"], partition="Low")
        self.batch("wrong", ["Length", "Zero"], revision="different")
        self.combine("a", "wrong", error="mismatch")
        config = self.root / "runs/a/config/config.yaml"
        saved = config.read_text()
        cfg = yaml.safe_load(saved)
        cfg["env_versions_file"] = None
        config.write_text(yaml.safe_dump(cfg))
        self.combine("a", "b", error="Stage 00")
        config.write_text(saved)
        self.combine("a", "b")

    def test_joint_and_split_recompute_raw_p_once_in_plan_order(self):
        joint = self.batch("joint", self.plan["traits"])
        self.batch("a", ["Length", "Zero", "Width"])
        self.batch("b", ["Mass"])
        merged = self.combine("b", "a")
        keys = ("Trait", "Gene_ID", "QK_Net_Contrast_P", "BH_Planned", "M_Planned")
        def results(folder):
            return [tuple(row[k] for k in keys) for row in read_rows(folder / "Candidates.tsv")]
        self.assertEqual(results(joint), results(merged))
        self.assertEqual([r[3] for r in results(merged)], ["0.04", "NA", "0.02", "0.04"])
        self.assertEqual([r["Trait"] for r in read_rows(merged / "Trait_Coverage.tsv")], self.plan["traits"])
        self.assertEqual(read_rows(merged / "Candidates.tsv")[2]["BH_Batch"], "0.005")
        self.combine("b", "a", error="exists")

    def test_reject_incomplete_duplicate_mismatched_and_changed_inputs(self):
        first = self.batch("a", ["Width"])
        self.batch("zero", ["Zero"])
        self.batch("b", ["Length", "Mass"])
        self.batch("c", ["Width", "Zero"])
        self.batch("seed", ["Zero"], seed=42)
        self.batch("other", ["Zero"], panel="different")
        self.batch("unrelated", ["Zero"], plan=dict(self.plan, name="Unrelated"))
        self.batch("less", ["Zero"], plan=dict(self.plan, traits=["Zero", "Mass"]))
        self.combine("a", "b", error="missing")
        self.combine("a", "b", "a", error="Duplicate")
        self.combine("a", "b", "c", error="Duplicate")
        for invalid in ("other", "seed", "unrelated", "less"):
            self.combine("a", "b", invalid, error="mismatch")
        for table in ("Candidates.tsv", "Trait_Coverage.tsv"):
            path = first / table
            saved = path.read_text()
            path.write_text(saved.splitlines()[0] + "\n")
            self.combine("a", "b", "zero", error="differs")
            path.write_text(saved)
        config = self.root / "runs/zero/config/config.yaml"
        config.write_text(config.read_text() + "\n")
        self.combine("a", "b", "zero", error="Preflight")
