"""Regressions from the all40_v48 archive and the v4.8.1 window schema."""
import pickle
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import yaml

from gwas import ROOT
from workflow.scripts.downstream.pyramiding import allele_frequencies
from workflow.scripts.stage15.annotations import Atlas
from workflow.scripts.stage15.methods import evidence
from workflow.scripts.stage15.options import choices


class ArchiveTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "traits.tsv"

    def atlas(self, text):
        self.path.write_text(text, encoding="utf-8")
        opts = choices({"trait_meta": self.path}, ["T1"], ["gemma_lmm"])
        return Atlas(opts, ["A"], {"A": "Subpop1"})

    def test_missing_rapid_uses_one_to_one_mapping_without_guessing(self):
        from workflow.genome_meta import load_ricepilaf_id_aliases
        install = self.path.parent
        folder = install/"static/app_data/gene_id_mapping/iric_mapping"
        folder.mkdir(parents=True)
        mapping = folder/"msu_to_iric.pickle"
        msu, rap = "LOC_Os01g01030", "Os01g0100400"
        mapping.write_bytes(pickle.dumps({msu: rap}))
        self.path.write_text("Gene_ID\tKnown_Symbol\tKnown_Traits\tCHR\tStart\tStop\n"
                             f"{msu}\tXaTest\tDisease\tPanel_Chr01\t100\t200\n")
        opts = choices({"known_genes": self.path}, ["T1"], ["gemma_lmm"])
        aliases = load_ricepilaf_id_aliases(install)
        atlas = Atlas(opts, ["A"], {"A":"K1"}, aliases, {"Panel_Chr01":1})
        self.assertEqual(atlas.lookup_known("gene:"+rap)["Known_Symbol"], "XaTest")
        self.assertEqual(atlas.identifiers(msu), (msu, rap))
        plain = Atlas(opts, ["A"], {"A":"K1"}, {}, {"Panel_Chr01":1})
        self.assertIsNone(plain.lookup_known(rap))
        mapping.write_bytes(pickle.dumps({msu:rap,"LOC_Os01g01040":rap}))
        self.assertEqual(load_ricepilaf_id_aliases(install), {})
        mapping.write_bytes(pickle.dumps(Path("ignored")))
        with self.assertRaises(ValueError):
            load_ricepilaf_id_aliases(install)

    def test_explicit_ambiguous_catalog_alias_never_chooses_first(self):
        self.path.write_text("Gene_ID\tKnown_Symbol\tKnown_Traits\tCHR\tStart\tStop\tRAPID\n"
                             "A\tOne\tDisease\t1\t10\t20\tOs01g0100400\n"
                             "B\tTwo\tDisease\t1\t11\t22\tOs01g0100400\n")
        opts = choices({"known_genes": self.path}, ["T1"], ["gemma_lmm"])
        atlas = Atlas(opts, ["A"], {"A":"K1"})
        self.assertIsNone(atlas.lookup_known("Os01g0100400"))
        self.assertEqual(atlas.identifiers("A"), ("A",))
        self.assertEqual(atlas.lookup_known("A")["Known_Symbol"], "One")

    def test_direction_is_never_silently_dropped(self):
        with self.assertRaisesRegex(ValueError, "Trait|whitespace"):
            self.atlas("Trait\tDirection\nT1 \tlower\n")
        with self.assertRaisesRegex(ValueError, "Diretion|Direction"):
            self.atlas("Trait\tDiretion\nT1\tlower\n")
        self.assertEqual(self.atlas("Trait\tDirection\nT1\tlower\n").direction("T1"), "lower")
        self.assertFalse(self.atlas("Trait\tLabel\nT1\tHeight\n").is_direction_declared("T1"))

    def test_lost_frozen_trait_metadata_is_not_treated_as_undeclared(self):
        from workflow.scripts.stage15.command import panel_defaults
        settings = panel_defaults({"input":{"trait_meta":str(self.path)}})
        opts = choices(settings, ["T1"], ["gemma_lmm"])
        with self.assertRaises(FileNotFoundError):
            Atlas(opts, ["A"], {"A":"K1"})

    def test_window_rule_depends_on_source(self):
        c = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        batch = SimpleNamespace(cfg=c, identity={"study_wide_n_traits": 40})
        for v, key in [("4.7.0", "across converged windows"), ("4.8.0", "across converged windows"),
                       ("4.8.1", "evidence-ranked"), ("4.9.0", "interior-cut clearance"),
                       ("4.9.1", "interior-cut clearance")]:
            with self.subTest(v=v):
                c["pipeline_version"] = v
                cn, en = evidence(batch)
                self.assertIn(key, en)
                self.assertEqual("by gene ID" in en, v.startswith("4.9"))
                self.assertEqual("in input order" in en, not v.startswith("4.9"))
                self.assertEqual("净距" in cn, v.startswith("4.9"))
                self.assertEqual("interior-cut clearance" in en, v.startswith("4.9"))

    def test_missing_is_not_negative(self):
        from workflow.scripts.stage15.source import hub_diagnostics
        rec = {"remmax_variance_fit": "CONVERGED"}
        self.assertEqual(hub_diagnostics(rec), dict(REMMAX_Hub_Warn="NOT_RECORDED",
                         REMMAX_Top_Hub="NA", REMMAX_Top_Hub_Share="NA"))
        rec.update(remmax_hub_warning=False, remmax_top_hub_snp=None, remmax_top_hub_share=0.)
        self.assertEqual(hub_diagnostics(rec)["REMMAX_Hub_Warn"], "No")
        rec.update(remmax_hub_warning=True, remmax_top_hub_snp="X", remmax_top_hub_share=.4632)
        self.assertEqual(hub_diagnostics(rec)["REMMAX_Top_Hub_Share"], .4632)
        rec["remmax_variance_fit"] = "NOT_CONVERGED"
        self.assertEqual(hub_diagnostics(rec)["REMMAX_Top_Hub_Share"], "NA")

    def test_new_manifest_rejects_contradictory_or_lost_hub_diagnostics(self):
        from workflow.models import VERSION, hub_diagnostics
        record = dict(pipeline_version=VERSION, remmax_variance_fit="CONVERGED",
                      remmax_reported_pairs=4176, remmax_sig_bh_fdr=95, remmax_top_hub_snp="m7",
                      remmax_top_hub_share=0.4632, remmax_hub_warning=True)
        self.assertEqual(hub_diagnostics(record)["REMMAX_Hub_Warn"], "Yes")
        for key in ("remmax_top_hub_snp", "remmax_top_hub_share", "remmax_sig_bh_fdr",
                    "remmax_hub_warning", "remmax_reported_pairs"):
            with self.subTest(missing=key), self.assertRaisesRegex(ValueError, "REMMAX"):
                hub_diagnostics({k:v for k,v in record.items() if k != key})
        for change in (dict(remmax_hub_warning=False), dict(remmax_top_hub_snp=""),
                       dict(remmax_sig_bh_fdr=0), dict(remmax_top_hub_share=float("nan")),
                       dict(remmax_top_hub_share=0., remmax_hub_warning=False),
                       dict(remmax_top_hub_share=0.4631), dict(remmax_reported_pairs=94),
                       dict(remmax_variance_fit="NOT_CONVERGED"), dict(remmax_sig_bh_fdr=True)):
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, "REMMAX"):
                hub_diagnostics({**record, **change})

    def test_hub_cutoffs_and_inactive_models_preserve_distinct_states(self):
        from workflow.models import VERSION, hub_diagnostics
        rec = dict(pipeline_version=VERSION, remmax_variance_fit="CONVERGED")
        for n, share, warn in ((0,0.,False), (19,1.,False), (20,.20,True), (100,.19,False)):
            result = hub_diagnostics(dict(rec, remmax_top_hub_share=share, remmax_sig_bh_fdr=n, remmax_reported_pairs=n,
                                          remmax_hub_warning=warn, remmax_top_hub_snp="m" if n else None))
            self.assertEqual(result["REMMAX_Hub_Warn"], "Yes" if warn else "No")
        for fit, expected in (("DISABLED","DISABLED"), ("NOT_CONVERGED","NOT_ESTIMABLE"),
                              ("UNVERIFIED","NOT_ESTIMABLE")):
            rec["remmax_variance_fit"] = fit
            self.assertEqual(hub_diagnostics(rec)["REMMAX_Hub_Warn"], expected)
            legacy = dict(rec, pipeline_version="4.8.0")
            self.assertEqual(hub_diagnostics(legacy)["REMMAX_Hub_Warn"], "NOT_RECORDED")

    def test_window_comparison_requires_only_the_fields_of_the_source(self):
        from workflow.scripts.stage15.evidence import check_windows
        from workflow.scripts.stage13.candidate_review import WINDOW_FIELDS
        r = dict.fromkeys(WINDOW_FIELDS, "NA")
        x = dict(zip(WINDOW_FIELDS[:3], ["w1;w2", "w2", "ALL_CONVERGED"]))
        check_windows("4.8.0", {}, r)
        check_windows("4.8.1", x, {**r, **x})
        with self.assertRaisesRegex(ValueError, "Evidence_Window"):
            check_windows("4.8.1", x, dict(x, Evidence_Window="w1"))
        with self.assertRaisesRegex(ValueError, "Cross_Window_PIP_Note"):
            check_windows("4.9.0", x, {**r, **x})
        check_windows("4.9.1", r, r)


class GroupTests(unittest.TestCase):
    @staticmethod
    def compare(meta, dosages):
        q = dict(Trait="T1", QTL_ID="Q", Rep_SNP="x", Evidence_Tier="Tier 1", CHR=1, Min_P="1e-9")
        meta = pd.DataFrame(meta)
        matrix = pd.DataFrame({"x": dosages}, index=meta.Taxa)
        return allele_frequencies([q], [], [], meta, matrix, {"x": ("x", "A")})

    def test_all_pairs_and_fallback(self):
        ids = ["S%d" % i for i in range(75)]
        for col in ("Subspecies", "Subpop"):
            with self.subTest(col=col):
                fields, rows, _, _ = self.compare({"Taxa": ids, col: ["A"]*25+["B"]*25+["C"]*25},
                                                  [0.]*25+[1.]*25+[2.]*25)
                self.assertEqual(len(rows), 3)
                self.assertEqual({(r["Group_A"], r["Group_B"]) for r in rows},
                                 {("A","B"), ("A","C"), ("B","C")})
                self.assertEqual({r["Grouping"] for r in rows}, {col})
                self.assertTrue(all(set(fields) <= r.keys() for r in rows))

    def test_indica_japonica_preserved_with_third_group(self):
        meta = {"Taxa": list(range(75)), "亚种": ["XI"]*25+["GJ"]*25+["Aus"]*25}
        _, rows, _, _ = self.compare(meta, [0.]*25+[2.]*25+[1.]*25)
        self.assertEqual(len(rows), 3)
        a = next(r for r in rows if (r["Group_A"],r["Group_B"]) == ("Indica","Japonica"))
        self.assertEqual(a["Wright_Fst"], "1.0000")
        _, rows, _, _ = self.compare(meta, [0.]*25+[2.]*25+[1.]*19+[None]*6)
        self.assertEqual(len(rows), 1)

    def test_two_group_columns_and_called_threshold(self):
        meta = {"Taxa": list(range(50)), "Subspecies": ["籼"]*25+["粳"]*25}
        fields, rows, _, _ = self.compare(meta, [0.]*25+[2.]*25)
        self.assertIn("Freq_Indica", fields)
        self.assertEqual(rows[0]["Delta_Ind_minus_Jap"], "-1.0000")
        self.assertFalse(self.compare(meta, [0.]*25+[2.]*19+[None]*6)[1])
