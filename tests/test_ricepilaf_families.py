"""Compare the family representation with explicit joins, including a high multiplicity example."""
import unittest

import pandas as pd

from workflow.scripts.stage10.run_ricepilaf_summary import ortholog_rows


def frame(pairs):
    return pd.DataFrame(pairs, columns=["OGI", "Name"])


def members(rows):
    result = {}
    for group, gene, *others in rows:
        if gene.startswith("LOC_Os"):
            result.setdefault(gene, set()).update(x for x in [group, gene, *others] if x != "–")
    return result


class FamilyTests(unittest.TestCase):
    def test_distinct_names_per_nipponbare_gene(self):
        nb = frame([("g", "LOC_Os1"), ("g", "LOC_Os2"), ("g", "LOC_Os1"),
                    ("empty", "LOC_Os3"), ("–", "LOC_Os4"), ("g", "unused"),
                    (None, "LOC_Os5"), ("h", "LOC_Os1")])
        ref = [frame([("g", "one"), ("g", "one"), ("g", "two"), ("other", "out")]),
               frame([("g", "two"), ("g", "three"), ("h", "four"), ("–", "placeholder"),
                      (None, "missing"), ("g", None), ("g", "–")]), frame([])]
        original = nb.rename(columns={"Name": "Nipponbare"})
        for i, table in enumerate(ref):
            original = original.merge(table.rename(columns={"Name": f"ref{i}"}), on="OGI", how="outer")
        expected = members(original.fillna("–").drop_duplicates().itertuples(index=False, name=None))
        for order in [ref, ref[::-1]]:
            self.assertEqual(members(ortholog_rows(nb, iter(order), "–")), expected)
        self.assertNotIn("LOC_Os2", expected["LOC_Os1"])
        self.assertEqual(expected["LOC_Os3"], {"empty", "LOC_Os3"})
        self.assertEqual(expected["LOC_Os4"], {"LOC_Os4", "placeholder"})
        self.assertEqual(expected["LOC_Os5"], {"LOC_Os5", "missing"})

    def test_high_multiplicity_is_never_expanded(self):
        # 10 anchors times 13, 26, 10, 33, 29 and 9 alternatives would require 291,119,400 rows.
        nb = frame([("g", f"LOC_Os{i}") for i in range(10)])
        refs = [frame([("g", f"{r}-{i}") for i in range(n)]) for r,n in enumerate([13,26,10,33,29,9])]
        rows = list(ortholog_rows(nb, refs, "–"))
        self.assertEqual(len(rows), 10)
        self.assertTrue(all(len(group)==122 for group in members(rows).values()))

    def test_empty_tables_and_no_references(self):
        nb = frame([("a", "LOC_Os1")])
        self.assertEqual(members(ortholog_rows(nb, [], "–")), {"LOC_Os1":{"LOC_Os1","a"}})
        self.assertFalse(list(ortholog_rows(frame([]), [nb], "–")))
        with self.assertRaises(KeyError):
            list(ortholog_rows(nb, [nb.drop(columns=["Name"])], "–"))
