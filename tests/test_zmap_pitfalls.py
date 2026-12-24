"""Pitfall warnings (zmap_pitfalls): each fires on the situation it describes and stays quiet otherwise."""
import unittest

import numpy as np

import zmap_pitfalls as pf


def texts(items):
    return " ".join(i["text"] for i in items)


class PitfallTests(unittest.TestCase):
    def plan(self, **fields):
        base = {"kind": "de", "method": "wilcoxon", "groups": ["WT", "RA"], "condition_key": "condition",
                "sample_key": None, "samples": {}, "filters": {}, "celltype_key": None, "group_cells": {"WT": 400, "RA": 400}}
        base.update(fields)
        return base

    def test_de_plan(self):
        self.assertIn("pseudoreplication", texts(pf.de_plan(self.plan(sample_key="sample", samples={"WT": 3, "RA": 3}))))
        self.assertIn("没有找到生物学重复", texts(pf.de_plan(self.plan())))
        quiet = pf.de_plan(self.plan(method="pydeseq2", sample_key="sample", samples={"WT": 4, "RA": 4}))
        self.assertEqual(quiet, [])
        few = texts(pf.de_plan(self.plan(method="edger", sample_key="sample", samples={"WT": 2, "RA": 3})))
        self.assertIn("WT 2", few)
        self.assertNotIn("RA 3", few)
        self.assertIn("基本没法解读", texts(pf.de_plan(self.plan(group_cells={"WT": 5, "RA": 400}))))
        self.assertIn("没有分细胞类型", texts(pf.de_plan(self.plan(celltype_key="cell_type"))))
        self.assertNotIn("没有分细胞类型", texts(pf.de_plan(self.plan(celltype_key="cell_type", filters={"cell_type": ["PSM"]}))))
        self.assertIn("obs.lane", texts(pf.de_plan(self.plan(confounded=["lane"]))))
        self.assertIn("pseudoreplication", pf.block(pf.de_plan(self.plan(sample_key="sample", samples={"WT": 3, "RA": 3}))))
        self.assertEqual(pf.block([]), "")

    def test_confounded_batches(self):
        columns = {"condition": np.array(["WT"] * 4 + ["RA"] * 4, dtype=object),
                   "lane": np.array(["L1"] * 4 + ["L2"] * 4, dtype=object),            # one lane per condition
                   "batch": np.array(["b1", "b2"] * 4, dtype=object),                  # crossed: fine
                   "sample": np.array(["s1", "s1", "s2", "s2", "s3", "s3", "s4", "s4"], dtype=object)}
        self.assertEqual(pf.confounded_batches(columns, "condition", ("WT", "RA"), skip=("sample",)), ["lane"])

    def test_de_result(self):
        self.assertIn("很不对称", texts(pf.de_result(104, 21, 20000)))
        self.assertEqual(pf.de_result(60, 50, 20000), [])
        self.assertIn("很不对称", texts(pf.de_result(40, 0, 20000)))                  # one side empty
        self.assertEqual(pf.de_result(10, 0, 20000), [])                               # too few to judge
        self.assertIn("比例很高", texts(pf.de_result(3000, 2500, 20000)))
        self.assertIn("小于 1e-50", texts(pf.de_result(50, 40, 20000, min_p=1e-120)))
        self.assertEqual(pf.de_result(50, 40, 20000, min_p=1e-120, method="pydeseq2"), [])
        self.assertIn("没有显著基因", texts(pf.de_result(0, 0, 15000, method="pydeseq2")))

    def test_pseudobulk_result(self):
        plan = self.plan(method="pydeseq2", samples={"WT": 2, "RA": 2})
        summaries = [{"cell_type": "PSM", "up": 200, "down": 3, "tested": 9000},
                     {"cell_type": "notochord", "up": 0, "down": 0, "tested": 8000}]
        found = texts(pf.pseudobulk_result(plan, summaries))
        self.assertIn("PSM：", found)
        self.assertIn("每组样本少", found)
        self.assertNotIn("notochord：没有显著基因", found)

    def test_markers_and_da(self):
        self.assertIn("double dipping", texts(pf.markers("leiden", [("0", 300, 40)])))
        self.assertEqual(pf.markers("cell_type", [("PSM", 300, 40)]), [])
        self.assertIn("细胞很少", texts(pf.markers("cell_type", [("PSM", 12, 4)])))
        da = {"kind": "da", "method": "propeller", "samples": {"WT": 2, "RA": 3}}
        self.assertIn("重复单位是样本", texts(pf.da_plan(da)))
        self.assertIn("加起来是 1", texts(pf.da_plan(da)))
        self.assertEqual(pf.da_plan({"kind": "da", "method": "sccoda", "samples": {"WT": 4, "RA": 4}}), [])

    def test_enrichment(self):
        self.assertIn("背景用的是数据库里所有有注释的基因", texts(pf.enrichment_plan({"source": "genes", "methods": ["ora"]})))
        de = {"source": "de", "de_method": "wilcoxon", "methods": ["ora", "gsea"]}
        self.assertIn("按细胞的 Wilcoxon", texts(pf.enrichment_plan(de)))
        small = pf.enrichment_plan({"source": "de", "de_method": "pydeseq2", "methods": ["ora"]},
                                   [{"unit": "PSM", "lists": {"up": 6, "down": 0}}])
        self.assertTrue(all(i["kind"] == "list" for i in small))
        self.assertIn("只有 6 个基因", texts(small))
        self.assertIn("没有下调的显著基因", texts(small))

    def test_qc(self):
        columns = {"sample": np.array(["s1", "s2"] * 50, dtype=object),
                   "cell_type": np.array(["erythroid"] * 40 + ["PSM"] * 60, dtype=object)}
        self.assertIn("按样本用 MAD", texts(pf.qc_view(columns)))
        self.assertEqual(pf.qc_view({"cell_type": columns["cell_type"]}), [])
        keep = np.array([False] * 30 + [True] * 10 + [True] * 60)                       # 75% of erythroid gone
        found = texts(pf.qc_saved(columns, keep))
        self.assertIn("erythroid 75%", found)
        self.assertNotIn("PSM", found)
        self.assertIn("去掉了 70%", texts(pf.qc_saved({}, np.array([False] * 7 + [True] * 3))))
        self.assertEqual(pf.doublets("sample"), [])
        self.assertIn("按样本", texts(pf.doublets(None)))


if __name__ == "__main__":
    unittest.main()
