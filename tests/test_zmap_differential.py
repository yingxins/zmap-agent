"""Differential expression (pseudobulk) and differential abundance: plans, propeller against limma, the C4 side."""

import importlib.util
import shutil
import unittest
from pathlib import Path

import numpy as np

import zmap_differential as diff
from zmap_annotate_c4 import pseudobulk, validate_differential

ROOT = Path(__file__).resolve().parent.parent
HALEY = next(ROOT.glob("uploads/*/Haley_14hpf_10pct.h5ad"), None)

# speckle-style counts (samples x cell types); the p-values were computed with R limma 3.58.1:
#   y <- t(asin(sqrt(prop))); fit <- eBayes(lmFit(y, model.matrix(~g))); fit$p.value[, 2]
COUNTS = {"RA0": [84, 131, 70, 29, 36, 47, 42, 0], "RA1": [133, 175, 69, 19, 15, 58, 64, 20],
          "RA2": [89, 146, 86, 16, 51, 33, 40, 5], "WT0": [138, 59, 38, 34, 15, 35, 11, 10],
          "WT1": [112, 73, 33, 42, 46, 24, 4, 4], "WT2": [84, 69, 44, 21, 37, 19, 26, 2]}
LIMMA_P = [0.00371447700956651, 0.014763488519567, 0.245228297662934, 0.031221019259099, 0.300984582153407,
           0.558217020714592, 0.0142616137705293, 0.641558789451172]


def cells(counts):
    types, samples = [], []
    for sample, row in counts.items():
        for name, n in zip("ABCDEFGH", row):
            types += [name] * n
            samples += [sample] * n
    owner = {s: s[:2] for s in counts}
    return np.array(types, dtype=object), np.array(samples, dtype=object), owner


class PropellerTests(unittest.TestCase):
    def test_matches_limma(self):
        rows, info = diff.propeller(*cells(COUNTS), "WT", "RA")
        p = {r["cell_type"]: r["p"] for r in rows}
        np.testing.assert_allclose([p[name] for name in "ABCDEFGH"], LIMMA_P, rtol=1e-9)
        self.assertAlmostEqual(info["prior_df"], 77.6872, places=3)
        self.assertEqual(info["samples"], {"WT": 3, "RA": 3})

    def test_infinite_prior_df(self):
        """No extra spread between the variances: limma's prior df is infinite and df.total the pooled residual df."""
        counts = {"RA0": [110, 53, 114, 59], "RA1": [118, 65, 105, 55], "RA2": [79, 93, 34, 36], "RA3": [113, 138, 108, 32],
                  "WT0": [101, 134, 81, 46], "WT1": [100, 50, 48, 19], "WT2": [63, 55, 63, 19]}
        rows, info = diff.propeller(*cells(counts), "WT", "RA")
        self.assertTrue(np.isinf(info["prior_df"]))
        p = {r["cell_type"]: r["p"] for r in rows}
        np.testing.assert_allclose([p[name] for name in "ABCD"],
                                   [0.644619700093564, 0.665921250728881, 0.873311198017765, 0.386962189606402], rtol=1e-9)


class WordsTests(unittest.TestCase):
    def test_de_and_da(self):
        for text in ("用 DESeq2 做 RA 和 WT 的差异表达", "pseudobulk DE", "use edgeR for the condition comparison"):
            self.assertTrue(diff.wants_de(text), text)
        for text in ("RA 和 WT 的细胞比例有没有变化", "用 milo 做差异丰度", "differential abundance", "哪些细胞类型变多了"):
            self.assertTrue(diff.wants_da(text), text)
        for text in ("RA 和 WT 的差异表达基因", "每种细胞类型的细胞比例", "去除批次效应"):
            self.assertFalse(diff.wants_de(text) or diff.wants_da(text), text)


class ColumnTests(unittest.TestCase):
    columns = {"condition": ["WT"] * 6 + ["RA"] * 6, "sample": [f"s{i // 2}" for i in range(12)],
               "celltype": ["a", "b"] * 6, "batch": ["x"] * 12}

    def test_choose(self):
        condition, groups, sample, celltype = diff.choose_columns(self.columns, "RA 和 WT 的差异表达", "de")
        self.assertEqual((condition, groups, sample, celltype), ("condition", ["WT", "RA"], "sample", "celltype"))

    def test_control_is_reference(self):
        _, groups, _, _ = diff.choose_columns(self.columns, "pseudobulk DE", "de")
        self.assertEqual(groups, ["WT", "RA"])


class UpdateTests(unittest.TestCase):
    def plan(self, kind="de"):
        return {"kind": kind, "method": "pydeseq2" if kind == "de" else "milo", "groups": ["WT", "RA"],
                "columns": ["condition", "sample", "celltype", "leiden"], "condition_key": "condition",
                "sample_key": "sample", "celltype_key": "celltype", **diff.DEFAULTS}

    def test_changes(self):
        plan = self.plan()
        self.assertEqual(diff.update(plan, "用 edgeR"), ["method"])
        self.assertEqual(plan["method"], "edger")
        self.assertEqual(diff.update(plan, "参照组 RA"), ["groups"])
        self.assertEqual(plan["groups"], ["RA", "WT"])
        self.assertEqual(diff.update(plan, "细胞类型列 leiden"), ["celltype_key"])
        self.assertEqual(diff.update(plan, "min_cells 20"), ["min_cells"])
        self.assertEqual(plan["min_cells"], 20)
        self.assertEqual(diff.update(plan, "这个是什么意思"), [])

    def test_refusals(self):
        with self.assertRaises(diff.NotDifferential):
            diff.update(self.plan(), "用 milo")                       # an abundance method for expression
        with self.assertRaises(diff.NotDifferential):
            diff.update(self.plan("da"), "k 1000")
        with self.assertRaises(diff.NotDifferential):
            diff.update(self.plan(), "参照组 XYZ")

    def test_job_spec_is_valid(self):
        for kind, method in (("de", "pydeseq2"), ("de", "edger"), ("da", "milo"), ("da", "sccoda")):
            plan = {**self.plan(kind), "method": method, "matrix_kind": "counts", "embedding": "X_pca"}
            validate_differential(diff.job_spec(plan))
        with self.assertRaises(ValueError):
            validate_differential({**diff.job_spec({**self.plan(), "matrix_kind": "lognorm"})})


class PseudobulkTests(unittest.TestCase):
    def test_sums_and_skips(self):
        import anndata
        import pandas as pd

        rng = np.random.default_rng(0)
        obs = pd.DataFrame({"condition": ["WT"] * 60 + ["RA"] * 60, "sample": np.repeat([f"s{i}" for i in range(6)], 20),
                            "celltype": (["a"] * 15 + ["b"] * 5) * 6})
        obs.index = obs.index.astype(str)
        counts = rng.poisson(3, size=(120, 40))
        adata = anndata.AnnData(counts.astype(np.float32), obs=obs)
        spec = {"condition_key": "condition", "sample_key": "sample", "celltype_key": "celltype", "groups": ["WT", "RA"],
                "min_cells": 10}
        tables, skipped = pseudobulk(adata, counts, spec)
        self.assertEqual(list(tables), ["a"])                          # b has 5 cells per sample: skipped
        self.assertIn("b", skipped)
        frame, meta = tables["a"]
        self.assertEqual(frame.shape[0], 6)
        cells_s0 = np.flatnonzero((obs["sample"] == "s0") & (obs["celltype"] == "a"))
        gene = frame.columns[0]
        self.assertEqual(frame.loc["s0", gene], counts[cells_s0, int(gene)].sum())


@unittest.skipUnless(HALEY, "needs the Haley upload")
class HaleyPlanTests(unittest.TestCase):
    def test_plans(self):
        import h5py

        with h5py.File(HALEY, "r") as dataset:
            plan = diff.plan_for(HALEY, dataset, "用 DESeq2 做 RA 和 WT 的差异表达", "de")
            self.assertEqual((plan["condition_key"], plan["groups"], plan["sample_key"]), ("condition", ["WT", "RA"], "sample"))
            self.assertEqual(plan["matrix_kind"], "counts")
            self.assertIn("PyDESeq2", diff.question(plan))
            plan = diff.plan_for(HALEY, dataset, "RA 和 WT 的细胞比例有没有变化", "da")
            self.assertEqual(plan["method"], "propeller")
            rows, info = diff.run_propeller(dataset, plan)
        self.assertEqual(info["samples"], {"WT": 3, "RA": 3})
        message, chart = diff.propeller_reply(HALEY.name, plan, rows, info)
        self.assertEqual(chart["kind"], "abundance")
        self.assertIn("propeller", message)


@unittest.skipUnless(importlib.util.find_spec("pydeseq2") and shutil.which("Rscript"), "needs pydeseq2 and R")
class MethodTests(unittest.TestCase):
    def tables(self):
        import anndata
        import pandas as pd

        rng = np.random.default_rng(1)
        n = 40
        obs = pd.DataFrame({"condition": ["WT"] * (3 * n) + ["RA"] * (3 * n),
                            "sample": np.repeat([f"s{i}" for i in range(6)], n), "celltype": "a"})
        obs.index = obs.index.astype(str)
        means = rng.gamma(2, 2, size=200)
        counts = np.vstack([rng.poisson(means * (4 if i >= 3 * n else 1) ** (np.arange(200) < 10)) for i in range(6 * n)])
        spec = {"condition_key": "condition", "sample_key": "sample", "celltype_key": "celltype", "groups": ["WT", "RA"],
                "min_cells": 10}
        return pseudobulk(anndata.AnnData(counts.astype(np.float32), obs=obs), counts, spec)[0]["a"], spec

    def test_pydeseq2_finds_the_changed_genes(self):
        from zmap_annotate_c4 import run_pydeseq2

        (frame, meta), spec = self.tables()
        result = run_pydeseq2(frame, meta, spec, 1)
        hits = set(result.index[(result["fdr"] < 0.05) & (result["log2fc"] > 1)].astype(int))
        self.assertTrue(set(range(10)) <= hits, hits)

    def test_edger_agrees(self):
        import tempfile

        from zmap_annotate_c4 import run_edger

        (frame, meta), spec = self.tables()
        with tempfile.TemporaryDirectory() as work:
            try:
                result, version = run_edger(frame, meta, spec, shutil.which("Rscript"), Path(work))
            except RuntimeError as exc:
                self.skipTest(str(exc))
        hits = set(result.index[(result["fdr"] < 0.05) & (result["log2fc"] > 1)].astype(int))
        self.assertTrue(set(range(10)) <= hits, hits)


class SpecialFunctionTests(unittest.TestCase):
    """propeller runs here without scipy (the local scipy may not load); the replacements match scipy."""

    @unittest.skipUnless(importlib.util.find_spec("scipy"), "needs scipy to compare with")
    def test_against_scipy(self):
        from scipy.special import digamma, polygamma
        from scipy.stats import t

        x = np.array([0.05, 0.3, 1, 2.5, 5.7, 9.9, 33, 1e3, 1e6])
        np.testing.assert_allclose(diff._digamma(x), digamma(x), rtol=1e-9)
        np.testing.assert_allclose(diff._polygamma(1, x), polygamma(1, x), rtol=1e-9)
        np.testing.assert_allclose(diff._polygamma(2, x), polygamma(2, x), rtol=1e-9)
        for df in (1, 2.5, 5, 20, 77.7, 1e4):
            values = np.array([0, 0.1, 0.5, 1.3, 2.7, 5, 12, 40])
            np.testing.assert_allclose(diff._t_two_sided(values, df), 2 * t.sf(values, df), rtol=1e-9)
