"""Preprocessing (normalize / log1p / HVG / scale, the ZMAP way) and the interactive DE plan."""

import importlib.util
import shutil
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

import zmap_de
import zmap_preprocess as pp

ROOT = Path(__file__).resolve().parent.parent
HALEY = next(ROOT.glob("uploads/*/Haley_14hpf_10pct.h5ad"), None)
HAS_SCANPY = importlib.util.find_spec("scanpy") is not None and importlib.util.find_spec("anndata") is not None


class WordsTests(unittest.TestCase):
    def test_requests(self):
        for text in ("预处理一下这个数据", "帮我 normalize 和 log1p", "标准化一下计数", "做一下归一化和 scale", "选一下高变基因",
                     "preprocess my data", "normalize and log-transform the counts", "select highly variable genes"):
            self.assertTrue(pp.wants_preprocess(text), text)
        for text in ("那归一化后的呢", "normalized expression of cdx4", "标准化是什么意思", "数据有没有标准化过",
                     "有多少高变基因"):
            self.assertFalse(pp.wants_preprocess(text), text)

    def test_state_questions(self):
        for text in ("数据有没有标准化过", "is the data already normalized", "X 是不是 log 过的"):
            self.assertTrue(pp.asks_state(text), text)
        self.assertFalse(pp.asks_state("cdx4 归一化后的表达"))


def plan_stub():
    matrices = [{"path": "X", "kind": "log", "integer": False, "negative": False, "max": 8.0, "median_total": None},
                {"path": "layers/counts", "kind": "counts", "integer": True, "negative": False, "max": 90.0,
                 "median_total": 3000.0},
                {"path": "layers/tpm", "kind": "other", "integer": False, "negative": False, "max": 5e5, "median_total": None}]
    state = {"n_cells": 10, "n_genes": 5, "matrices": matrices, "counts": "layers/counts", "x_kind": "log",
             "zmap_preprocessed": False, "log1p": False, "hvg": None, "scaled": False, "batch_columns": ["sample"]}
    return {"state": state, "counts_source": "layers/counts", **pp.DEFAULTS, "hvg_mode": "compute", "scale": True}


class UpdateTests(unittest.TestCase):
    def test_changes(self):
        plan = plan_stub()
        self.assertEqual(pp.update(plan, "target_sum 1e4"), ["target_sum"])
        self.assertEqual(plan["target_sum"], 1e4)
        self.assertIn("log1p", pp.update(plan, "不做 log1p"))
        self.assertFalse(plan["log1p"])
        pp.update(plan, "n_top_genes 3000，按 sample")
        self.assertEqual((plan["n_top_genes"], plan["batch_key"]), (3000, "sample"))
        pp.update(plan, "flavor seurat_v3")
        self.assertEqual(plan["flavor"], "seurat_v3")
        self.assertIn("scale", pp.update(plan, "no scaling"))
        self.assertFalse(plan["scale"])
        self.assertEqual(pp.update(plan, "这个是什么意思"), [])
        spec = pp.job_spec(plan)
        self.assertEqual(spec["hvg"], {"mode": "compute", "n_top_genes": 3000, "flavor": "seurat_v3", "batch_key": "sample"})

    def test_refusals(self):
        plan = plan_stub()
        with self.assertRaises(pp.NotPreprocess):
            pp.update(plan, "counts 用 layers/tpm")              # not integers
        with self.assertRaises(pp.NotPreprocess):
            pp.update(plan, "target_sum 5")
        with self.assertRaises(pp.NotPreprocess):
            pp.update(plan, "用已有的 HVG")                        # the file has none

    def test_c4_validates_the_spec(self):
        from zmap_annotate_c4 import validate_preprocess

        validate_preprocess(pp.job_spec(plan_stub()))
        bad = pp.job_spec(plan_stub())
        bad["hvg"]["mode"] = "skip"                               # scaling needs the HVGs
        with self.assertRaises(ValueError):
            validate_preprocess(bad)


@unittest.skipUnless(HAS_SCANPY, "needs scanpy and anndata")
class RoundTripTests(unittest.TestCase):
    """C4's statistics, then the file written here, against scanpy run directly."""

    def test_matches_scanpy(self):
        import anndata as ad
        import scanpy as sc
        import scipy.sparse as sp

        import zmap_annotate_c4 as c4

        rng = np.random.default_rng(0)
        counts = sp.random(300, 800, density=0.2, random_state=1, format="csr",
                           data_rvs=lambda n: rng.poisson(3, n) + 1).astype(np.float32)
        adata = ad.AnnData(X=np.log1p(counts.toarray()).astype(np.float32),
                           layers={"counts": counts}, obs={"sample": np.repeat(["a", "b", "c"], 100)})
        adata.obs_names = [f"c{i}" for i in range(300)]
        adata.var_names = [f"g{i}" for i in range(800)]
        work = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, work)
        source = work / "toy.h5ad"
        adata.write_h5ad(source)
        with h5py.File(source, "r") as dataset:
            plan = pp.plan_for(dataset, "预处理")
        self.assertEqual(plan["counts_source"], "layers/counts")
        pp.update(plan, "n_top_genes 200")
        run = work / "run"
        run.mkdir()
        shutil.copyfile(source, run / "input.h5ad")
        c4.compute_preprocess(run, {"preprocess": pp.job_spec(plan), "count_layer": "counts"})
        with np.load(run / "preprocess.npz", allow_pickle=False) as npz:
            arrays = {k: npz[k] for k in npz.files}
        root = work / "uploads"
        root.mkdir()
        _, name, summary = pp.write_preprocessed(root, source, arrays, {"run_id": "pre-x"}, plan)
        out = ad.read_h5ad(next(root.rglob(name)))
        expected = adata.copy()
        expected.X = expected.layers["counts"].copy()
        sc.pp.normalize_total(expected, target_sum=1e6)
        sc.pp.log1p(expected)
        self.assertLess(abs(sp.csr_matrix(out.X) - sp.csr_matrix(expected.X)).max(), 1e-4)
        sc.pp.highly_variable_genes(expected, n_top_genes=200, flavor="seurat")
        np.testing.assert_array_equal(out.var["highly_variable"].values, expected.var["highly_variable"].values)
        scaled = expected[:, expected.var["highly_variable"]].copy()
        sc.pp.scale(scaled, max_value=10)
        self.assertLess(np.abs(np.asarray(scaled.X) - out.obsm["X_scaled_hvg"]).max(), 1e-3)
        self.assertEqual(summary["n_hvg"], 200)
        self.assertEqual(out.uns["ZMAP_preprocessing"]["query"]["counts_source"], "counts")
        self.assertEqual(float(out.uns["ZMAP_preprocessing"]["query"]["target_sum"]), 1e6)
        np.testing.assert_allclose(out.layers["X_before_preprocessing"], adata.X)      # nothing lost


class DEPlanTests(unittest.TestCase):
    def plan(self, method="wilcoxon"):
        return {"kind": "de", "method": method, "condition_key": "condition", "groups": ["WT", "RA"], "filters": {},
                "sample_key": "sample", "celltype_key": "celltype", "columns": ["condition", "sample", "celltype"],
                "counts": "layers/counts", "count_layer": "counts", "matrix_kind": "counts", "matrix": "layers/counts",
                "expression": {"path": "X", "kind": "log", "preprocessed": True}, "matrices": ["X", "layers/counts"],
                "n_cells": 100, "plots": ["volcano"], "samples": {"WT": 3, "RA": 3}, **zmap_de.DEFAULTS}

    def test_plots_and_parameters(self):
        plan = self.plan()
        zmap_de.update(plan, "加热图和点图，top 10")
        self.assertEqual(plan["plots"], ["volcano", "heatmap", "dotplot"])
        self.assertEqual(plan["top_n"], 10)
        zmap_de.update(plan, "不要火山图")
        self.assertEqual(plan["plots"], ["heatmap", "dotplot"])
        zmap_de.update(plan, "只要 MA 图")
        self.assertEqual(plan["plots"], ["ma"])
        zmap_de.update(plan, "FDR 0.1，log2FC 1")
        self.assertEqual((plan["fdr"], plan["log2fc"]), (0.1, 1.0))
        zmap_de.update(plan, "用 edgeR，加小提琴图")
        zmap_de.check(plan)
        self.assertEqual(plan["method"], "edger")
        self.assertEqual(plan["plots"], ["ma"])                    # violins are per cell: not for pseudobulk

    def test_pseudobulk_needs_two_groups(self):
        plan = self.plan("pydeseq2")
        plan["groups"] = [None, "RA"]
        with self.assertRaises(zmap_de.NotDifferential):
            zmap_de.check(plan)

    def test_job_spec(self):
        from zmap_annotate_c4 import validate_differential

        plan = self.plan("pydeseq2")
        plan["filters"] = {"celltype": ["a"]}
        plan["plots"] = ["volcano", "heatmap"]
        spec = zmap_de.job_spec(plan)
        validate_differential(spec)
        self.assertTrue(spec["heatmap"])
        self.assertEqual(spec["only"], {"celltype": ["a"]})


@unittest.skipUnless(HALEY, "needs the Haley upload")
class HaleyDETests(unittest.TestCase):
    def test_wilcoxon_plots(self):
        from zmap_analysis import differential_expression
        from zmap_lexicon import lexicon_for

        with h5py.File(HALEY, "r") as dataset:
            plan = zmap_de.plan_de(HALEY, dataset, "harmony_annot 里 PSM 和 notochord 的差异表达，画火山图、MA 图、热图、点图和小提琴图")
            self.assertEqual(plan["method"], "wilcoxon")             # cell types have no replicates
            reply = differential_expression(dataset, {"name": HALEY.name, "upload_id": "x"}, lexicon_for(HALEY, dataset),
                                            zmap_de.analysis_plan(plan))
        kinds = [o["chart"]["kind"] for o in reply["plot_options"]]
        self.assertEqual(kinds, ["volcano", "ma", "expression_heatmap", "dotplot", "violins"])
        self.assertNotIn("chart", reply)

    def test_condition_defaults_to_pseudobulk(self):
        with h5py.File(HALEY, "r") as dataset:
            plan = zmap_de.plan_de(HALEY, dataset, "RA 和 WT 的差异表达基因")
            self.assertEqual((plan["method"], plan["sample_key"], plan["groups"]), ("pydeseq2", "sample", ["WT", "RA"]))
            self.assertIsNone(zmap_de.plan_de(HALEY, dataset, "每个 harmony_annot 的 marker 基因"))


class ReferenceBackgroundTests(unittest.TestCase):
    """The ZMAP reference sample of a projection stays with the annotated file for the threshold view."""

    def test_store_and_read(self):
        import io

        import zmap_threshold as th

        work = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, work)
        path = work / "x.h5ad"
        with h5py.File(path, "w") as dataset:
            dataset.create_group("uns")
        buffer = io.BytesIO()
        np.savez(buffer, x=np.arange(5, dtype=np.float32), y=np.ones(5, np.float32), codes=np.zeros(5, np.int16),
                 names=np.array(["PSM"]))
        cache, th.CACHE = th.CACHE, work / "cache"
        self.addCleanup(setattr, th, "CACHE", cache)
        th.store_background(path, buffer.getvalue(), "annot-" + "0" * 24)
        with h5py.File(path, "r") as dataset:
            x, y, codes, names = th.reference_background(dataset)
        np.testing.assert_array_equal(x, np.arange(5))
        self.assertEqual(names, ["PSM"])
        self.assertTrue((work / "cache" / ("annot-" + "0" * 24 + ".npz")).is_file())
