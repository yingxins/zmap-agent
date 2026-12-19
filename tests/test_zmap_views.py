"""PCA permutation test, kept gene panels, and the UMAP side-by-side with ZMAP."""

import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


def _structured_upload(folder, n=300, genes=400, seed=0):
    """Counts with three real groups (a few dozen marker genes each) plus noise, and a UMAP."""
    import anndata as ad
    import pandas as pd

    rng = np.random.default_rng(seed)
    groups = np.repeat([0, 1, 2], n // 3)
    rate = np.full((n, genes), 0.5)
    for g in range(3):
        rate[groups == g, g * 40:(g + 1) * 40] = 6.0
    counts = rng.poisson(rate).astype(np.float32)
    obs = pd.DataFrame({"cell_type": pd.Categorical(np.array(["psm", "neural", "periderm"])[groups])},
                       index=[f"c{i}" for i in range(n)])
    var = pd.DataFrame(index=[f"zg{i:03d}" for i in range(genes)])
    data = ad.AnnData(X=counts, obs=obs, var=var)
    data.obsm["X_umap"] = rng.normal(size=(n, 2)) + groups[:, None] * 4
    path = Path(folder) / "uploads" / ("a" * 32)
    path.mkdir(parents=True)
    data.write_h5ad(path / "toy.h5ad")
    return Path(folder) / "uploads", {"upload_id": "a" * 32, "name": "toy.h5ad"}


class PermutationTests(unittest.TestCase):
    def test_cues_and_options(self):
        from zmap_pca_test import options_in, wants_permutation_test

        for text in ("做一下 PCA 置换检验", "多少个主成分是显著的", "how many PCs are significant? permutation test",
                     "parallel analysis for PCA"):
            self.assertTrue(wants_permutation_test(text), text)
        for text in ("画 PCA", "pca 按 sample 着色", "permutation of labels in my file"):
            self.assertFalse(wants_permutation_test(text), text)
        self.assertEqual(options_in("置换 50 次，用前 30 个 PC"), (50, 30))

    def test_structure_beats_permutation(self):
        from zmap_pca_test import try_permutation_test

        with tempfile.TemporaryDirectory() as temp:
            root, file = _structured_upload(temp)
            reply = try_permutation_test(root, "PCA 置换检验 置换 10 次 前 20 个 PC", file)
        query = reply["routing"]["query"]
        self.assertEqual(query["permutations"], 10)
        self.assertGreaterEqual(query["leading"], 2)        # three groups → at least two real components
        self.assertLess(query["leading"], 20)
        self.assertEqual(reply["chart"]["kind"], "pca_permutation")


class GenePanelTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root, self.file = _structured_upload(self.temp.name)
        import zmap_gene_panels

        self.patch = patch.object(zmap_gene_panels, "STORE", Path(self.temp.name) / "cache" / "panels.json")
        self.patch.start()

    def tearDown(self):
        self.patch.stop()
        self.temp.cleanup()

    def test_genes_drawn_on_a_umap_are_kept_and_removable(self):
        from zmap_embedding import try_embedding
        from zmap_gene_panels import panels, remove, try_gallery

        first = try_embedding(self.root, "画 X_umap 按 zg001 着色", self.file)
        self.assertEqual([o["chart"]["kind"] for o in first["plot_options"]], ["embedding", "gene_panels"])
        context = {**self.file, **first["dataset_context"]}
        self.assertEqual(context["embedding"], "X_umap")
        second = try_embedding(self.root, "zg045 呢", context)                 # follow-up on the same UMAP
        gallery = second["plot_options"][1]["chart"]
        self.assertEqual([p["gene"] for p in gallery["panels"]], ["zg045", "zg001"])
        self.assertIsNone(try_embedding(self.root, "zg045 呢", self.file))      # no UMAP before: not a plot request
        remove(self.file["upload_id"], "zg001")
        self.assertEqual([e["gene"] for e in panels(self.file["upload_id"])], ["zg045"])
        listed = try_gallery(self.root, "看看之前画过的基因", self.file)
        self.assertEqual(len(listed["chart"]["panels"]), 1)


class SideBySideTests(unittest.TestCase):
    def test_compare_offers_umaps_side_by_side(self):
        from zmap_analysis import try_analysis

        def portal(scope):
            rows = [{"cell_type": name, "mean_display_log_tpm": value, "n_cells": 100}
                    for name, value in (("psm", 3.0), ("neural", 1.0), ("periderm", 0.2))]
            return {"state": "completed", "expression_by_cell_type": rows}

        with tempfile.TemporaryDirectory() as temp:
            root, file = _structured_upload(temp)
            reply = try_analysis(root, "把我的数据和 ZMAP 里 zg001 的表达对比一下", file, portal=portal)
        kinds = [o["chart"]["kind"] for o in reply["plot_options"]]
        self.assertEqual(kinds, ["gene_compare", "comparison"])
        side = reply["plot_options"][0]["chart"]
        self.assertEqual(side["zmap_request"]["gene"], "zg001")
        self.assertIn("左：", side["explanation"])
        self.assertIn("右：", side["explanation"])
        self.assertIn("psm", side["explanation"])


if __name__ == "__main__":
    unittest.main()


class CrosstabTests(unittest.TestCase):
    def test_own_cell_types_against_zmap(self):
        from zmap_annotate import write_annotated
        from zmap_crosstab import _agreement, try_crosstab, wants_crosstab

        self.assertTrue(wants_crosstab("对比zmap的celltype和现在的数据已有的celltype，希望可以列出表格和heatmap"))
        self.assertTrue(wants_crosstab("confusion matrix of my cell types vs ZMAP predicted labels"))
        for text in ("ZMAP_CellType 有多少种", "把我的数据和 ZMAP 里 cdx4 的表达对比一下", "cdx4 在 ZMAP 里哪里表达"):
            self.assertFalse(wants_crosstab(text), text)
        self.assertAlmostEqual(_agreement(np.array(list("aabb")), np.array(list("xxyy")))[0], 1.0)
        with tempfile.TemporaryDirectory() as temp:
            root, file = _structured_upload(temp)
            source = root / file["upload_id"] / file["name"]
            mapping = {"psm": "presomitic_meso", "neural": "spinal_cord_progenitor", "periderm": "periderm"}
            import anndata as ad
            own = ad.read_h5ad(source).obs["cell_type"].astype(str).tolist()
            rows = [{"cell_id": f"c{i}", "celltype_thr": "unassigned" if i % 10 == 0 else mapping[label],
                     "celltype_prob": 0.9} for i, label in enumerate(own)]
            upload_id, name, _ = write_annotated(root, source, rows, {"run_id": "annot-t"})
            reply = try_crosstab(root, "对比 ZMAP 的细胞类型和原有的 celltype", {"upload_id": upload_id, "name": name})
            declined = try_crosstab(root, "对比 ZMAP 的细胞类型和原有的 celltype", file)
        self.assertEqual(reply["routing"]["query"]["column"], "cell_type")
        self.assertEqual(reply["routing"]["query"]["ari"], 1.0)
        self.assertEqual(reply["chart"]["kind"], "heatmap")
        self.assertEqual(reply["chart"]["columns"][-1], "unassigned")
        first = {row[0]: row[2] for row in reply["table"]["rows"]}
        self.assertEqual(first["psm"], "presomitic_meso")
        self.assertIn("模型预测值", reply["message"])
        self.assertEqual(declined["routing"]["op"], "celltype_crosstab_declined")
