"""Answers say when a column was predicted by this agent, and explain empty results instead of a bare 0 / "no"."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from zmap_i18n import use as language


def _small_upload(folder):
    import anndata as ad
    import pandas as pd

    rng = np.random.default_rng(0)
    obs = pd.DataFrame({"condition": pd.Categorical(["WT"] * 6 + ["RA"] * 6),
                        "predicted_doublet": [False] * 12,
                        "predicted_doublets": [False] * 10 + [True] * 2,
                        "n_genes": np.arange(100, 112)},
                       index=[f"c{i}" for i in range(12)])
    var = pd.DataFrame(index=[f"g{i}" for i in range(30)])
    data = ad.AnnData(X=rng.poisson(1, (12, 30)).astype(np.float32), obs=obs, var=var)
    source = Path(folder) / "small.h5ad"
    data.write_h5ad(source)
    return source


class ProvenanceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name) / "uploads"
        self.root.mkdir()
        self.source = _small_upload(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def _annotated(self):
        from zmap_annotate import write_annotated

        rows = [{"cell_id": f"c{i}", "celltype_thr": "psm" if i < 8 else "unassigned", "celltype_prob": 0.9}
                for i in range(12)]
        record = {"run_id": "annot-test", "coverage": {"celltype": {"threshold": 0.5}}}
        upload_id, name, added = write_annotated(self.root, self.source, rows, record)
        return {"upload_id": upload_id, "name": name}, added

    def test_predicted_column_is_marked_in_counts(self):
        from zmap_query import try_answer

        file, added = self._annotated()
        self.assertIn("ZMAP_CellType_predicted", added)
        reply = try_answer(self.root, "每个 ZMAP_CellType_predicted 有多少细胞", file)
        self.assertIn("模型预测值", reply["message"])
        self.assertIn("annot-test", reply["message"])
        self.assertIn("unassigned", reply["message"])
        self.assertEqual(reply["routing"]["predicted"], ["ZMAP_CellType_predicted"])
        plain = try_answer(self.root, "每个 condition 有多少细胞", file)
        self.assertNotIn("模型预测值", plain["message"])

    def test_predicted_column_is_marked_in_availability(self):
        from zmap_availability import try_availability

        file, _ = self._annotated()
        reply = try_availability(self.root, "does this dataset have cell type annotations?", file)
        self.assertIn("本工具预测", reply["message"])

    def test_english(self):
        from zmap_query import try_answer

        file, _ = self._annotated()
        with language("en"):
            reply = try_answer(self.root, "how many cells per ZMAP_CellType_predicted", file)
        self.assertIn("model prediction", reply["message"])


class EmptyResultTests(unittest.TestCase):
    def setUp(self):
        from zmap_uploads import list_saved_datasets  # noqa: F401  (import check)
        import shutil
        import secrets

        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name) / "uploads"
        upload_id = secrets.token_hex(16)
        (self.root / upload_id).mkdir(parents=True)
        shutil.copyfile(_small_upload(self.temp.name), self.root / upload_id / "small.h5ad")
        self.file = {"upload_id": upload_id, "name": "small.h5ad"}

    def tearDown(self):
        self.temp.cleanup()

    def test_zero_names_the_empty_flag_and_its_sibling(self):
        from zmap_query import try_answer

        reply = try_answer(self.root, "predicted_doublet 为 True 的细胞有多少", self.file)
        self.assertIn("共 0 个细胞", reply["message"])
        self.assertIn("这一列没有任何 True", reply["message"])
        self.assertIn("predicted_doublets 有 2 个 True", reply["message"])

    def test_zero_gives_the_observed_range(self):
        from zmap_query import try_answer

        reply = try_answer(self.root, "n_genes 大于 5000 的细胞有多少", self.file)
        self.assertIn("实际范围 100–111", reply["message"])

    def test_zero_from_combination(self):
        from zmap_query import try_answer

        reply = try_answer(self.root, "WT 组有多少个双细胞", self.file)
        self.assertIn("同时满足的为 0", reply["message"])

    def test_not_found_says_where_it_looked(self):
        from zmap_availability import try_availability

        reply = try_availability(self.root, "does this dataset have cell cycle scores?", self.file)
        self.assertTrue(reply["message"].startswith("没有"))
        self.assertIn("查找范围", reply["message"])
        self.assertIn("g2m_score", reply["message"])
        reply = try_availability(self.root, "is there a umap?", self.file)
        self.assertIn("计算 UMAP", reply["message"])
        self.assertIsNone(try_availability(self.root, "这个文件里有没有奇怪的东西", self.file))

    def test_unknown_english_words_are_searched(self):
        from zmap_availability import try_availability

        reply = try_availability(self.root, "is there a batch column?", self.file)
        self.assertIn("batch", reply["message"])
        self.assertTrue(reply["message"].startswith("没有"))


if __name__ == "__main__":
    unittest.main()


class PredictedColouringTests(unittest.TestCase):
    def test_predicted_columns_are_offered_and_projection_is_plotted(self):
        import anndata as ad

        from zmap_annotate import write_annotated
        from zmap_embedding import try_embedding

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp) / "uploads"
            root.mkdir()
            source = _small_upload(temp)
            data = ad.read_h5ad(source)
            for i in range(12):        # many ordinary columns, so the predicted ones would fall past the cap
                data.obs[f"extra_{i}"] = ["a", "b"] * 6
            data.obs = data.obs.astype({f"extra_{i}": "category" for i in range(12)})
            data.obsm["X_umap"] = np.random.default_rng(1).normal(size=(12, 2))
            data.write_h5ad(source)
            rows = [{"cell_id": f"c{i}", "celltype_thr": "psm" if i < 6 else "neural", "celltype_prob": 0.9,
                     "umap_x": float(i), "umap_y": float(-i)} for i in range(12)]
            upload_id, name, _ = write_annotated(root, source, rows, {"run_id": "annot-x"})
            file = {"upload_id": upload_id, "name": name}
            reply = try_embedding(root, "draw the umap", file)
            names = [c["name"] for c in reply["chart"]["colourings"]]
            self.assertIn("ZMAP_CellType_predicted", names)
            self.assertIn("X_umap_zmap", reply["message"])
            projected = try_embedding(root, "画映射结果", file)
            self.assertIn("obsm.X_umap_zmap", projected["message"])
            self.assertIn("映射到 ZMAP UMAP 上的坐标", projected["message"])
            self.assertNotIn("unassigned）", projected["message"].split("X_umap_zmap 是")[1].split("\n")[0])
