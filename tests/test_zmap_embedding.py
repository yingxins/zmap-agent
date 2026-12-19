"""Embedding plots of an upload's obsm (X_umap, X_pca, …)."""

import unittest

from zmap_embedding import NotEmbedding, _components, choose_key, wants_embedding

KEYS = {"X_pca": (10, 50), "X_pca_harmony": (10, 50), "X_umap": (10, 2), "X_umap_zmap": (10, 2)}


class EmbeddingTests(unittest.TestCase):
    def test_cue(self):
        for text in ("画 X_umap", "plot the PCA colored by condition", "show me the umap", "主成分图", "cdx4 的 UMAP"):
            self.assertTrue(wants_embedding(text), text)
        for text in ("UMAP 有几维", "how many dimensions does X_pca have", "cdx4 的表达", "zmap_cluster 有哪些值"):
            self.assertFalse(wants_embedding(text), text)

    def test_key(self):
        self.assertEqual(choose_key("画 umap", KEYS), "X_umap")
        self.assertEqual(choose_key("画 x_umap_zmap", KEYS), "X_umap_zmap")
        self.assertEqual(choose_key("plot the pca", KEYS), "X_pca")
        self.assertEqual(choose_key("harmony 的 pca", KEYS), "X_pca_harmony")
        self.assertEqual(choose_key("x_pca_harmony 按 sample 着色", KEYS), "X_pca_harmony")
        with self.assertRaises(NotEmbedding):
            choose_key("show tsne", KEYS)

    def test_components(self):
        self.assertEqual(_components("pca", 50), (0, 1))
        self.assertEqual(_components("pc3 和 pc4", 50), (2, 3))
        self.assertEqual(_components("pc2 vs pc5", 50), (1, 4))
        with self.assertRaises(NotEmbedding):
            _components("pc3 和 pc4", 2)


if __name__ == "__main__":
    unittest.main()
