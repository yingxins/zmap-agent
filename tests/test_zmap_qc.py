"""Low-quality cells and genes (zmap_qc): the four scanpy metrics, read in blocks from dense, CSR and CSC matrices,
and the saved copy matching sc.pp.filter_cells followed by sc.pp.filter_genes."""

from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

import zmap_qc


def counts_matrix(seed=0, cells=300, genes=120):
    rng = np.random.default_rng(seed)
    depth = rng.integers(1, 40, size=(cells, 1))
    matrix = rng.poisson(rng.gamma(0.3, 1.0, size=(1, genes)) * depth / 10).astype(np.float32)
    matrix[:20] = 0                       # empty cells
    matrix[20:30, :] = (rng.random((10, genes)) < 0.02)   # cells with very few genes
    matrix[:, :15] = 0                    # genes in no cell
    return matrix


class MetricTests(unittest.TestCase):
    def setUp(self):
        self.matrix = counts_matrix()
        self.keep = (self.matrix > 0).sum(axis=1) >= 5

    def check(self, node):
        n_cells, n_genes = self.matrix.shape
        cell_counts, cell_genes, gene_counts, gene_cells = zmap_qc.metrics(node, n_cells, n_genes)
        np.testing.assert_allclose(cell_counts, self.matrix.sum(axis=1))
        np.testing.assert_array_equal(cell_genes, (self.matrix > 0).sum(axis=1))
        np.testing.assert_allclose(gene_counts, self.matrix.sum(axis=0))
        np.testing.assert_array_equal(gene_cells, (self.matrix > 0).sum(axis=0))
        _, _, kept_counts, kept_cells = zmap_qc.metrics(node, n_cells, n_genes, keep_cells=self.keep)
        np.testing.assert_allclose(kept_counts, self.matrix[self.keep].sum(axis=0))
        np.testing.assert_array_equal(kept_cells, (self.matrix[self.keep] > 0).sum(axis=0))

    def test_every_storage(self):
        from scipy import sparse

        old_block = zmap_qc.BLOCK
        zmap_qc.BLOCK = 37                 # several blocks, one of them partial
        try:
            with tempfile.TemporaryDirectory() as folder, h5py.File(Path(folder) / "m.h5", "w") as handle:
                handle["dense"] = self.matrix
                for name, stored in (("csr", sparse.csr_matrix(self.matrix)), ("csc", sparse.csc_matrix(self.matrix))):
                    group = handle.create_group(name)
                    group.attrs["encoding-type"] = f"{name}_matrix"
                    group["data"], group["indices"], group["indptr"] = stored.data, stored.indices, stored.indptr
                for name in ("dense", "csr", "csc"):
                    with self.subTest(name):
                        self.check(handle[name])
        finally:
            zmap_qc.BLOCK = old_block

    def test_thresholds_in_text(self):
        self.assertEqual(zmap_qc.thresholds_in("min_genes 500 min_cells=5"), {"min_genes": 500, "min_cells": 5})
        self.assertEqual(zmap_qc.thresholds_in("每个细胞至少 300 个基因，每个基因至少 3 个细胞"), {"min_genes": 300, "min_cells": 3})
        self.assertTrue(zmap_qc.wants_qc("去掉低质量的细胞和基因"))
        self.assertTrue(zmap_qc.wants_qc("filter out cells with few genes"))
        self.assertFalse(zmap_qc.wants_qc("算一下双细胞分数"))


class SaveTests(unittest.TestCase):
    def test_matches_scanpy(self):
        try:
            import anndata
            import scanpy as sc
            from scipy import sparse
        except ImportError:
            self.skipTest("anndata / scanpy not installed")
        matrix = counts_matrix(1)
        adata = anndata.AnnData(X=sparse.csr_matrix(matrix))
        adata.obs_names = [f"c{i}" for i in range(matrix.shape[0])]
        adata.var_names = [f"g{i}" for i in range(matrix.shape[1])]
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / ("a" * 32)).mkdir()
            adata.write_h5ad(root / ("a" * 32) / "toy.h5ad")
            result = zmap_qc.apply(root, "a" * 32, {"min_genes": 5, "min_counts": 3, "min_cells": 4, "min_gene_counts": 6})
            saved = anndata.read_h5ad(root / result["upload_id"] / result["name"])
            expected = adata.copy()
            sc.pp.filter_cells(expected, min_genes=5)
            sc.pp.filter_cells(expected, min_counts=3)
            sc.pp.filter_genes(expected, min_cells=4)
            sc.pp.filter_genes(expected, min_counts=6)
            self.assertEqual(list(saved.obs_names), list(expected.obs_names))
            self.assertEqual(list(saved.var_names), list(expected.var_names))
            self.assertTrue((root / ("a" * 32) / "toy.h5ad").is_file())          # the original stays
            with self.assertRaises(zmap_qc.QCError):
                zmap_qc.apply(root, "a" * 32, {"min_genes": 0, "min_counts": 0, "min_cells": 0, "min_gene_counts": 0})


if __name__ == "__main__":
    unittest.main()
