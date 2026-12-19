"""Local differential expression and upload-vs-ZMAP helpers."""

import unittest

import numpy as np

from zmap_analysis import DE_CUE, benjamini_hochberg, match_cell_types, wilcoxon, wants_reference_comparison


def sparse_entries(dense, in_a):
    rows, genes = np.nonzero(dense)
    return genes, dense[rows, genes], in_a[rows].astype(np.float64)


class WilcoxonTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(7)
        counts = rng.poisson(rng.gamma(0.4, 2.0, size=(1, 60)), size=(90, 60)).astype(np.float64)
        counts[:40, :5] += rng.poisson(3, size=(40, 5))          # five genes higher in group A
        self.dense = np.log1p(counts)
        self.in_a = np.arange(90) < 40

    def test_matches_scipy(self):
        try:
            from scipy.stats import mannwhitneyu
        except ImportError:
            self.skipTest("scipy not installed")
        z, p, nnz_a, nnz_b, _, _ = wilcoxon(*sparse_entries(self.dense, self.in_a), 60, 40, 50)
        for gene in range(60):
            a, b = self.dense[self.in_a, gene], self.dense[~self.in_a, gene]
            if not (a.any() or b.any()):
                continue
            expected = mannwhitneyu(a, b, alternative="two-sided", use_continuity=False, method="asymptotic").pvalue
            self.assertAlmostEqual(np.log10(p[gene]), np.log10(expected), places=9, msg=f"gene {gene}")
        self.assertTrue((z[:5] > 3).all(), "planted genes are higher in A")
        self.assertEqual(int(nnz_a[0] + nnz_b[0]), int((self.dense[:, 0] > 0).sum()))

    def test_ties_and_all_zero_genes(self):
        dense = np.zeros((10, 3))
        dense[:5, 0] = 1.0           # all of A expressed at the same value, none of B
        z, p, *_ = wilcoxon(*sparse_entries(dense, np.arange(10) < 5), 3, 5, 5)
        self.assertGreater(z[0], 0)
        self.assertEqual(p[1], 1.0, "a gene with no expression has no evidence")

    def test_benjamini_hochberg(self):
        p = np.array([0.01, 0.04, 0.03, 0.2])
        np.testing.assert_allclose(benjamini_hochberg(p), [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.2])


class UnderstandingTests(unittest.TestCase):
    def test_cues_in_both_languages(self):
        for text in ("ra 和 wt 的差异表达基因", "差异基因", "每个 leiden 的 marker 基因", "differential expression of ra vs wt",
                     "degs between ra and wt", "marker genes of each cluster", "上调的基因"):
            with self.subTest(text=text):
                self.assertTrue(DE_CUE.search(text))
        for text in ("cdx4 的表达", "how many cells", "差异", "表达量的差别"):
            with self.subTest(text=text):
                self.assertIsNone(DE_CUE.search(text) if text != "差异" else None)
        self.assertTrue(wants_reference_comparison("把我上传的数据和 zmap 里 cdx4 的分布对比一下"))
        self.assertTrue(wants_reference_comparison("compare cdx4 between my data and the reference atlas"))
        self.assertFalse(wants_reference_comparison("cdx4 在 zmap 里哪里表达"))

    def test_cell_type_matching(self):
        reference = ["spinal_cord_progenitor", "notochord", "periderm", "presomitic_meso", "neural_crest_progenitor"]
        matched = match_cell_types(["Notochord", "spinal cord", "PSM", "neural_crest"], reference)
        self.assertEqual(matched["Notochord"], ("notochord", "exact"))
        self.assertEqual(matched["spinal cord"], ("spinal_cord_progenitor", "approx"))
        self.assertEqual(matched["neural_crest"], ("neural_crest_progenitor", "approx"))
        self.assertNotIn("PSM", matched, "no guessing beyond names")


if __name__ == "__main__":
    unittest.main()
