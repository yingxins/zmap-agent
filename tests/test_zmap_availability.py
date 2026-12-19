"""「数据里有没有 X」: what the upload already holds."""

import unittest

from zmap_availability import wants_availability


class AvailabilityCueTests(unittest.TestCase):
    def test_cue(self):
        for text in ("is the doublet score available in this dataset?", "数据里有没有 doublet score", "有双细胞分数吗",
                     "is there a umap?", "does this dataset have cell type annotations?", "这个文件有高变基因吗"):
            self.assertTrue(wants_availability(text), text)
        for text in ("有多少双细胞", "how many doublets are there", "画 umap", "calculate the doublet score"):
            self.assertFalse(wants_availability(text), text)


if __name__ == "__main__":
    unittest.main()
