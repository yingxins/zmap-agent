"""ZFIN's curated expression annotations (zmap_zfin) from synthetic files in ZFIN's download format."""

from pathlib import Path
import tempfile
import unittest

import zmap_zfin

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "literature"


class ZfinTests(unittest.TestCase):
    def setUp(self):
        self._cache, self._fetch = zmap_zfin.CACHE, zmap_zfin.FETCH
        zmap_zfin.CACHE = Path(tempfile.mkdtemp())
        self.calls = []

        def fetch(url):
            self.calls.append(url)
            return (FIXTURES / ("zfin_stage_ontology.txt" if "stage" in url else "zfin_wildtype-expression_fish.txt")).read_bytes()
        zmap_zfin.FETCH = fetch

    def tearDown(self):
        zmap_zfin.CACHE, zmap_zfin.FETCH = self._cache, self._fetch

    def test_annotations_and_stages(self):
        rows = zmap_zfin.annotations("CDX4")
        self.assertEqual(len(rows), 6)
        self.assertEqual(len(self.calls), 2)                       # downloaded once
        zmap_zfin.annotations("cdx4")
        self.assertEqual(len(self.calls), 2)
        tail = next(r for r in rows if r["super"] == "tail bud")
        self.assertEqual((tail["begin_hours"], tail["end_hours"]), (10.33, 13.66))
        self.assertEqual(sum(zmap_zfin.in_zmap_time(r) for r in rows), 5)        # the adult intestine is outside
        grouped = zmap_zfin.by_anatomy(rows)
        self.assertEqual(grouped[0][:2], ("presomitic mesoderm", 2))
        self.assertEqual(zmap_zfin.annotations("nosuchgene"), [])

    def test_zmap_cells(self):
        rows = [r for r in zmap_zfin.annotations("cdx4") if zmap_zfin.in_zmap_time(r)]
        named = {name for _, name in zmap_zfin.zmap_cells(rows)}
        self.assertTrue({"tailbud", "presomitic_meso", "forerunner_cells"} <= named)
        self.assertNotIn("mesoderm_progenitor", named)            # 「presomitic mesoderm」 is not also 「mesoderm」

    def test_answer(self):
        answer = zmap_zfin.answer("cdx4")
        self.assertIn("https://zfin.org/ZDB-GENE-980526-330/expression", answer["message"])
        self.assertEqual(answer["table"]["rows"][0][0], "presomitic mesoderm")
        self.assertTrue(zmap_zfin.wants_zfin("ZFIN 里 cdx4 在哪里表达"))


if __name__ == "__main__":
    unittest.main()
