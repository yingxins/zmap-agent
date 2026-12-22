"""Literature search (zmap_literature) on recorded answers in the Europe PMC / PubMed formats — never the network.

The fixtures in tests/fixtures/literature/ are synthetic (marked "test fixture" in their titles), not real papers.
"""

from pathlib import Path
import tempfile
import unittest

import zmap_literature as lit
from zmap_dialog import load_indexes

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "literature"


def europepmc(url):
    return (FIXTURES / "europepmc_cdx4.json").read_bytes()


class LiteratureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.genes = load_indexes()[0]

    def setUp(self):
        self.calls = []
        self._fetch, self._cache = lit.FETCH, lit.CACHE
        lit.CACHE = Path(tempfile.mkdtemp())

        def fetch(url):
            self.calls.append(url)
            return europepmc(url)
        lit.FETCH = fetch

    def tearDown(self):
        lit.FETCH, lit.CACHE = self._fetch, self._cache

    def test_request_from_message(self):
        request = lit.parse("RA 处理后 hoxb7a 在 PSM 的表达，之前的研究怎么说，2015 年以后，不要预印本", self.genes)
        self.assertEqual(request["genes"], ["hoxb7a"])
        self.assertEqual(request["types"], [["CellType", "presomitic_meso"]])
        self.assertEqual(request["conditions"], ["RA"])
        self.assertEqual((request["since"], request["preprints"]), (2015, False))
        self.assertEqual(lit.query(request), 'hoxb7a AND ("presomitic mesoderm" OR PSM) AND "retinoic acid" AND '
                                             '(zebrafish OR "danio rerio") AND PUB_YEAR:[2015 TO 3000] NOT SRC:PPR')
        self.assertIn('hoxb7a[tiab]', lit.query(request, "pubmed"))

    def test_wants(self):
        for text in ("cdx4 在尾芽里的表达，文献怎么说", "what do papers say about tbxta", "has her1 been reported in somites",
                     "之前的研究怎么说", "search pubmed for myod1"):
            self.assertTrue(lit.wants_literature(text), text)
        for text in ("cdx4 在 ZMAP 参考图谱中哪里表达", "map my data onto the reference", "画 UMAP", "RA 和 WT 的差异表达"):
            self.assertFalse(lit.wants_literature(text), text)

    def test_changes_before_sending(self):
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        self.assertTrue(lit.update(request, "加上 RA", self.genes))
        self.assertIn("RA", request["conditions"])
        self.assertTrue(lit.update(request, "去掉尾芽", self.genes))
        self.assertEqual(request["types"], [])
        self.assertTrue(lit.update(request, "30 篇", self.genes))
        self.assertEqual(request["size"], 30)
        self.assertFalse(lit.update(request, "确认", self.genes))

    def test_search_cache_and_evidence(self):
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        found = lit.search(request)
        self.assertEqual((found["source"], found["hits"], len(found["papers"])), ("Europe PMC", 57, 4))
        self.assertEqual(found["papers"][0]["title"], "Caudal genes in the zebrafish tail bud (test fixture)")
        self.assertTrue(found["papers"][2]["preprint"])
        self.assertTrue(lit.search(request)["cached"])
        self.assertEqual(len(self.calls), 1)                  # the second search came from the cache
        items = lit.evidence(found["papers"], request)
        self.assertTrue(items[0]["text"].startswith("Here we show that cdx4 is expressed in the tail bud"))
        self.assertTrue(all("cdx4" in e["text"].casefold() for e in items))
        self.assertNotIn(3, {e["paper"] for e in items})      # the abstract that never names the gene

    def test_pubmed_when_europepmc_fails(self):
        def fetch(url):
            if "europepmc" in url:
                raise lit.LiteratureError("down")
            return (FIXTURES / ("esearch_cdx4.json" if "esearch" in url else "efetch_cdx4.xml")).read_bytes()
        lit.FETCH = fetch
        found = lit.search(lit.parse("cdx4 文献", self.genes))
        self.assertEqual(found["source"], "PubMed")
        self.assertEqual([p["pmid"] for p in found["papers"]], ["90000002", "90000001"])   # PubMed's order
        self.assertEqual(found["papers"][0]["year"], "2015")

    def test_summary_lines_must_cite_what_they_say(self):
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        found = lit.search(request)
        items = lit.evidence(found["papers"], request)
        out = {"lines": [{"text": "cdx4 在尾芽和后部 PSM 表达", "cites": [1]},
                         {"text": "突变体里 99 个体节缺失", "cites": [1]},           # a number no cited sentence has
                         {"text": "没有出处的一句", "cites": []},
                         {"text": "cdx4 和 sox32 一起表达", "cites": [1]},           # sox32 is in [4], not in [1]
                         {"text": "前导细胞同时表达 cdx4 和 sox32", "cites": [4]},
                         {"text": "引用了不存在的句子", "cites": [42]},
                         {"text": "cdx4 在尾芽中未检测到（3）", "cites": [3]},          # [3] is about the notochord
                         {"text": "脊索里检测不到 cdx4（3）", "cites": [3]}]}
        kept = lit.check_lines(out, items, self.genes)
        self.assertEqual([text for text, _ in kept], ["cdx4 在尾芽和后部 PSM 表达", "前导细胞同时表达 cdx4 和 sox32",
                                                "脊索里检测不到 cdx4"])
        self.assertEqual(lit.summarize("q", request, found["papers"], items, None), [])

    def test_compare_with_zmap(self):
        request = lit.parse("cdx4 文献", self.genes)
        found = lit.search(request)
        distribution = [{"cell_type": name, "mean_display_log_tpm": value} for name, value in (
            ("forerunner_cells", 6.6), ("tailbud", 6.2), ("mesoderm_progenitor", 5.4), ("adaxial", 4.7),
            ("presomitic_meso", 4.7), ("spinal_cord_progenitor", 3.0), ("notochord", 2.4), ("somites", 0.6))]
        lines, facts = lit.compare("cdx4", found["papers"], request, distribution)
        self.assertEqual(sorted(facts["agree"]), ["forerunner_cells", "presomitic_meso", "tailbud"])
        self.assertTrue(any(item.startswith("notochord") for item in facts["absent_agree"]))   # "not detected in the notochord"
        self.assertNotIn("somites", " ".join(facts["papers_only"]))     # 「somites fail to form」 is a phenotype
        self.assertEqual(facts["zmap_only"], ["mesoderm_progenitor"])

    def test_report_and_paper(self):
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        found = lit.search(request)
        items = lit.evidence(found["papers"], request)
        text = lit.report("q", request, found, items, [("cdx4 在尾芽表达", [1])], [])
        self.assertIn("· cdx4 在尾芽表达 [1]", text)
        self.assertIn("PMID 90000001", text)
        row = lit.table(found)["rows"][2]
        self.assertEqual(row[4][0]["href"], "https://doi.org/10.1101/test.3")
        self.assertIn("Kupffer's vesicle precursors", lit.paper_detail(found, 3))
        self.assertEqual(lit.paper_number("第3篇讲了什么"), 3)
        self.assertEqual(lit.paper_number("what does paper 2 say"), 2)


if __name__ == "__main__":
    unittest.main()
