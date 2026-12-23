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
            if "fullTextXML" in url:
                if "PMC9000001" in url:
                    return (FIXTURES / "fulltext_PMC9000001.xml").read_bytes()
                raise lit.LiteratureError("not found", 404)
            if "/references" in url:
                path = FIXTURES / f"references_{url.split('/references')[0].rsplit('/', 1)[-1]}.json"
                return path.read_bytes() if path.is_file() else b'{"hitCount": 0, "referenceList": {"reference": []}}'
            return europepmc(url)
        lit.FETCH = fetch
        self._figures, self._image = lit.FIGURE_CACHE, lit.FETCH_IMAGE
        lit.FIGURE_CACHE = lit.CACHE / "figures"

    def tearDown(self):
        lit.FETCH, lit.CACHE = self._fetch, self._cache
        lit.FIGURE_CACHE, lit.FETCH_IMAGE = self._figures, self._image

    def test_method_checked_in_methods_or_introduction(self):
        """「用 single cell 的论文」: a paper counts when its abstract, Methods or the Introduction's last paragraph
        says it used single-cell sequencing; a mention elsewhere, or a single-cell suspension for FACS, does not."""
        def jats(intro, methods, results="cdx4 is expressed in the tailbud of zebrafish embryos at 10 hpf."):
            return (f"<article><body><sec><title>Introduction</title><p>{'Background on posterior body patterning. ' * 2}</p>"
                    f"<p>{intro}</p></sec><sec><title>Results</title><p>{results} Previous single-cell RNA-seq atlases "
                    f"exist.</p></sec><sec sec-type='materials|methods'><title>Materials and methods</title>"
                    f"<p>{methods}</p></sec></body></article>").encode()
        texts = {
            "PMC1": jats("Here we used single-cell RNA sequencing to follow tailbud cells.", "Fish were raised at 28.5 C as usual."),
            "PMC2": jats("Here we study cdx4 in the tailbud.", "Libraries were made with the 10x Genomics Chromium v3 kit."),
            "PMC3": jats("Here we study cdx4 in the tailbud.", "A single-cell suspension was sorted by FACS for qPCR."),
        }

        def fetch(url):
            for pmcid, raw in texts.items():
                if f"/{pmcid}/fullTextXML" in url:
                    return raw
            raise lit.LiteratureError("not found", 404)
        lit.FETCH = fetch
        paper = {"title": "Cdx4 in the tailbud", "abstract": "We study cdx4 in zebrafish.", "open_access": True}
        papers = [dict(paper, pmcid="PMC1"), dict(paper, pmcid="PMC2"), dict(paper, pmcid="PMC3"),
                  dict(paper, pmcid="", open_access=False),
                  dict(paper, pmcid="", open_access=False, abstract="Using scRNA-seq we profiled cdx4 mutants.")]
        self.assertEqual(lit.parse_jats(texts["PMC1"])["intro_last"],
                         "Here we used single-cell RNA sequencing to follow tailbud cells.")
        request = lit.parse("用 single cell RNA sequencing 研究 cdx4 的论文", self.genes)
        self.assertEqual(request["conditions"], ["single-cell"])
        self.assertIn('("single-cell" OR "single cell" OR scRNA-seq)', lit.query(request))   # the full text, then checked
        self.assertNotIn("TITLE:(\"single", lit.query(request))
        found = lit.verify_methods({"papers": papers, "hits": 5}, request)
        self.assertEqual([p["pmcid"] for p in found["papers"]], ["PMC1", "PMC2", ""])
        self.assertEqual(found["checked"], {"labels": ["single-cell"], "read": 5, "kept": 3,
                                            "by": {"intro": 1, "methods": 1, "abstract": 1}, "mentioned": 1, "unknown": 1})
        self.assertIn("方法部分", found["papers"][1]["method_note"])
        self.assertIn("1 篇只是提到", lit.checked_line(found))
        plain = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        self.assertIs(lit.verify_methods({"papers": papers, "hits": 5}, plain)["papers"], papers)

    def test_study_map(self):
        """「这些研究的逻辑图」: by year, an arrow when a later paper cites an earlier one, coloured by what the two say
        at a place they share; opposite findings are shown even without a citation."""
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        found = lit.search(request)
        texts = lit.read_fulltexts(found["papers"])
        self.assertTrue(lit.wants_study_map("画一下这些研究的逻辑图"))
        self.assertTrue(lit.wants_study_map("how do these studies connect?"))
        self.assertFalse(lit.wants_study_map("cdx4 在尾芽里的表达"))
        message, chart = lit.study_map(found, request, "画一下这些研究的逻辑图", self.genes, texts)
        self.assertEqual(chart["kind"], "study_map")
        self.assertEqual([n["number"] for n in chart["nodes"]], [1, 2, 3])            # 2008, 2015, 2023
        edges = {(e["from"], e["to"]): e for e in chart["edges"]}
        self.assertEqual(set(edges), {(1, 2), (1, 3), (2, 3)})
        self.assertEqual((edges[(1, 2)]["relation"], edges[(1, 2)]["places"]), ("same", ["tailbud"]))
        self.assertTrue(all(e["cites"] for e in edges.values()))
        self.assertIn("只发送了论文编号", message)
        self.assertTrue(any("/90000002/references" in url for url in self.calls))
        tail = next(n for n in chart["nodes"] if n["number"] == 1)["findings"]
        self.assertTrue(any(f.get("figure", {}).get("label") == "Fig. 1" for f in tail))  # a legend brings its figure
        # opposite findings at the same place: drawn without a citation; a role after an expression: a follow-up
        papers = [{"title": "A", "abstract": "In zebrafish, cdx4 is expressed in the notochord at 10 hpf.", "year": "2001",
                   "source": "MED", "id": "1", "pmid": "1", "url": "u1", "authors": "Lee A, Kim B"},
                  {"title": "B", "abstract": "In zebrafish embryos, cdx4 expression was not detected in the notochord.",
                   "year": "2005", "source": "MED", "id": "2", "pmid": "2", "url": "u2", "authors": "Park C"},
                  {"title": "C", "abstract": "Zebrafish Cdx4 regulates notochord cell differentiation.", "year": "2010",
                   "source": "MED", "id": "3", "pmid": "3", "url": "u3", "authors": "Chen D"}]
        lit.FETCH = lambda url: (b'{"referenceList": {"reference": [{"id": "1", "source": "MED"}]}}' if "/3/" in url
                                 else b'{"referenceList": {"reference": []}}')
        _, chart = lit.study_map({"papers": papers}, dict(request, types=[]), "研究脉络", self.genes)
        edges = {(e["from"], e["to"]): e for e in chart["edges"]}
        self.assertEqual((edges[(1, 2)]["relation"], edges[(1, 2)]["cites"]), ("opposite", False))
        self.assertEqual((edges[(1, 3)]["relation"], edges[(1, 3)]["cites"]), ("follows_up", True))
        self.assertNotIn((2, 3), edges)                  # neither a citation nor a contradiction
        self.assertEqual(chart["nodes"][0]["author"], "Lee A")
        message, chart = lit.study_map({"papers": papers[:1]}, request, "研究脉络", self.genes)
        self.assertIsNone(chart)

    def test_fulltext_and_figures(self):
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        found = lit.search(request)
        texts = lit.read_fulltexts(found["papers"])
        self.assertEqual(list(texts), [0])                   # only the open-access paper with a PMC full text
        text = texts[0]
        self.assertEqual(len(text["results"]), 2)            # Results paragraphs, not the legend inside them
        self.assertEqual([f["label"] for f in text["figures"]], ["Fig. 1", "Fig. 2"])
        self.assertEqual(text["license"], "CC BY 4.0")
        items = lit.evidence(found["papers"], request, texts)
        self.assertEqual({e["where"] for e in items if e["paper"] == 0}, {"摘要", "Results", "Fig. 1"})
        shown, intro = lit.figures_for(found, texts, request, "cdx4 在尾芽的图", self.genes)
        self.assertEqual([f["label"] for _, f in shown], ["Fig. 1"])          # Fig. 2's legend has no cdx4
        shown, intro = lit.figures_for(found, texts, request, "第 1 篇的图", self.genes, number=1)
        self.assertEqual(len(shown), 2)
        shown, intro = lit.figures_for(found, texts, request, "第 2 篇的图", self.genes, number=2)
        self.assertEqual(shown, [])
        self.assertIn("PMID 90000002", intro)
        card = lit.figure_cards(found, texts, [(0, texts[0]["figures"][0])])[0]
        self.assertEqual(card["src"], "/literature/figure?pmcid=PMC9000001&href=test.0001.g001")
        self.assertEqual(card["figure_url"], "https://pmc.ncbi.nlm.nih.gov/articles/PMC9000001/figure/fig1/")
        tried = []

        def image(url):
            tried.append(url)
            if "europepmc" in url:
                raise lit.LiteratureError("no")
            return (FIXTURES / "figure.png").read_bytes(), "image/png"
        lit.FETCH_IMAGE = image
        data, kind = lit.figure_image("PMC9000001", "test.0001.g001")
        self.assertEqual((kind, data[:4]), ("image/png", b"\x89PNG"))
        self.assertEqual(len(tried), 2)                      # Europe PMC first, then NCBI PMC
        lit.figure_image("PMC9000001", "test.0001.g001")
        self.assertEqual(len(tried), 2)                      # cached
        with self.assertRaises(lit.LiteratureError):
            lit.figure_image("PMC9000001", "../etc/passwd")
        named = lit.named_types(found["papers"], request, texts)
        spinal = next(c for (level, name), c in named.items() if "spinal_cord" in name)
        notochord = next(c for (level, name), c in named.items() if name == "notochord")
        self.assertGreater(spinal["pos"], 0)                 # 「persists in … spinal cord progenitors but is absent …」
        self.assertGreater(notochord["neg"], 0)
        message, hits = lit.among(found, request, "哪几篇论文显示 cdx4 在 spinal cord 有表达", self.genes, texts)
        self.assertEqual(hits, [0])
        self.assertIn("[[Results · 说有表达]]", message)

    def test_request_from_message(self):
        request = lit.parse("RA 处理后 hoxb7a 在 PSM 的表达，之前的研究怎么说，2015 年以后，不要预印本", self.genes)
        self.assertEqual(request["genes"], ["hoxb7a"])
        self.assertEqual(request["types"], [["CellType", "presomitic_meso"]])
        self.assertEqual(request["conditions"], ["RA"])
        self.assertEqual((request["since"], request["preprints"]), (2015, False))
        self.assertEqual(lit.query(request), 'hoxb7a AND ("presomitic mesoderm" OR PSM) AND '
                                             '(TITLE:"retinoic acid" OR ABSTRACT:"retinoic acid") AND '
                                             '(zebrafish OR "danio rerio") AND PUB_YEAR:[2015 TO 3000] NOT SRC:PPR')
        self.assertIn('"retinoic acid"[tiab]', lit.query(request, "pubmed"))
        # a method is searched in the full text and then checked in each paper (test_method_checked_in_methods_…)
        single = lit.parse("用 single cell RNA sequencing 研究 cdx4 的论文", self.genes)
        self.assertNotIn("TITLE:", lit.query(single))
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
        self.assertTrue(lit.update(request, "50 篇", self.genes))
        self.assertEqual(request["size"], 50)
        self.assertFalse(lit.update(request, "确认", self.genes))

    def test_only_and_new_request_replace(self):
        request = lit.parse("cdx4 在 hindbrain 的表达，文献", self.genes)
        self.assertTrue(lit.update(request, "cdx4在forerunner cell上的表达", self.genes))
        self.assertEqual(request["types"], [["CellType", "forerunner_cells"]])       # replaced, not added
        request["types"].append(["Tissue", "hindbrain"])
        self.assertTrue(lit.update(request, "组织类型只搜forerunner cells", self.genes))
        self.assertEqual(request["types"], [["CellType", "forerunner_cells"]])

    def test_expression_mentions_are_strict(self):
        request = lit.parse("cdx4 文献", self.genes)

        def paper(abstract, title="A zebrafish study"):
            return {"title": title, "abstract": abstract, "pmid": "1", "url": "u", "year": "2020"}
        papers = [
            paper("Two molecules, RA and the Cdx4 transcription factor, have been implicated as important regulators of hindbrain development."),
            paper("Expression profiling showed that Cdx4 and Sall4 coregulate genes that initiate hematopoiesis."),
            paper("In zebrafish, cdx4 is selectively expressed in endocrine delta cells and crucial for their specification."),
            paper("CDX4 is expressed in patients with acute erythroid leukemia.", title="CDX4 in human leukemia"),
        ]
        mentions = lit.expression_mentions(papers, request)
        self.assertEqual({(m["paper"], m["owner"][1], m["kind"]) for m in mentions},
                         {(0, "hindbrain", "role"), (1, "hematopoietic", "role"),     # studied there, not where it is
                          (2, "endocrine_pancreas", "pos")})                          # the human paper is left out

    def test_among_last_results(self):
        request = lit.parse("cdx4 文献", self.genes)
        found = lit.search(request)
        message, hits = lit.among(found, request, "哪两篇论文显示 cdx4 在尾芽有表达", self.genes)
        self.assertEqual(hits, [0, 1])
        self.assertIn("PMID 90000001", message)
        self.assertTrue(lit.asks_among("哪两篇论文显示cdx4在hindbrain上有表达"))
        self.assertTrue(lit.asks_among("which papers show cdx4 in the tailbud"))

    def test_from_recent(self):
        recent = [{"question": "如果我想研究notochord,我该关注哪些基因",
                   "reply": "建议优先研究的基因：1. shha：7/7 项研究支持 2. loxl5b：6/7 项研究支持"}]
        genes, types, mode = lit.from_recent(recent, self.genes)
        self.assertEqual((genes, types, mode), (["shha", "loxl5b"], [["CellType", "notochord"]], "any"))
        request = lit.parse("文献怎么说", self.genes)
        request.update(genes=genes, types=types, gene_mode=mode, words=[], zebrafish=True)
        self.assertEqual(lit.query(request), '(shha OR loxl5b) AND notochord AND (zebrafish OR "danio rerio")')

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
        distribution = [{"cell_type": name, "mean_display_log_tpm": value, "fraction_expressing": share, "n_cells": 500}
                        for name, value, share in (
            ("forerunner_cells", 6.6, 0.95), ("tailbud", 6.2, 0.91), ("mesoderm_progenitor", 5.4, 0.81),
            ("adaxial", 4.7, 0.76), ("presomitic_meso", 4.7, 0.75), ("spinal_cord_progenitor", 2.7, 0.45),
            ("notochord", 2.4, 0.12), ("somites", 0.6, 0.05))]
        lines, facts = lit.compare("cdx4", found["papers"], request, distribution)
        self.assertEqual(sorted(facts["agree"]), ["forerunner_cells", "notochord", "presomitic_meso", "tailbud"])
        # read like the dot plot: spinal_cord_progenitor (45% of its cells) counts, though five others have higher means
        self.assertEqual(facts["zmap_only"], ["mesoderm_progenitor", "adaxial", "spinal_cord_progenitor"])
        self.assertEqual(facts["papers_only"], ["somites"])   # 「somites fail to form」: a role there, not expression
        self.assertIn("· notochord — ZMAP 和文献都说这里不表达", lines)   # 「not detected in the notochord」, 12% in ZMAP
        self.assertEqual([line for line in lines if line.startswith("## ")],
                         ["## ZMAP 和文献一致：", "## ZMAP 有表达，但文献里没有找到：", "## 文献里有，但 ZMAP 里没有表达："])
        self.assertFalse(any(mark in line for line in lines for mark in "（）()→"))
        chart = facts["chart"]
        self.assertEqual(chart["kind"], "literature_compare")
        self.assertEqual([(r["cell_type"], r["category"]) for r in chart["rows"]][:4],
                         [("forerunner_cells", "agree"), ("tailbud", "agree"), ("presomitic_meso", "agree"), ("notochord", "agree")])
        notochord = next(r for r in chart["rows"] if r["cell_type"] == "notochord")
        self.assertEqual((notochord["positive"], notochord["negative"], notochord["share"]), (0, 1, 0.12))
        somites = next(r for r in chart["rows"] if r["cell_type"] == "somites")
        self.assertEqual((somites["role"], somites["positive"]), (1, 0))
        self.assertAlmostEqual(notochord["outside"], (sum(r["n_cells"] * r["fraction_expressing"] for r in distribution)
                                                     - 500 * 0.12) / (len(distribution) * 500 - 500), places=3)
        self.assertEqual(notochord["outside_mean"], round((sum(r["n_cells"] * r["mean_display_log_tpm"] for r in distribution)
                                                           - 500 * 2.4) / (len(distribution) * 500 - 500), 2))
        # with the full text: a paper's sentence about the tailbud from Fig. 1's legend brings Fig. 1 (P5a)
        texts = lit.read_fulltexts(found["papers"])
        _, facts = lit.compare("cdx4", found["papers"], request, distribution, texts)
        tailbud = next(r for r in facts["chart"]["rows"] if r["cell_type"] == "tailbud")
        figure = next(ref["figure"] for ref in tailbud["paper_refs"] if ref.get("figure"))
        self.assertEqual((figure["label"], figure["src"]), ("Fig. 1", "/literature/figure?pmcid=PMC9000001&href=test.0001.g001"))
        spinal = next(r for r in chart["rows"] if r["cell_type"] == "spinal_cord_progenitor")
        if spinal["studies_total"]:                                   # with the ZMAP marker table
            self.assertEqual((spinal["studies"], spinal["studies_total"]), (7, 7))

    def test_report_and_paper(self):
        request = lit.parse("cdx4 在尾芽里的表达，文献怎么说", self.genes)
        found = lit.search(request)
        items = lit.evidence(found["papers"], request)
        text = lit.report("q", request, found, items, [("cdx4 在尾芽表达", [1, 2])], [])
        self.assertIn("· cdx4 在尾芽表达 — [PMID 90000001](https://pubmed.ncbi.nlm.nih.gov/90000001/)、"
                      "[PMID 90000002](https://pubmed.ncbi.nlm.nih.gov/90000002/)", text)
        self.assertNotIn("论文 #", text)
        row = lit.table(found)["rows"][2]
        self.assertEqual(row[4][0]["href"], "https://doi.org/10.1101/test.3")
        self.assertIn("Kupffer's vesicle precursors", lit.paper_detail(found, 3))
        self.assertEqual(lit.paper_number("第3篇讲了什么"), 3)
        self.assertEqual(lit.paper_number("what does paper 2 say"), 2)


if __name__ == "__main__":
    unittest.main()
