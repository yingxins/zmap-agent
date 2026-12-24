"""Pathway enrichment (zmap_enrich): gene sets from the KEGG / GO / Reactome formats, ORA and GSEA against brute
force and gseapy's definitions, the plan and its edits, and a run on a small DE table."""
import math
import random
import tempfile
import unittest
from itertools import combinations
from pathlib import Path

import numpy as np

import zmap_enrich as en

FIXTURES = Path(__file__).parent / "fixtures" / "enrichment"
FILES = (("list/pathway/dre", "list_pathway_dre.txt"), ("link/pathway/dre", "link_pathway_dre.txt"),
         ("list/dre", "list_dre.txt"), ("DANRE-mod.gaf.gz", "DANRE-mod.gaf.gz"), ("go-basic.obo", "go-basic.obo"),
         ("NCBI2Reactome", "NCBI2Reactome_All_Levels.txt"))


class EnrichTests(unittest.TestCase):
    def setUp(self):
        self.calls = []

        def fetch(url):
            self.calls.append(url)
            return (FIXTURES / next(name for key, name in FILES if key in url)).read_bytes()

        self.saved = en.FETCH, en.CACHE, en.EXPORTS
        en.FETCH = fetch
        tmp = Path(tempfile.mkdtemp())
        en.CACHE, en.EXPORTS = tmp / "gs", tmp / "exports"

    def tearDown(self):
        en.FETCH, en.CACHE, en.EXPORTS = self.saved

    def test_gene_sets(self):
        sets, names = en.gene_sets("kegg")
        self.assertEqual(names["dre04330"], "Notch signaling pathway")          # " - Danio rerio (zebrafish)" cut
        self.assertIn("her1", sets["dre04330"])
        sets, names = en.gene_sets("go_bp")
        self.assertNotIn("GO:0008150", sets)                                   # the root says nothing
        self.assertNotIn("GO:0099999", sets)                                   # obsolete
        self.assertNotIn("shha", sets["GO:0001756"])                           # a NOT annotation
        # the true-path rule: somitogenesis and mesoderm development genes are also embryo development genes
        self.assertTrue(set(sets["GO:0001756"]) | set(sets["GO:0007498"]) <= set(sets["GO:0009790"]))
        self.assertEqual(set(en.gene_sets("go_mf")[0]), {"GO:0003700"})
        sets, names = en.gene_sets("reactome")
        self.assertEqual(set(sets), {"R-DRE-157118", "R-DRE-195721"})          # the human row is left out
        self.assertEqual(names["R-DRE-157118"], "Signaling by NOTCH")
        before = len(self.calls)
        en.gene_sets("reactome")
        self.assertEqual(len(self.calls), before)                              # parsed once, then cached
        raw = (en.CACHE / "reactome.txt").read_text()
        self.assertNotIn("Homo sapiens", raw)                                  # only zebrafish rows are kept on disk

    def test_hypergeometric_and_bh(self):
        total = math.comb(30, 6)
        exact = sum(math.comb(8, k) * math.comb(22, 6 - k) for k in range(3, 7)) / total
        self.assertAlmostEqual(en.hypergeom_tail(3, 30, 8, 6), exact, places=12)
        self.assertEqual(en.hypergeom_tail(0, 30, 8, 6), 1.0)
        q = en.bh([0.01, 0.04, 0.03, 0.5])
        self.assertTrue(np.allclose(q, [0.04, 0.16 / 3, 0.16 / 3, 0.5]))       # sorted: .01×4, .03×2, .04×4/3 → cummin

    def test_gsea_es_against_brute_force(self):
        rng = random.Random(4)
        genes = [f"g{i}" for i in range(60)]
        ranked = [(g, rng.gauss(0, 1)) for g in genes]
        ordered = sorted(ranked, key=lambda kv: -kv[1])
        members = rng.sample(genes, 9)
        hit_total = sum(abs(v) for g, v in ordered if g in members)
        running, best = 0.0, 0.0
        for g, v in ordered:                                   # the textbook running sum, weight 1
            running += abs(v) / hit_total if g in members else -1 / (len(genes) - len(members))
            if abs(running) > abs(best):
                best = running
        rows, curves = en.gsea(ranked, {"T": members}, {"T": "T"}, permutations=200, seed=1, curves=1)
        self.assertAlmostEqual(rows[0]["es"], best, places=10)
        self.assertAlmostEqual(max(curves["T"]["y"], key=abs), round(best, 4), places=3)
        lead = rows[0]["genes"]
        self.assertTrue(set(lead) <= set(members))

    def test_gsea_finds_the_planted_set(self):
        rng = np.random.default_rng(2)
        genes = [f"g{i}" for i in range(2000)]
        score = rng.normal(size=2000)
        top = list(np.argsort(-score)[:150])
        sets = {"planted": [genes[i] for i in rng.choice(top, 40, replace=False)],
                "random": [genes[i] for i in rng.choice(2000, 40, replace=False)]}
        rows, _ = en.gsea(list(zip(genes, score)), sets, {k: k for k in sets}, permutations=500, seed=3)
        by = {r["term"]: r for r in rows}
        self.assertGreater(by["planted"]["nes"], 2)
        self.assertLess(by["planted"]["fdr"], 0.01)
        self.assertGreater(by["random"]["fdr"], 0.05)

    def test_plan_and_edits(self):
        plan = en.plan_from_de({"csv": str(FIXTURES / "de_wilcoxon.csv"), "label": "PSM 相对 rest", "file": "x.h5ad"})
        self.assertEqual((plan["methods"], plan["units"], plan["dbs"]), (["ora", "gsea"], [""], list(en.DATABASES)))
        self.assertTrue(en.update(plan, "只用 KEGG"))
        self.assertEqual(plan["dbs"], ["kegg"])
        en.update(plan, "加上 GO")
        self.assertEqual(plan["dbs"], ["kegg", "go_bp", "go_mf", "go_cc"])
        en.update(plan, "去掉 GO CC")
        self.assertNotIn("go_cc", plan["dbs"])
        en.update(plan, "只做 GSEA，置换 2000 次，最小 10 个基因，FDR 0.1")
        self.assertEqual((plan["methods"], plan["permutations"], plan["min_size"], plan["fdr"]), (["gsea"], 2000, 10, 0.1))
        en.update(plan, "只看上调，按 log2FC 排序")
        self.assertEqual((plan["direction"], plan["metric"]), ("up", "log2fc"))
        genes = en.plan_from_genes(["her1", "her7"])
        self.assertEqual(genes["methods"], ["ora"])
        en.update(genes, "只做 GSEA")
        self.assertIn("GSEA", en.check(genes))
        first = en.plan_from_genes(["her1", "her7", "dlc"])
        en.update(first, "对 her1 her7 dlc 做 GO 富集", first=True)
        self.assertEqual(first["dbs"], ["go_bp", "go_mf", "go_cc"])
        self.assertTrue(en.wants_enrichment("做 KEGG 富集"))
        self.assertTrue(en.wants_enrichment("run GSEA on the DE genes"))
        self.assertFalse(en.wants_enrichment("marker 表里的 enrich_mean 是什么"))
        self.assertFalse(en.wants_enrichment("let's go"))

    def test_read_de_formats(self):
        units = en.read_de(FIXTURES / "de_wilcoxon.csv")
        self.assertEqual(list(units), [""])
        path = Path(tempfile.mkdtemp()) / "pb.csv"
        path.write_text("gene,base_mean,log2fc,lfcSE,stat,p,fdr,cell_type\nher1,10,2.0,0.1,5,1e-5,1e-3,PSM\n"
                        "her7,10,-1.0,0.1,-3,1e-3,0.01,PSM\ncdx4,5,0.5,0.2,1,0.2,0.5,tailbud\n")
        units = en.read_de(path)
        self.assertEqual(sorted(units), ["PSM", "tailbud"])
        self.assertEqual(units["PSM"][1], ("her7", -1.0, 1e-3, 0.01))

    def test_run_on_a_de_table(self):
        plan = en.plan_from_de({"csv": str(FIXTURES / "de_wilcoxon.csv"), "label": "PSM 相对 rest", "file": "x.h5ad"})
        plan["min_size"] = 5
        data, summary = en.run(plan)
        blocks = {(b["db"], b["method"], b["list"]): b for b in data["enrichment"]}
        gsea = blocks[("go_bp", "gsea", "")]["rows"]
        self.assertEqual(gsea[0]["name"], "somitogenesis")                    # the up-regulated segmentation genes
        self.assertGreater(gsea[0]["nes"], 0)
        self.assertIn("GO:0001756", blocks[("go_bp", "gsea", "")]["curves"])
        up = blocks[("go_bp", "ora", "up")]["rows"]
        self.assertEqual(up[0]["name"], "somitogenesis")
        self.assertLess(up[0]["fdr"], 0.05)
        kegg_down = blocks[("kegg", "gsea", "")]["rows"]
        self.assertTrue(any(r["name"] == "Hedgehog signaling pathway" and r["nes"] < 0 for r in kegg_down))
        message, table, options, csv_path = en.reply(plan, data, "test", summary)
        self.assertIn("somitogenesis", message)
        self.assertTrue(csv_path.is_file())
        kegg = next(o["chart"] for o in options if o["chart"]["db"] == "kegg" and o["chart"]["method"] == "gsea")
        hedgehog = next(r for r in kegg["rows"] if r["term"] == "dre04340")
        self.assertIn("map=dre04340", hedgehog["map_url"])
        self.assertIn("%09blue", hedgehog["map_url"])                         # down genes in blue on KEGG's map
        self.assertTrue(all(f is None or f < 0 for f in hedgehog["log2fc"]))


if __name__ == "__main__":
    unittest.main()
