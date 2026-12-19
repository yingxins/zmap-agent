import re
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import zmap_markers as markers
from zmap_i18n import set_language

HAVE_TABLES = all((markers.MARKER_DIR / f"ZMAP_{level}_consensus_report.csv.zip").is_file() for level in markers.LEVELS)
CJK = re.compile(r"[　-〿一-鿿＀-￯]")


@unittest.skipUnless(HAVE_TABLES, "ZMAP marker tables are not in cache/markers")
class MarkerTests(unittest.TestCase):
    def setUp(self):
        set_language("zh")
        self.exports = tempfile.TemporaryDirectory()
        patcher = mock.patch.object(markers, "EXPORTS", Path(self.exports.name))
        patcher.start()
        self.addCleanup(patcher.stop)
        self.addCleanup(self.exports.cleanup)

    def ask(self, text, context=None):
        return markers.try_markers(Path("uploads"), text, context or {})

    def test_names(self):
        self.assertEqual(markers.find_types("PSM 有哪些 marker"), [("CellType", "presomitic_meso")])
        self.assertEqual(markers.find_types("神经嵴的 marker"), [("Tissue", "neural_crest")])
        self.assertEqual(markers.find_types("neural crest progenitor 的 marker"), [("CellType", "neural_crest_progenitor")])
        self.assertEqual(markers.find_types("slow muscle and fast muscle"),
                         [("CellType", "slow_muscle"), ("CellType", "fast_muscle")])
        self.assertEqual(markers.find_types("cdx4 是高变基因吗"), [])

    def test_focus_genes_follow_the_rule(self):
        rows = markers.table("CellType")["presomitic_meso"]
        focus = markers.focus_genes(rows)
        self.assertEqual(len(focus), markers.FOCUS)
        self.assertEqual(focus[0]["gene"], "tbx6")
        for row in focus:
            self.assertGreaterEqual(row["support_ratio"], 0.8)
            self.assertGreaterEqual(row["frac_in_mean"], 0.3)
            self.assertGreaterEqual(row["enrich_mean"], 4.0)

    def test_routes(self):
        cases = {
            "PSM 有哪些 marker": "markers", "我想研究脊索，你觉得我该专注于哪个基因": "markers",
            "what are the markers of the tailbud": "markers", "presomitic_meso 和 tailbud 怎么区分": "distinguish",
            "tbx6 是哪个细胞类型的 marker": "which_types", "ZMAP 里每个细胞类型的 marker": "overview",
            "有哪些 marker 基因": "which_type",
        }
        for text, op in cases.items():
            with self.subTest(text=text):
                self.assertEqual(self.ask(text)["routing"]["op"], op)
        for text in ("cdx4 是高变基因吗", "RA 和 WT 怎么区分", "每个 leiden 的 marker 基因", "cdx4 在 ZMAP 里哪里表达"):
            with self.subTest(text=text):
                self.assertIsNone(self.ask(text))

    def test_reply_is_grounded_in_the_table(self):
        reply = self.ask("PSM 有哪些 marker")
        rows = markers.table("CellType")["presomitic_meso"]
        self.assertEqual(reply["chart"]["kind"], "markers")
        self.assertEqual(reply["table"]["rows"][0][1], rows[0]["gene"])
        self.assertIn(f"{len(rows):,}", reply["message"])
        self.assertTrue((Path(self.exports.name) / "ZMAP_CellType_presomitic_meso_markers.csv").is_file())

    def test_ranking_word_changes_the_order(self):
        reply = self.ask("presomitic_meso 的特异性 marker")
        ranks = [row[7] for row in reply["table"]["rows"]]
        self.assertEqual(ranks, sorted(ranks))
        self.assertEqual(reply["routing"]["ranking"], "rank_specificity")

    def test_distinguish_lists_exclusive_genes(self):
        reply = self.ask("presomitic_meso 和 tailbud 怎么区分")
        tailbud = {r["gene"] for r in markers.table("CellType")["tailbud"]}
        only_psm = [row[1] for row in reply["table"]["rows"] if row[0] == "presomitic_meso"]
        self.assertTrue(only_psm)
        self.assertFalse(set(only_psm) & tailbud)

    def test_english_has_no_chinese(self):
        set_language("en")
        try:
            for text in ("what are the markers of the tailbud", "which genes distinguish slow muscle from fast muscle",
                         "which cell types is myod1 a marker of", "markers of every cell type in ZMAP"):
                with self.subTest(text=text):
                    reply = self.ask(text)
                    self.assertFalse(CJK.search(reply["message"]), reply["message"])
                    for row in (reply.get("table") or {}).get("rows", []):
                        self.assertFalse(CJK.search(" ".join(map(str, row))), row)
        finally:
            set_language("zh")


class UnavailableTests(unittest.TestCase):
    def test_failed_download_says_how_to_get_it(self):
        with tempfile.TemporaryDirectory() as empty, \
                mock.patch.object(markers, "MARKER_DIR", Path(empty)), \
                mock.patch.object(markers, "_download", side_effect=OSError("blocked")):
            markers.table.cache_clear()
            markers.aliases.cache_clear()
            markers.gene_index.cache_clear()
            try:
                reply = markers.try_markers(Path("uploads"), "PSM 有哪些 marker", {})
            finally:
                markers.table.cache_clear()
                markers.aliases.cache_clear()
                markers.gene_index.cache_clear()
        self.assertEqual(reply["routing"]["op"], "unavailable")
        self.assertIn("curl", reply["message"])


if __name__ == "__main__":
    unittest.main()
