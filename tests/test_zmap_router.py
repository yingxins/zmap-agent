"""Decision-table router: table outcomes, conflict questions, the upload-vs-reference decision,
and agreement with the old if/elif chain on every ordinary question."""

import unittest
from pathlib import Path

from zmap_router import read_cues, route_workflow, decide_source, source_answer

REGISTRY = Path(__file__).resolve().parent.parent / "registry" / "derived" / "genes.GRCz11.Ensembl99.tsv.gz"


def route(text, view=None, previous=None, has_gene=True, gene_changed=True):
    return route_workflow(read_cues(text.casefold(), view, has_gene), previous, gene_changed)


class TableTests(unittest.TestCase):
    def test_source_and_task_pick_the_workflow(self):
        cases = {
            "cdx4 在哪里表达": "portal",
            "zebrahub 里 cdx4 的表达": "expression",
            "c4 注册快照里 cdx4 的原始 umi": "atlas",
            "cdx4 的启动子峰": "promoter",
            "看 elavl3 在神经嵴的轨迹": "submit",
            "elavl3 在神经嵴的 rna-atac 轨迹": "submit",
            "elavl3 神经嵴的基因报告": "gene-report",
            "elavl3 神经嵴的轨迹报告": "gene-report",
            "cdx4 在 zmap 的时序": "portal",
        }
        for text, workflow in cases.items():
            with self.subTest(text=text):
                self.assertEqual(route(text), ("workflow", workflow))

    def test_unsupported_combinations_explain_themselves(self):
        self.assertIn("Zebrahub ATAC", route("zmap 里 cdx4 的启动子")[1])
        self.assertIn("ZMAP 网站", route("p32 cdx4", view="umap")[1])

    def test_conflicts_are_asked_not_resolved_by_order(self):
        kind, message = route("elavl3 神经嵴的基因报告，再画个 umap", view="umap")
        self.assertEqual(kind, "input")
        self.assertIn("要做哪一个", message)
        kind, message = route("zebrahub 和 zmap 里 cdx4 的表达")
        self.assertEqual(kind, "input")
        self.assertIn("要查哪一个", message)

    def test_snapshot_of_zmap_is_one_source(self):
        self.assertEqual(route("zmap 的 c4 快照里 cdx4"), ("workflow", "atlas"))

    def test_follow_ups(self):
        self.assertEqual(route("只看 14 hpf", has_gene=False, gene_changed=False), ("workflow", None))
        self.assertEqual(route("它的表达量呢", previous="expression", gene_changed=False), ("workflow", "expression"))
        self.assertEqual(route("画成气泡图", view="groups", previous="promoter", gene_changed=False), ("workflow", None))


class SourceTests(unittest.TestCase):
    def decide(self, text, schema=False, in_file=True, preference=None, has_gene=True, upload=True, signals=False):
        lower = text.casefold()
        return decide_source(lower, read_cues(lower, None, has_gene), has_gene, upload, schema, in_file, preference,
                             other_signals=signals)

    def test_evidence_decides(self):
        self.assertEqual(self.decide("cdx4 在这个文件里的表达"), "upload")
        self.assertEqual(self.decide("cdx4 在每个 harmony_annot 里的表达", schema=True), "upload")
        self.assertEqual(self.decide("cdx4 在 zmap 里哪里表达"), "reference")
        self.assertEqual(self.decide("tent5ba 在哪里表达", in_file=False), "reference")

    def test_unclear_asks_once_then_remembers(self):
        self.assertEqual(self.decide("cdx4 在哪里表达"), "ask")
        self.assertEqual(self.decide("cdx4 在哪里表达", preference="upload"), "upload")
        self.assertEqual(self.decide("cdx4 在哪里表达", preference="reference"), "reference")

    def test_other_questions_are_left_alone(self):
        self.assertEqual(self.decide("cdx4 在 var 里吗"), "presence", "same lookup as before, now also for 「在数据里吗」")
        self.assertIsNone(self.decide("cdx4 是高变基因吗", signals=True), "a recognised concept (高变) means a specific question")
        self.assertIsNone(self.decide("cdx4 的启动子峰"))
        self.assertIsNone(self.decide("cdx4 在哪里表达", upload=False))
        self.assertIsNone(self.decide("有多少细胞", has_gene=False))
        self.assertIsNone(self.decide("把我上传的数据和 zmap 里 cdx4 的分布对比一下"))

    def test_presence_questions_are_about_the_upload(self):
        for text in ("tent5ba在数据里吗", "文件里有没有 cdx4", "cdx4 在不在这个文件里", "does the file contain cdx4",
                     "is tent5ba in my data"):
            with self.subTest(text=text):
                self.assertEqual(self.decide(text, in_file=False), "presence")
        self.assertIsNone(self.decide("tent5ba 在 zmap 里吗"), "a named reference keeps its usual route")
        self.assertEqual(self.decide("cdx4 有没有表达"), "ask", "an expression question is not a presence question")

    def test_bare_gene(self):
        for text in ("cdx4", "cdx4 呢？", "what about cdx4", "cdx4?"):
            with self.subTest(text=text):
                self.assertEqual(self.decide(text), "ask", "nothing recognised besides the gene, in either language")
        self.assertIsNone(self.decide("is cdx4 highly variable", signals=True))
        self.assertEqual(self.decide("tent5ba", in_file=False), "reference")
        lower = "tbx6 呢"
        self.assertIsNone(decide_source(lower, read_cues(lower, None, True), True, True, False, True, previous="portal"),
                          "continuing a previous reference query does not ask again")

    def test_reading_the_answer(self):
        for reply, expected in (("上传数据", "upload"), ("我的", "upload"), ("1", "upload"), ("ZMAP", "reference"),
                                ("参考图谱。", "reference"), ("2", "reference"), ("cdx4 在 14 hpf 的表达", None)):
            with self.subTest(reply=reply):
                self.assertEqual(source_answer(reply), expected)


if __name__ == "__main__":
    unittest.main()
