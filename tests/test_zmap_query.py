"""The structured query layer: linking, compiling (including refusals) and exact execution."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from zmap_lexicon import lexicon_for
from zmap_query import NotCompiled, compile_query, execute, try_answer

UPLOAD = "e" * 32


def categorical(group, name, codes, categories):
    node = group.create_group(name)
    node.attrs["encoding-type"] = "categorical"
    node.create_dataset("codes", data=codes)
    node.create_dataset("categories", data=categories)


class QueryLayerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = TemporaryDirectory()
        cls.root = Path(cls.directory.name)
        cls.path = cls.root / UPLOAD / "toy.h5ad"
        cls.path.parent.mkdir()
        n = 40
        with h5py.File(cls.path, "w") as file:
            obs = file.create_group("obs")
            obs.attrs["_index"] = "_index"
            obs.attrs["column-order"] = ["condition", "sample", "cell_type", "n_genes", "predicted_doublets",
                                         "predicted_doublet", "ZMAP_CellType"]
            obs.create_dataset("_index", data=[f"cell_{i}" for i in range(n)])
            categorical(obs, "condition", [i % 2 for i in range(n)], ["WT", "RA"])          # RA = odd cells
            categorical(obs, "sample", [i % 4 for i in range(n)], ["s_WT_1", "s_RA_1", "s_WT_2", "s_RA_2"])
            categorical(obs, "cell_type", [0 if i < 10 else 1 for i in range(n)], ["PSM", "neural"])
            categorical(obs, "ZMAP_CellType", [i % 3 for i in range(n)], ["a", "b", "c"])
            obs.create_dataset("n_genes", data=[1000 + 10 * i for i in range(n)])
            obs.create_dataset("predicted_doublets", data=[i in (1, 3, 4) for i in range(n)])
            obs.create_dataset("predicted_doublet", data=[False] * n)
            var = file.create_group("var")
            var.attrs["_index"] = "_index"
            var.attrs["column-order"] = ["highly_variable", "mt", "dispersions_norm"]
            genes = ["cdx4", "tbx6", "mt-co1", "sox2", "actb1"]
            var.create_dataset("_index", data=genes)
            var.create_dataset("highly_variable", data=[True, True, False, False, True])
            var.create_dataset("mt", data=[False, False, True, False, False])
            var.create_dataset("dispersions_norm", data=[1.5, 0.2, -1.0, 3.0, 0.9])
            counts = np.zeros((n, len(genes)))
            counts[:10, 0] = 4.0      # cdx4 expressed only in the first 10 cells (PSM)
            counts[::2, 1] = 2.0      # tbx6 in WT cells
            file.create_group("layers").create_dataset("counts", data=counts)
            file.create_dataset("X", data=counts)

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def setUp(self):
        self.file = h5py.File(self.path, "r")
        self.addCleanup(self.file.close)
        self.lexicon = lexicon_for(self.path, self.file)

    def compile(self, question, context=None):
        return compile_query(question, self.lexicon, context)

    def answer(self, question, context=None):
        return try_answer(self.root, question, {"upload_id": UPLOAD, "name": "toy.h5ad", **(context or {})})

    # ── linking
    def test_roles_resolve_to_this_files_columns(self):
        self.assertEqual([c.name for c in self.lexicon.resolve_role("doublet")][0], "predicted_doublets",
                         "the doublet column that is actually set should win over an all-False one")
        self.assertEqual(self.lexicon.resolve_role("celltype")[0].name, "cell_type")
        self.assertEqual(self.lexicon.resolve_role("ribo"), [])

    # ── compiling
    def test_paraphrases_compile_to_the_same_query(self):
        for question in ("有几个样本", "这些细胞总共来自几份样本", "样本数", "一共几个 sample", "sample 有多少种"):
            with self.subTest(question=question):
                query = self.compile(question)
                self.assertEqual((query.op, query.column), ("distinct", "sample"))

    def test_labels_flags_and_thresholds_become_filters(self):
        query = self.compile("RA 组有多少个双细胞")
        self.assertEqual(query.op, "count")
        self.assertEqual({(f.column, f.op, f.value) for f in query.filters},
                         {("condition", "eq", "RA"), ("predicted_doublets", "eq", True)})
        query = self.compile("n_genes 大于 1200 的细胞有多少")
        self.assertEqual([(f.column, f.op, f.value) for f in query.filters], [("n_genes", "gt", "1200")])

    def test_two_labels_give_one_answer_per_label(self):
        query = self.compile("WT 和 RA 各多少细胞")
        self.assertEqual(query.group_by, "condition")

    def test_refuses_instead_of_guessing(self):
        for question, reason in (("有多少神经元", "神经元"),
                                 ("cdx4 在 ZMAP 参考图谱里哪里表达", "参考图谱"), ("cdx4 和 tbx6 是高变基因吗", "多个基因"),
                                 ("有多少核糖体基因", "核糖体"), ("how many neurons are there", "neurons")):
            with self.subTest(question=question), self.assertRaisesRegex(NotCompiled, reason):
                self.compile(question)

    def test_generic_expression_question_is_left_to_the_reference_route(self):
        with self.assertRaises(NotCompiled):
            self.compile("cdx4 在哪些细胞类型表达")
        self.assertEqual(self.compile("cdx4 在这个文件里的表达").op, "gene_expression")

    def test_fish_without_an_individual_column(self):
        # After 「物种是什么 → 斑马鱼」, 「几条鱼」 asks for individuals; this file does not record them.
        for question in ("这些细胞来自几条鱼", "how many fish do these cells come from", "每条鱼有多少细胞"):
            with self.subTest(question=question):
                reply = self.answer(question)
                self.assertIn("没有记录鱼（个体）编号的列", reply["message"])
                self.assertIn("obs.sample 有 4 个样本", reply["message"])
                self.assertIn("样本数不等于鱼的数量", reply["message"])
        self.assertIsNone(self.answer("这是斑马鱼的数据吗"), "斑马鱼 names the species, not individuals")

    def test_fish_with_an_individual_column(self):
        path = self.root / ("f" * 32) / "fish.h5ad"
        path.parent.mkdir(exist_ok=True)
        with h5py.File(path, "w") as file:
            obs = file.create_group("obs")
            obs.attrs["_index"] = "_index"
            obs.attrs["column-order"] = ["embryo_id", "sample"]
            obs.create_dataset("_index", data=[f"c{i}" for i in range(12)])
            categorical(obs, "embryo_id", [i % 3 for i in range(12)], ["e1", "e2", "e3"])
            categorical(obs, "sample", [0] * 12, ["pool"])
            var = file.create_group("var")
            var.attrs["_index"] = "_index"
            var.attrs["column-order"] = []
            var.create_dataset("_index", data=["cdx4"])
        context = {"upload_id": "f" * 32, "name": "fish.h5ad"}
        for question in ("一共有几条鱼", "how many fish"):
            with self.subTest(question=question):
                self.assertIn("obs.embryo_id 有 3 个不同的值", try_answer(self.root, question, context)["message"])
        reply = try_answer(self.root, "每条鱼有多少细胞", context)
        self.assertEqual(sorted(reply["table"]["rows"]), [["e1", "4"], ["e2", "4"], ["e3", "4"]])

    def test_counting_works_the_same_in_both_languages(self):
        pairs = (("一共几个细胞", "how many cells are there"), ("有几个样本", "how many different samples"),
                 ("RA 组有多少个双细胞", "how many doublets in RA"), ("哪些细胞属于 RA 组", "which cells are in the RA group"))
        for chinese, english in pairs:
            with self.subTest(chinese=chinese):
                self.assertEqual(self.compile(chinese).to_json(), self.compile(english).to_json())

    def test_column_named_zmap_is_still_a_column(self):
        self.assertEqual(self.compile("ZMAP_CellType 有多少种").column, "ZMAP_CellType")

    # ── executing
    def test_exact_counts(self):
        self.assertIn("共 40 个细胞", self.answer("一共几个细胞")["message"])
        self.assertIn("共 2 个细胞", self.answer("RA 组有多少个双细胞")["message"])          # cells 1 and 3
        self.assertIn("共 3 个基因特征", self.answer("有多少高变基因")["message"])
        self.assertIn("共 19 个细胞", self.answer("n_genes 大于 1200 的细胞有多少")["message"])  # 1210 … 1390
        reply = self.answer("WT 和 RA 各多少细胞")
        self.assertEqual(sorted(reply["table"]["rows"]), [["RA", "20"], ["WT", "20"]])

    def test_every_answer_states_its_interpretation(self):
        reply = self.answer("RA 组有多少个双细胞")
        self.assertTrue(reply["message"].startswith("解读："))
        self.assertIn("obs.predicted_doublets = True", reply["message"])
        self.assertEqual(reply["routing"]["method"], "query")

    def test_median_per_group(self):
        reply = self.answer("每个样本的 n_genes 中位数是多少")
        rows = dict(reply["table"]["rows"])
        self.assertEqual(rows["s_WT_1"], "1,180")   # cells 0,4,…,36 → n_genes 1000…1360, median 1180
        self.assertEqual(len(rows), 4)

    def test_grouped_expression(self):
        reply = self.answer("这个文件里 cdx4 在每个 cell_type 里的平均表达")
        rows = {row[0]: row for row in reply["table"]["rows"]}
        self.assertEqual(rows["PSM"][1:], ["4", "10/10"])
        self.assertEqual(rows["neural"][1:], ["0", "0/30"])

    def test_gene_flag_and_gene_set_context(self):
        self.assertIn("cdx4 的 var.highly_variable 为 True", self.answer("cdx4 算 HVG 吗")["message"])
        reply = self.answer("有多少高变基因")
        self.assertEqual(reply["dataset_context"]["gene_set"], ["hvg"])

    def test_intersection_of_flags(self):
        reply = self.answer("有没有哪些基因又是mt又是hvg")
        self.assertIn("共 0 个基因特征", reply["message"])

    def test_recognised_signals_do_not_depend_on_language(self):
        from zmap_query import upload_evidence

        context = {"upload_id": UPLOAD, "name": "toy.h5ad"}
        for question, expected in (("cdx4", False), ("cdx4 呢？", False), ("what about cdx4", False),
                                   ("cdx4 这个基因呢", False), ("cdx4 是高变基因吗", True),
                                   ("is cdx4 highly variable", True), ("cdx4 在 RA 组", True),
                                   ("cdx4 in the RA group", True), ("有多少细胞表达 cdx4", True),
                                   ("how many cells have cdx4", True)):
            with self.subTest(question=question):
                self.assertEqual(upload_evidence(self.root, question, context, "cdx4")[2], expected)

    def test_distribution_questions(self):
        query = self.compile("n_genes 的分布")
        self.assertEqual((query.op, query.column, query.plot), ("distribution", "n_genes", "violin"))
        query = self.compile("boxplot of n_genes by sample")
        self.assertEqual((query.op, query.group_by, query.plot), ("distribution", "sample", "box"))
        self.assertEqual(self.compile("condition 的分布").op, "values", "a category column's distribution is its counts")
        with self.assertRaises(NotCompiled):
            self.compile("画一下")

    def test_distribution_chart_payload(self):
        import base64

        chart = self.answer("n_genes 的分布")["chart"]
        values = np.frombuffer(base64.b64decode(chart["values"]), dtype=np.float32)
        np.testing.assert_array_equal(values, [1000 + 10 * i for i in range(40)])
        self.assertEqual((chart["table"], chart["column"], chart["keep"], chart["integer"]), ("obs", "n_genes", "ge", True))
        chart = self.answer("RA 组 n_genes 的分布")["chart"]
        self.assertTrue(chart["filtered"])
        self.assertEqual(len(np.frombuffer(base64.b64decode(chart["values"]), dtype=np.float32)), 20)
        self.assertEqual(len(np.frombuffer(base64.b64decode(chart["all_values"]), dtype=np.float32)), 40,
                         "threshold counts refer to the whole file, which is what saving filters")
        grouped = self.answer("按 cell_type 画 n_genes 的箱线图")["chart"]
        self.assertEqual(grouped["groups"], ["PSM", "neural"])
        self.assertEqual(self.answer("dispersions_norm 的分布")["chart"]["keep"], "ge")

    def test_returns_none_so_the_old_router_answers(self):
        self.assertIsNone(self.answer("cdx4 的启动子峰"))
        self.assertIsNone(self.answer("你好"))


if __name__ == "__main__":
    unittest.main()
