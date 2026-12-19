import unittest
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import h5py

from zmap_matches import read_matches
from zmap_metadata import MetadataInput, MetadataRouteMissing, answer_metadata, metadata_request
from zmap_vector import MIN_MARGIN, MIN_SIMILARITY, route


class NormalizedFollowupTests(unittest.TestCase):
    def test_normalization_followup_keeps_gene_and_attribute_context(self):
        with TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            h5ad = root / ("a" * 32) / "fixture.h5ad"
            h5ad.parent.mkdir()
            with h5py.File(h5ad, "w") as file:
                var = file.create_group("var")
                var.create_dataset("_index", data=["cdx4", "tent5ba"])
                var.create_dataset("dispersions", data=[9.5, 6.25])
                var.create_dataset("dispersions_norm", data=[1.5, 0.25])

            first = answer_metadata(root, metadata_request("tent5ba的dispersion是多少"), {"upload_id": "a" * 32})
            self.assertEqual(first["table"]["rows"], [["dispersions", "6.25"]])
            context = first["dataset_context"]
            for question in ("norm之后呢", "norm 以后呢？", "那归一化后的值呢", "norm"):
                with self.subTest(question=question):
                    request = metadata_request(question, context)
                    self.assertIsNotNone(request)
                    answer = answer_metadata(root, request, context)
                    self.assertIn("tent5ba", answer["message"])
                    self.assertEqual(answer["table"]["rows"], [["dispersions_norm", "0.25"]])

            self.assertIsNone(metadata_request("norm之后画图", context))


class GeneSetFollowupTests(unittest.TestCase):
    def test_reference_overlap_uses_previous_flag_intersection(self):
        with TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            h5ad = root / ("b" * 32) / "fixture.h5ad"
            h5ad.parent.mkdir()
            with h5py.File(h5ad, "w") as file:
                var = file.create_group("var")
                var.create_dataset("_index", data=["gene_a", "gene_b", "gene_c", "gene_d"])
                var.create_dataset("mt", data=[True, False, True, True])
                var.create_dataset("highly_variable", data=[True, True, False, True])

            request = metadata_request("有没有哪些基因又是mt又是hvg")
            first = answer_metadata(root, request, {"upload_id": "b" * 32})
            self.assertEqual(first["table"]["rows"], [["gene_a"], ["gene_d"]])
            context = first["dataset_context"]
            reference = {"asset_id": "fixture_reference", "symbols": ["GENE_A", "gene_c"],
                         "gene_ids": ["ENSDARG0001", "ENSDARG0003"]}
            with patch("zmap_gene_sets.reference_gene_sets", return_value=reference):
                overlap = answer_metadata(root, metadata_request("和zmap重叠多少", context), context)
                self.assertIn("MT ∩ HVG 集合与 ZMAP 重叠 1 / 2 个基因", overlap["message"])
                self.assertIn("整份文件与 ZMAP 重叠 2 / 4 个基因", overlap["message"])
                full = answer_metadata(root, metadata_request("全部基因和zmap重叠多少", context), context)
                self.assertEqual(full["dataset_context"]["gene_set"], [])


class RowMatchTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.path = self.root / ("c" * 32) / "fixture.h5ad"
        self.path.parent.mkdir()
        with h5py.File(self.path, "w") as file:
            obs = file.create_group("obs")
            obs.create_dataset("_index", data=[f"cell_{i}" for i in range(60)])
            condition = obs.create_group("condition")
            condition.attrs["encoding-type"] = "categorical"
            condition.create_dataset("codes", data=[i % 2 for i in range(59)] + [-1])
            condition.create_dataset("categories", data=["WT", "RA"])
            obs.create_dataset("predicted_doublets", data=[i == 1 for i in range(60)])
            obs.create_dataset("predicted_doublet", data=[False] * 60)
            var = file.create_group("var")
            var.create_dataset("_index", data=[f"gene_{i}" for i in range(60)])
            var.create_dataset("dispersions_norm", data=[i / 10 for i in range(59)] + [float("nan")])
            hvg = var.create_group("highly_variable")
            hvg.create_dataset("values", data=[i % 2 == 0 for i in range(60)])
            hvg.create_dataset("mask", data=[False] * 59 + [True])

    def answer(self, question):
        return answer_metadata(self.root, metadata_request(question), {"upload_id": "c" * 32})

    def test_gene_and_cell_lists_page_over_matches(self):
        for question, prefix, field in [("哪些基因是高变基因", "gene", "highly_variable"),
                                         ("哪些细胞属于 WT 组", "cell", "condition")]:
            with self.subTest(question=question):
                table = self.answer(question)["table"]
                self.assertEqual(table["kind"], "match_summary")
                self.assertEqual(table["row_total"], 30)
                self.assertEqual(table["note_link"]["view"][2], field)
                self.assertEqual([row[0] for row in table["rows"]], [f"{prefix}_{i}" for i in range(0, 12, 2)])
                page = read_matches(self.path, table["note_link"]["view"], 1)
                self.assertEqual(page["row_start"], 25)
                self.assertEqual([row[0] for row in page["rows"]], [f"{prefix}_{i}" for i in range(50, 60, 2)])

    def test_numeric_and_false_filters_exclude_missing_values(self):
        reply = self.answer("哪些基因的 var.dispersions_norm >= 5")
        self.assertEqual(reply["table"]["row_total"], 9)
        self.assertIn("1 行缺失", reply["message"])
        self.assertEqual(self.answer("哪些基因不是高变基因")["table"]["row_total"], 29)
        self.assertIn("0 个", self.answer("哪些细胞的 obs.predicted_doublet = True")["message"])
        self.assertEqual(self.answer("哪些细胞的 obs.predicted_doublets = True")["table"]["rows"], [["cell_1", "True"]])
        with self.assertRaisesRegex(MetadataInput, "多列 doublet 标记"):
            self.answer("哪些细胞被标记为 doublet")

    def test_parser_lists_rows_through_the_query_layer(self):
        import zmap_parser

        reading = {"kind": "query", "action": "", "op": "list", "agg": "", "column": "", "group_by": "",
                   "filters": [{"column": "obs.condition", "op": "eq", "value": "RA"}]}
        kind, answer, _ = zmap_parser.answer(self.root, "Which cells belong to the RA treatment arm?",
                                             {"upload_id": "c" * 32}, [], lambda *_: dict(reading))
        self.assertEqual(kind, "reply")
        self.assertEqual(answer["table"]["row_total"], 29)
        self.assertEqual(answer["table"]["rows"][0][0], "cell_1")

    def test_parser_cannot_name_a_column_that_does_not_exist(self):
        import zmap_parser

        reading = {"kind": "query", "action": "", "op": "aggregate", "agg": "mean", "column": "obs.invented",
                   "group_by": "", "filters": []}
        kind, answer, _ = zmap_parser.answer(self.root, "average of the invented column", {"upload_id": "c" * 32}, [],
                                             lambda *_: dict(reading))
        self.assertEqual(kind, "unclear")
        self.assertEqual(answer["routing"]["op"], "unclear")


class VectorRoutingTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.active = self.create_upload("a", "active.h5ad", 2)
        self.named = self.create_upload("b", "other.h5ad", 3)

    def create_upload(self, marker, name, genes):
        upload_id = marker * 32
        path = self.root / upload_id / name
        path.parent.mkdir()
        with h5py.File(path, "w") as file:
            var = file.create_group("var")
            var.create_dataset("_index", data=[f"gene_{i}" for i in range(genes)])
            var.create_dataset("feature_types", data=["Gene Expression"] * genes)
        return {"upload_id": upload_id, "name": name}

    def match(self, question, context, ranking):
        with patch("zmap_vector.embedding_model", return_value=nullcontext(lambda _: [None])), \
             patch("zmap_vector.example_index"), patch("zmap_vector.ranked_intents", return_value=ranking):
            return route(self.root, question, context)

    def test_vector_respects_explicit_file_and_forgets_prior_column(self):
        context = {**self.active, "gene": "gene_0", "table": "var", "column": "means"}
        match = self.match("other.h5ad 的基因面板有多大", context, [("genes", 0.96), ("cells", 0.80)])
        self.assertIsNotNone(match)
        self.assertEqual(match.context, self.named)
        answer = answer_metadata(self.root, match.request, match.context)
        self.assertIn("3 个基因特征", answer["message"])

    def test_weak_scores_and_wrong_entities_defer(self):
        for ranking in (
            [("genes", MIN_SIMILARITY - 0.01), ("cells", 0.70)],
            [("genes", 0.96), ("cells", 0.96 - MIN_MARGIN / 2)],
            [("cells", 0.96), ("genes", 0.80)],
        ):
            with self.subTest(ranking=ranking):
                self.assertIsNone(self.match("这个基因面板有多大", self.active, ranking))

    def test_collection_questions_do_not_read_previous_gene_flag(self):
        context = {**self.active, "table": "var", "gene": "gene_0"}
        for question in ("高变基因中哪些属于线粒体基因", "这个高变基因列表有多大"):
            with self.subTest(question=question):
                request = metadata_request(question, context)
                with self.assertRaises(MetadataRouteMissing):
                    answer_metadata(self.root, request, context)
        self.assertEqual(metadata_request("它是高变基因吗", context)[0], "gene_annotation")

    def test_example_similarity_cannot_replace_unknown_scope(self):
        with patch("zmap_vector.embedding_model") as model:
            for question in ("上皮细胞规模多大", "WT 组细胞规模多大", "var 里的细胞总量", "MT 和 HVG 各有多少",
                             "这些基因能在 ZMAP 找到几个", "刚才数值的归一化版本给我看看", "用 C4 画 UMAP"):
                with self.subTest(question=question):
                    self.assertIsNone(route(self.root, question, self.active))
            model.assert_not_called()

    def test_overlap_vector_carries_scope_and_explicit_full_file_override(self):
        ranking = [("overlap", 0.95), ("genes", 0.82)]
        context = {**self.active, "table": "var", "gene_set": ["hvg"]}
        subset = self.match("和 ZMAP 能配上几个基因", context, ranking)
        whole = self.match("全文件能在 ZMAP 配上几个基因", context, ranking)
        self.assertEqual(subset.context["gene_set"], ["hvg"])
        self.assertEqual(subset.request[1], "和 zmap 能配上几个基因")
        self.assertIn("整份数据", whole.request[1])
