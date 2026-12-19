import json
import re
import unittest
from pathlib import Path

import zmap_batch as batch
from zmap_i18n import set_language

ROOT = Path(__file__).resolve().parent.parent
HALEY = next(ROOT.glob("uploads/*/Haley_14hpf_10pct.h5ad"), None)
CJK = re.compile(r"[一-鿿]")
RESULT = {   # the shape C4 returns (numbers from a real scib-metrics 0.6.3 run on Haley; X_pca is the reference)
    "state": "completed", "n_cells": 838, "n_batches": 6, "n_labels": 25, "left_out": 0,
    "metrics": ["aggregate", "bio", "ilisi", "kbet", "pcr", "scib_batch"], "embeddings": ["X_pca"], "reference": "X_pca",
    "versions": {"scib_metrics": "0.6.3"},
    "scores": {
        "X_pca": {"iLISI": 0.673, "KBET": 0.984, "Graph connectivity": 0.992, "PCR comparison": 0.0, "BRAS": 0.787,
                  "cLISI": 0.983, "Silhouette label": 0.57, "KMeans NMI": 0.728, "KMeans ARI": 0.494,
                  "Isolated labels": 0.56, "Batch correction": 0.687, "Bio conservation": 0.667, "Total": 0.675,
                  "PCR batch variance": 0.012}}}


class MenuTests(unittest.TestCase):
    def test_answers(self):
        self.assertEqual(batch.choice_in("推荐"), {1, 2, 3, 7})
        self.assertEqual(batch.choice_in("1 2 4"), {1, 2, 4})
        for answer in ("123", "1 2 3", "1,2,3", "1、2、3", "选123", "1+2+3", "1 and 2 and 3"):
            with self.subTest(answer=answer):
                self.assertEqual(batch.choice_in(answer), {1, 2, 3})
        self.assertIsNone(batch.choice_in("9"))
        self.assertIsNone(batch.choice_in("8"))
        self.assertEqual(batch.choice_in("scIB 全套"), {7})
        self.assertTrue(batch.menu_answer_attempt("9"))
        self.assertEqual(batch.choice_in("全选"), {7})
        self.assertEqual(batch.choice_in("all"), {7})
        self.assertEqual(batch.choice_in("kbet 和 pcr"), {2, 3})
        self.assertIsNone(batch.choice_in("好的"))
        self.assertEqual(batch.groups_for({7}), ["aggregate", "bio", "ilisi", "kbet", "pcr", "scib_batch"])
        self.assertIn("aggregate", batch.groups_for({6}))
        self.assertIn("bio", batch.groups_for({6}))           # aggregates need both sides

    def test_named_metrics_skip_the_menu(self):
        self.assertEqual(batch.named_metrics("用 scib 算 iLISI 和 kBET"), {1, 2})
        self.assertEqual(batch.named_metrics("评估一下批次效应"), set())
        self.assertEqual(batch.named_metrics("用 scIB 评估批次效应"), set())   # scIB alone: ask which parts


class GlossaryTests(unittest.TestCase):
    def test_each_metric_has_meaning_and_range(self):
        for question, needle in (("iLISI 是什么意思", "(iLISI − 1)/(B − 1)"), ("kBET 的范围是多少", "0–1"),
                                 ("cLISI 怎么理解", "(C − cLISI)/(C − 1)"), ("PCR comparison 是什么", "(校正前 − 校正后)/校正前"),
                                 ("graph connectivity 什么意思", "最大连通分量"), ("BRAS 是什么", "silhouette"),
                                 ("NMI 和 ARI 范围", "随机时约为 0"), ("isolated labels 是什么意思", "稀有"),
                                 ("总分怎么算", "0.4"), ("PCR 是什么意思", "R²")):
            with self.subTest(question=question):
                self.assertTrue(batch.wants_explanation(question))
                self.assertIn(needle, batch.explain(question)["message"])

    def test_menu_groups_and_option_numbers(self):
        for question, keys in (("What does other batch metric mean", "graph,pcr_comparison,bras"),
                               ("生物信号保留是什么意思", "clisi,silhouette,nmi_ari,isolated"),
                               ("4 是什么意思", "graph,pcr_comparison,bras"), ("what does option 6 mean", "aggregate"),
                               ("what is full scIB", "scib")):
            with self.subTest(question=question):
                self.assertTrue(batch.wants_explanation(question))
                self.assertEqual(batch.explain(question)["routing"]["op"], keys)

    def test_not_an_explanation(self):
        self.assertFalse(batch.wants_explanation("用 scib 算 iLISI 和 kBET"))
        self.assertFalse(batch.wants_explanation("这些指标是什么意思"))
        self.assertTrue(batch.wants_explanation("这些指标是什么意思", after_result=True))

    def test_english(self):
        set_language("en")
        try:
            for question in ("what does kBET mean", "what is the range of iLISI", "what do these metrics mean"):
                with self.subTest(question=question):
                    self.assertFalse(CJK.search(batch.explain(question)["message"]))
            self.assertFalse(CJK.search(batch.menu("x.h5ad")))
        finally:
            set_language("zh")


class AdviceTests(unittest.TestCase):
    def test_both_sides_from_the_result(self):
        spec = {"label_key": "harmony_annot", "notes": [], "label_predicted": False}
        text = batch.advice({"data": RESULT, "spec": spec, "name": "Haley"})["message"]
        self.assertIn("批次效应方面", text)
        self.assertIn("生物信号方面", text)
        self.assertIn("不强", text)                          # 1.2% of the variance, kBET 0.98
        self.assertIn("还没有校正后的嵌入", text)             # only the uncorrected X_pca
        self.assertNotIn("未整合", text)
        self.assertIn("KMeans ARI", text)                     # the weakest bio metric is named

    def test_over_correction_and_missing_bio(self):
        data = json.loads(json.dumps(RESULT))
        data["embeddings"].append("X_scVI")
        data["scores"]["X_scVI"] = dict(data["scores"]["X_pca"], **{"Bio conservation": 0.5, "Total": 0.6})
        text = batch.advice({"data": data, "spec": {"label_key": "x", "notes": []}, "name": "d"})["message"]
        self.assertIn("X_scVI 的生物信号保留分比校正前的 X_pca 低了", text)
        data["metrics"] = ["ilisi", "kbet"]
        text = batch.advice({"data": data, "spec": {"label_key": "x", "notes": []}, "name": "d"})["message"]
        self.assertIn("没有算生物信号保留指标", text)

    def test_without_a_result(self):
        text = batch.advice(None)["message"]
        self.assertIn("批次效应方面", text)
        self.assertIn("生物信号方面", text)


class ReplyTests(unittest.TestCase):
    def test_only_chosen_columns(self):
        data = json.loads(json.dumps(RESULT))
        data["metrics"] = ["ilisi", "kbet", "pcr"]
        for key in data["scores"]:
            data["scores"][key] = {m: v for m, v in data["scores"][key].items() if m in ("iLISI", "KBET", "PCR batch variance")}
        reply = batch.reply(data, "bat-" + "0" * 24, "Haley")
        self.assertEqual(reply["chart"]["metrics"], ["iLISI", "KBET"])
        self.assertIsNotNone(reply["chart"]["pcr"])
        self.assertNotIn("总分", reply["message"].split("\n")[2])


@unittest.skipUnless(HALEY, "Haley fixture missing")
class ChooseTests(unittest.TestCase):
    def test_defaults_and_overrides(self):
        spec = batch.choose(HALEY, "评估批次效应")
        self.assertEqual((spec["batch_key"], spec["label_key"]), ("sample", "harmony_annot"))
        self.assertEqual(spec["embeddings"], ["X_pca", "X_pca_harmony"])
        self.assertTrue(any("完全相同" in note for note in spec["notes"]))
        self.assertTrue(any("condition" in note for note in spec["notes"]))     # sample is nested in condition
        spec = batch.choose(HALEY, "批次用 condition，细胞类型用 leiden，只评估 X_pca_harmony")
        self.assertEqual((spec["batch_key"], spec["label_key"], spec["embeddings"]), ("condition", "leiden", ["X_pca_harmony"]))


if __name__ == "__main__":
    unittest.main()


class NextRoundTests(unittest.TestCase):
    """After a Harmony run that left a batch effect: advice names the next Harmony parameters, first."""

    def scores(self, ilisi, kbet, pcr, bio):
        return {"iLISI": ilisi, "KBET": kbet, "PCR batch variance": pcr, "Bio conservation": bio, "Total": 0.5}

    def test_room_to_correct_more(self):
        scores = {"X_pca": self.scores(0.0, 0.07, 0.24, 0.53), "X_pca_harmony": self.scores(0.07, 0.36, 0.07, 0.54)}
        data = {"scores": scores, "embeddings": ["X_pca", "X_pca_harmony"], "reference": "X_pca", "metrics": ["bio"]}
        text = batch.advice({"data": data, "spec": {"label_key": "x", "notes": []}, "name": "d"})["message"]
        self.assertLess(text.index("下一步"), text.index("批次效应方面"))
        self.assertIn("theta 2 → 4", text)
        self.assertIn("去除批次效应，theta 4", text)
        self.assertNotIn("建议做批次校正", text)             # it was corrected already

    def test_over_corrected_and_done(self):
        scores = {"X_pca": self.scores(0.0, 0.07, 0.24, 0.60), "X_pca_harmony": self.scores(0.6, 0.8, 0.01, 0.50)}
        data = {"scores": scores, "embeddings": ["X_pca", "X_pca_harmony"], "reference": "X_pca", "metrics": ["bio"]}
        text = batch.advice({"data": data, "spec": {"label_key": "x", "notes": []}, "name": "d"})["message"]
        self.assertIn("可能校正过度", text)
        scores["X_pca_harmony"]["Bio conservation"] = 0.61
        text = batch.advice({"data": data, "spec": {"label_key": "x", "notes": []}, "name": "d"})["message"]
        self.assertIn("不需要再调参数", text)
