"""Answer, follow-up or new question (zmap_segment)."""

import time
import unittest

from zmap_dialog import Dialog
from zmap_segment import PAUSE, begin_turn, classify
from zmap_topics import Topic, batch_plan

SPEC = {"batch_key": "sample", "batches": 4, "label_key": "harmony_annot", "labels": 25, "embeddings": ["X_pca"],
        "matrix": "raw", "notes": []}


class SegmentTests(unittest.TestCase):
    def dialog(self):
        dialog = Dialog()
        dialog.turn_no = 2
        dialog.topic = batch_plan(SPEC, (1, 2, 3), "Haley", 2)
        return dialog

    def kind(self, dialog, text, **extra):
        return classify(dialog, text, {}, None, **extra)[0]

    def test_follow_ups(self):
        dialog = self.dialog()
        for text in ("what is the reference pca", "这个评估用了哪些参数", "那 kBET 呢", "and the neighbours?",
                     "为什么用 sample 当批次", "下一步呢", "what does this mean"):
            with self.subTest(text=text):
                self.assertEqual(self.kind(dialog, text), "follow")

    def test_new_questions(self):
        dialog = self.dialog()
        for text in ("画 total_counts 的分布", "by the way, how many cells are there", "另外，cdx4 在哪表达",
                     "evaluate the doublets", "换个问题：有几个样本"):
            with self.subTest(text=text):
                self.assertEqual(self.kind(dialog, text), "new")
        self.assertEqual(self.kind(dialog, "下一步呢", new_topic=True), "new")
        self.assertEqual(self.kind(dialog, "下一步呢", now=time.time() + PAUSE + 1), "new")

    def test_answers_go_to_the_open_question(self):
        dialog = self.dialog()
        dialog.pending_doublets = "x"
        self.assertEqual(self.kind(dialog, "3"), "answer")

    def test_a_chain_keeps_the_topic(self):
        dialog = self.dialog()
        for turn in range(3, 15):
            dialog.turn_no = turn
            begin_turn(dialog, "这说明什么", {}, None)
            self.assertIsNotNone(dialog.topic, turn)
        begin_turn(dialog, "画 n_genes 的分布", {}, None)
        self.assertIsNone(dialog.topic)
        self.assertEqual([t.kind for t in dialog.topics], ["batch_plan"])

    def test_back_to_an_earlier_topic(self):
        dialog = self.dialog()
        begin_turn(dialog, "画 n_genes 的分布", {}, None)
        dialog.topic = Topic("distribution", "n_genes", turn=dialog.turn_no)
        dialog.turn_no += 1
        kind, reason = begin_turn(dialog, "回到刚才的批次评估，参数是什么", {}, None)
        self.assertEqual((kind, reason), ("follow", "back to batch_plan"))
        self.assertEqual(dialog.topic.kind, "batch_plan")
        self.assertEqual([t.kind for t in dialog.topics], ["distribution"])


if __name__ == "__main__":
    unittest.main()
