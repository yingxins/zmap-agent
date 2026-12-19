"""The local model as dispatcher: which messages reach it, and how its free answers are checked."""

import unittest

from zmap_agent import clean, enabled, is_question


class QuestionTests(unittest.TestCase):
    def test_questions_and_commands(self):
        for text in ("UMAP 和 PCA 有什么区别？", "What's the difference between Harmony and scVI?", "iLISI 是什么意思",
                     "为什么要去除批次效应", "should I use theta 4", "这个结果说明什么"):
            self.assertTrue(is_question(text), text)
        for text in ("帮我去除批次效应", "画 UMAP", "run harmony", "Can you plot the UMAP coloured by condition?",
                     "能帮我画个 UMAP 吗", "去除批次效应，theta 4", "保存"):
            self.assertFalse(is_question(text), text)

    def test_switch(self):
        self.assertFalse(enabled({"agent_engine": "off"}))


class GroundingTests(unittest.TestCase):
    CONTEXT = "Selected file: x.h5ad\n838 cells x 27765 genes\nEvidence: batch mixing 0.005 -> 0.287"

    def test_numbers_must_come_from_the_context(self):
        answer = ("Harmony 校正了主成分。\n这份数据有 838 个细胞，混合度从 0.005 升到 0.287。\n"
                  "校正后 iLISI 是 0.42。三种方法各有长处。")
        text = clean(answer, self.CONTEXT)
        self.assertIn("838 个细胞", text)
        self.assertIn("0.287", text)
        self.assertNotIn("0.42", text)                 # not in the context: dropped
        self.assertIn("三种方法各有长处", text)
        self.assertIn("Harmony 校正了主成分", text)

    def test_small_counts_pass(self):
        self.assertEqual(clean("There are 3 methods.", self.CONTEXT), "There are 3 methods.")
        self.assertEqual(clean("It took 45 minutes.", self.CONTEXT), "")


if __name__ == "__main__":
    unittest.main()
