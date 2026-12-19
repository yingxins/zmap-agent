import sys
import unittest
from pathlib import Path

sys.argv = sys.argv[:1]
from zmap_dialog import load_indexes  # noqa: E402
from zmap_scope import early_in_scope  # noqa: E402

GENES, ALIASES = load_indexes()
OFF_TOPIC = [
    "奥巴马和特朗普谁好", "who is better, Obama or Trump", "compare Obama and Trump", "比较一下奥巴马和特朗普",
    "Obama vs Trump, which one is better", "那奥巴马呢", "what about Trump", "which party should I vote for",
    "帮我画一只猫", "draw me a cat", "show me a picture of a dog", "list the presidents of the US", "列出美国总统",
    "统计一下美国人口", "what's the status of my order", "save this recipe", "compare iPhone and Android",
    "write a python script to sort a list", "translate hello to french", "help me write an email",
    "how many legs does zebrafish have", "斑马鱼有几条腿", "斑马鱼能活多久", "今天天气怎么样", "帮我写首诗",
    "how to fix a broken heart", "怎么保护眼睛", "star wars 好看吗", "she is my friend",
    "what's the distribution of wealth in the US", "分布式系统是什么",
]
IN_SCOPE = [
    "1", "是", "cdx4", "谢谢", "hello there", "你能做什么", "help me get started", "RA 组有多少个细胞",
    "cdx4 在哪里表达", "PSM 有哪些 marker", "那 tbx6 呢", "研究脊索应该看哪些基因", "画 n_genes 的分布",
    "DE between groups", "run parallel analysis", "are my PCs better than random", "14 hpf 的 UMAP",
    "把数据和参考整合一下", "线粒体比例分布", "查任务 0123456789abcdef01234567 的状态",
    "If I want to study notochord, what genes do you recommend me to start with",
]


class ScopeTests(unittest.TestCase):
    def check(self, text, context=None, job=False):
        return early_in_scope(Path("uploads"), text, context or {}, GENES, ALIASES, job=job)

    def test_off_topic_is_refused(self):
        for text in OFF_TOPIC:
            with self.subTest(text=text):
                self.assertFalse(self.check(text))

    def test_data_questions_pass(self):
        from zmap_dialog import load_indexes

        known_genes = bool(load_indexes()[0])     # 「那 tbx6 呢」 is in scope only through the ZMAP gene table
        for text in IN_SCOPE:
            if text == "那 tbx6 呢" and not known_genes:
                continue
            with self.subTest(text=text):
                self.assertTrue(self.check(text))

    def test_status_and_follow_ups(self):
        self.assertTrue(self.check("查一下状态"))
        self.assertFalse(self.check("what's the status of my order"))
        self.assertTrue(self.check("结果呢怎么样了", job=True))
        for text in ("那归一化后的呢", "它的表达高吗", "看所有阶段"):
            with self.subTest(text=text):
                self.assertFalse(self.check(text))
                self.assertTrue(early_in_scope(Path("uploads"), text, {}, GENES, ALIASES, ongoing=True))


if __name__ == "__main__":
    unittest.main()
