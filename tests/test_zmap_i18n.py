"""Reply language: every user-facing Chinese text has an English translation, and replies follow the question."""

import json
import string
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "i18n"))

import extract  # noqa: E402
from zmap_i18n import CATALOG, T, body, detect, polish, use  # noqa: E402


def fields(template):
    return sorted({name for _, name, _, _ in string.Formatter().parse(template) if name is not None})


def sample(template):
    """Arguments that satisfy every placeholder's format spec."""
    args = {}
    for _, name, spec, _ in string.Formatter().parse(template):
        if name is not None:
            args[int(name)] = 0.5 if spec and spec[-1:] in "fge%" else (1234 if spec else "x")
    return [args[i] for i in range(len(args))]


class CatalogTests(unittest.TestCase):
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    texts = extract.everything()

    def test_every_text_has_english(self):
        missing = sorted(set(self.texts) - set(self.catalog))
        self.assertEqual(missing, [], "add these to i18n/en.json (python3 i18n/extract.py lists them)")

    def test_no_stale_entries(self):
        self.assertEqual(sorted(set(self.catalog) - set(self.texts)), [], "entries no longer used in the code")

    def test_placeholders_match(self):
        for chinese, english in self.catalog.items():
            with self.subTest(chinese=chinese):
                self.assertEqual(fields(chinese), fields(english))
                english.format(*sample(chinese))

    def test_english_has_no_chinese(self):
        import re
        for chinese, english in self.catalog.items():
            with self.subTest(chinese=chinese):
                self.assertIsNone(re.search(r"[㐀-鿿　-〿＀-￯]", english))


class LanguageTests(unittest.TestCase):
    def test_detect(self):
        for text, expected in (("这个文件有多少细胞", "zh"), ("how many cells", "en"), ("cdx4 在哪里表达", "zh"),
                               ("is cdx4 highly variable", "en"), ("distribution of n_genes", "en"),
                               ("upload", "en"), ("Which cells belong to the RA group?", "en")):
            with self.subTest(text=text):
                self.assertEqual(detect(text), expected)
        for text in ("cdx4", "1", "ZMAP", "RA", "n_genes", "HVG"):
            with self.subTest(text=text):
                self.assertEqual(detect(text, fallback="en"), "en", "no language of its own: keep the dialog's")
                self.assertEqual(detect(text, fallback="zh"), "zh")

    def test_T(self):
        with use("zh"):
            self.assertEqual(T("共 {0} 个{1}", "838", "细胞"), "共 838 个细胞")
        with use("en"):
            self.assertEqual(T("共 {0} 个{1}", "838", "细胞"), "838 cells in total", "catalogued word arguments too")
            self.assertEqual(T("不认识的句子 {0}", 1), "不认识的句子 1", "untranslated text falls back to Chinese")
            self.assertEqual(T("文件名无效。"), "Invalid file name. ", "sentence spacing for joined replies")

    def test_source_line_and_punctuation(self):
        self.assertEqual(body("共 838 个细胞。\n来源 a.h5ad · obs"), "共 838 个细胞。")
        self.assertEqual(body("838 cells.\nSource: a.h5ad · obs"), "838 cells.")
        with use("en"):
            self.assertEqual(polish("WT（425）、RA（413）。"), "WT (425), RA (413).")
        with use("zh"):
            self.assertEqual(polish("WT（425）、RA（413）。"), "WT（425）、RA（413）。", "Chinese replies are untouched")


if __name__ == "__main__":
    unittest.main()
