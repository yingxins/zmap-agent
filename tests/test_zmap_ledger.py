"""The conversation's long-term memory (zmap_ledger): results, files and older questions, capped."""

import unittest
from types import SimpleNamespace

import zmap_ledger as ledger
from zmap_topics import Topic


class LedgerTests(unittest.TestCase):
    def test_keeps_results_files_and_older_questions(self):
        dialog = SimpleNamespace(turn_no=3)
        ledger.note_file(dialog, "a.h5ad")
        ledger.note_topic(dialog, Topic("harmony", "Harmony（a.h5ad）", params=(("batch", "sample", ""), ("theta", "2", ""))))
        dialog.turn_no = 9
        ledger.note_topic(dialog, Topic("harmony", "Harmony（a.h5ad）", params=(("theta", "1", ""),)))   # replaces
        ledger.note_dropped(dialog, [{"question": "去除批次效应，批次用 sample"}])
        text = ledger.block(dialog)
        self.assertIn("Files used: a.h5ad", text)
        self.assertIn("Result (turn 9): Harmony（a.h5ad） — theta 1", text)
        self.assertNotIn("theta 2", text)
        self.assertIn("批次用 sample", text)
        self.assertIn("a.h5ad", ledger.shown(dialog))

    def test_caps(self):
        dialog = SimpleNamespace(turn_no=1)
        for i in range(30):
            ledger.note_topic(dialog, Topic("x", f"result {i}"))
            ledger.note_dropped(dialog, [{"question": "q" * 200}])
            ledger.note_file(dialog, f"f{i}.h5ad")
        data = dialog.ledger
        self.assertEqual(len(data["results"]), ledger.MAX_RESULTS)
        self.assertEqual(len(data["earlier"]), ledger.MAX_EARLIER)
        self.assertEqual(len(data["files"]), ledger.MAX_FILES)
        self.assertTrue(all(len(q) <= ledger.QUESTION_CHARS for q in data["earlier"]))
        self.assertLess(len(ledger.block(dialog)), 3000)
        ledger.clear(dialog)
        self.assertEqual(ledger.block(dialog), "")

    def test_words(self):
        for text in ("你记得什么", "what do you remember?", "对话摘要"):
            self.assertTrue(ledger.SHOW.search(text), text)
        for text in ("忘掉之前的", "forget everything"):
            self.assertTrue(ledger.CLEAR.search(text), text)
        self.assertFalse(ledger.SHOW.search("RA 和 WT 的差异表达"))
