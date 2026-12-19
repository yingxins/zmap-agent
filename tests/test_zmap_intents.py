"""Tool cards and the vector intent matcher's decisions (no model needed: rankings are made up)."""

import re
import unittest

from zmap_cards import ACTIONS, BY_KEY, CARDS, help_text
from zmap_i18n import use
from zmap_intents import HIGH, LOW, Intent


def intent(*ranking):
    (key, score), second = ranking[0], ranking[1][1]
    return Intent(BY_KEY[key], score, score - second, list(ranking))


class CardTests(unittest.TestCase):
    def test_cards_are_complete(self):
        self.assertEqual(len({c.key for c in CARDS}), len(CARDS))
        for card in CARDS:
            self.assertTrue(card.title_en and card.summary_en and card.say_en, card.key)
            chinese = [e for e in card.examples if re.search(r"[一-鿿]", e)]
            self.assertGreaterEqual(len(chinese), 3, card.key)
            self.assertGreaterEqual(len(card.examples) - len(chinese), 3, card.key)
        for card in ACTIONS:
            if card.key != "help":
                self.assertGreaterEqual(len(card.examples), 10, card.key)

    def test_help_lists_actions_in_both_languages(self):
        text = help_text()
        self.assertIn("映射到 ZMAP", text)
        self.assertNotIn("闲聊", text)
        with use("en"):
            english = help_text()
        self.assertIn("Map to ZMAP", english)
        self.assertNotIn("映射", english)


class DecisionTests(unittest.TestCase):
    def test_clear_c4_action_acts(self):
        self.assertEqual(intent(("map_zmap", HIGH + 0.05), ("annotate_zmap", HIGH + 0.02)).decision, "act")

    def test_close_actions_ask_which(self):
        found = intent(("plot_embedding", 0.96), ("compute_embedding", 0.95), ("metadata", 0.7))
        self.assertEqual(found.decision, "confirm")
        self.assertEqual([c.key for c in found.alternatives], ["plot_embedding", "compute_embedding"])

    def test_decoy_never_acts(self):
        self.assertEqual(intent(("metadata", 0.99), ("doublets", 0.80)).decision, "none")
        self.assertEqual(intent(("chitchat", 0.99), ("help", 0.98), ("metadata", 0.8)).decision, "act")   # thanks: a short reply

    def test_help_beats_small_talk_by_a_hair(self):
        self.assertEqual(intent(("help", 0.99), ("chitchat", 0.985), ("metadata", 0.8)).decision, "act")

    def test_weak_match_asks_or_passes(self):
        self.assertEqual(intent(("doublets", (HIGH + LOW) / 2), ("metadata", LOW - 0.1)).decision, "confirm")
        self.assertEqual(intent(("doublets", LOW - 0.01), ("metadata", LOW - 0.1)).decision, "none")

    def test_local_action_needs_a_clear_lead(self):
        # differential expression runs straight away, so a thin lead over a decoy only earns a question
        self.assertEqual(intent(("differential_expression", 0.9), ("metadata", 0.885)).decision, "confirm")


if __name__ == "__main__":
    unittest.main()
