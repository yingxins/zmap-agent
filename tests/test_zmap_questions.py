"""The questions the agent asks (zmap_questions) and the order of the rule steps (zmap_dialog.ASK_STEPS)."""

import unittest

from zmap_questions import BY_FIELD, QUESTIONS, REMEMBERED, accepts, blocking, waiting_for


class Holder:
    """A Dialog stand-in: every question field present and closed."""

    def __init__(self, **open_fields):
        for question in QUESTIONS:
            setattr(self, question.field, None)
        for field, value in open_fields.items():
            setattr(self, field, value)


class QuestionTests(unittest.TestCase):
    def test_every_question_is_a_dialog_field(self):
        from zmap_dialog import Dialog

        dialog = Dialog.__new__(Dialog)
        Dialog.__init__(dialog)
        for question in QUESTIONS:
            with self.subTest(field=question.field):
                self.assertTrue(hasattr(dialog, question.field))
                self.assertIsNone(getattr(dialog, question.field))

    def test_answers(self):
        menu = ({"upload_id": "x"}, "评估批次效应")
        self.assertTrue(accepts("pending_batch", menu, "123"))
        self.assertTrue(accepts("pending_batch", menu, "1 2 3"))
        self.assertTrue(accepts("pending_batch", menu, "kBET 是什么意思"))
        self.assertFalse(accepts("pending_batch", menu, "画 umap"))
        self.assertTrue(accepts("pending_doublets", "x", "3"))
        self.assertTrue(accepts("pending_doublets", "x", "scrublet"))
        self.assertFalse(accepts("pending_doublets", "x", "cdx4 在哪表达"))
        self.assertTrue(accepts("pending_source", "q", "ZMAP"))
        self.assertFalse(accepts("unknown_field", None, "1"))

    def test_blocking_and_waiting(self):
        self.assertFalse(blocking(Holder()))
        self.assertFalse(waiting_for(Holder(), "1"))
        # the scIB menu stays open across other questions: it does not block, but takes its answers
        menu = Holder(pending_batch=({"upload_id": "x"}, "评估批次效应"))
        self.assertFalse(blocking(menu))
        self.assertTrue(waiting_for(menu, "7"))
        self.assertFalse(waiting_for(menu, "斑马鱼有几条腿"))
        # a doublet method question takes the next message whatever it says
        self.assertTrue(blocking(Holder(pending_doublets="x")))
        self.assertTrue(waiting_for(Holder(pending_doublets="x"), "随便什么"))

    def test_memory_uses_the_registry(self):
        import zmap_memory

        self.assertEqual(zmap_memory.FIELDS, REMEMBERED)
        self.assertNotIn("pending_which", REMEMBERED)
        self.assertIn("pending_batch", REMEMBERED)
        self.assertIs(BY_FIELD["pending_batch"].blocking, False)


class StepOrderTests(unittest.TestCase):
    def test_priority(self):
        from zmap_dialog import ASK_STEPS

        names = [name for name, _ in ASK_STEPS]
        self.assertEqual(len(names), len(set(names)))
        order = names.index
        # open questions before the gate, the gate before anything that answers
        self.assertLess(order("pending_intent"), order("scope"))
        self.assertLess(order("scope"), order("help"))
        # a lookup on the file's own columns before the action words in it
        for action in ("embedding", "doublets", "batch", "annotate", "mapping"):
            self.assertLess(order("file_lookup"), order(action))
        self.assertLess(order("batch_talk"), order("batch"))


class CardTests(unittest.TestCase):
    def test_cards_and_steps_match(self):
        from zmap_cards import ACTIONS, CARDS
        from zmap_dialog import ASK_STEPS

        steps = {name for name, _ in ASK_STEPS} | {"router"}
        for card in CARDS:
            with self.subTest(card=card.key):
                self.assertTrue(card.step, "every card names the step that answers it")
                self.assertTrue(set(card.step.split("|")) <= steps, card.step)
                if card.action:
                    self.assertGreaterEqual(len(card.examples), 6)
        # every feature step is described by a card (the infrastructure steps are not features)
        infrastructure = {"segment", "save", "ledger", "pending_intent", "label_column", "agent", "agent_follow_up", "scope", "batch_talk", "follow_up", "file_lookup"}
        named = {step for card in CARDS for step in card.step.split("|")}
        for name, _ in ASK_STEPS:
            if name not in infrastructure:
                with self.subTest(step=name):
                    self.assertIn(name, named)
        self.assertTrue(ACTIONS)

    def test_card_words_are_in_scope(self):
        from zmap_scope import card_words

        self.assertIsNotNone(card_words().pattern)


if __name__ == "__main__":
    unittest.main()
