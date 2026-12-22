"""The questions this agent asks and then waits on, in one place.

Every multi-turn feature asks something and keeps the question open on the Dialog (``pending_*`` fields):
「用哪种方法算双细胞」「想用哪些指标」「画现有的，还是重新生成」「用哪一列当细胞类型」… Each question here says

* ``field``    – the Dialog attribute that holds it while it is open;
* ``accepts``  – whether a message is an answer to it (「1」「是」「kBET 和 PCR」…);
* ``blocking`` – whether, while it is open, every next message goes to it first (a menu that stays open across
  unrelated messages, like the scIB metric menu, is not blocking: an unrelated question is answered normally).

The scope gate, the question memory (zmap_memory) and the dispatcher only ask this module "is this message an
answer to something we asked?", so adding a feature with a question means adding one entry here.
"""

import copy
import re
from dataclasses import dataclass
from typing import Callable


def _batch_menu(value, text):
    from zmap_batch import EXPLAIN, choice_in, menu_answer_attempt
    from zmap_lexicon import normalized

    return bool(choice_in(text) or menu_answer_attempt(text) or EXPLAIN.search(normalized(text)))


def _batch_label(value, text):
    from zmap_batch import label_answer

    return label_answer(text, value["spec"]) is not None


def _batch_amend(value, text):
    lower = text.strip().casefold()
    return bool(re.search(r"批次|batch|细胞类型|cell\s*type|label|标签", lower))


def _doublets(value, text):
    from zmap_doublets import choice_in

    return bool(choice_in(text))


def _embedding(value, text):
    from zmap_embedding import answer_in

    return answer_in(text) is not None


def _plot(value, text):
    from zmap_embedding import plot_choice_in

    return plot_choice_in(text) is not None


def _params(value, text):
    from zmap_embedding import params_answer

    return params_answer(copy.deepcopy(value[1]), text)[0] in ("confirm", "cancel", "changed")


def _source(value, text):
    from zmap_router import source_answer

    return bool(source_answer(text))


def _intent(value, text):
    from zmap_embedding import answer_in

    lower = text.strip().rstrip("。.!！").casefold()
    return bool(re.fullmatch(r"[1-9]", lower) and int(lower) <= len(value[0])) or answer_in(lower) is not None


def _label_column(value, text):
    return label_column_answer(value, text) is not None


def label_column_answer(value, text):
    """The column chosen for 「unassigned 在这几列里都有，你指的是哪一列」: a number or a column name."""
    lower = text.strip().rstrip("。.!！").casefold()
    columns = value["columns"]
    if re.fullmatch(r"[1-9]", lower) and int(lower) <= len(columns):
        return columns[int(lower) - 1]
    named = [c for c in columns if c.casefold() in lower]
    if len(named) == 1:
        return named[0]
    for word, part in (("组织|tissue", "tissue"), ("细胞类型|cell\\s*type|celltype", "celltype"), ("阶段|stage", "stage")):
        if re.search(word, lower):
            found = [c for c in columns if part in c.casefold()]
            if len(found) == 1:
                return found[0]
    return None


def _harmony(value, text):
    import copy

    from zmap_harmony import NotHarmony, answer, wants_all_methods

    if wants_all_methods(text):
        return True                      # 「三种都试」 while one method's settings are open
    try:
        return answer(copy.deepcopy(value[1]), text)[0] in ("confirm", "cancel", "changed")
    except NotHarmony:
        return True                      # a wrong value is still an answer to the question (it is explained)


def _differential(value, text):
    import copy

    import zmap_de
    import zmap_differential
    from zmap_differential import NotDifferential
    from zmap_harmony import CANCEL, CONFIRM
    from zmap_lexicon import normalized

    lower = normalized(text)
    if CONFIRM.search(lower) or CANCEL.search(lower):
        return True
    module = zmap_de if value[1].get("kind") == "de" else zmap_differential
    try:
        return bool(module.update(copy.deepcopy(value[1]), text))
    except NotDifferential:
        return True


def _preprocess(value, text):
    import copy

    from zmap_harmony import CANCEL, CONFIRM
    from zmap_lexicon import normalized
    from zmap_preprocess import NotPreprocess, update

    lower = normalized(text)
    if CONFIRM.search(lower) or CANCEL.search(lower):
        return True
    try:
        return bool(update(copy.deepcopy(value[1]), text))
    except NotPreprocess:
        return True


def _literature(value, text):
    import copy

    from zmap_dialog import load_indexes
    from zmap_harmony import CANCEL, CONFIRM
    from zmap_lexicon import normalized
    from zmap_literature import update

    lower = normalized(text)
    if CONFIRM.search(lower) or CANCEL.search(lower) or re.fullmatch(r"\s*(?:搜吧|搜|搜索|开始搜|search|go ahead)\s*[。.!！]?\s*", text, re.I):
        return True
    return update(copy.deepcopy(value), text, load_indexes()[0])


def _save(value, text):
    from zmap_dialog import save_answer

    return save_answer(text) is not None


def _which(value, text):
    lower = text.strip().rstrip("。.!！")
    return bool(re.fullmatch(r"[1-9]", lower) and int(lower) <= len(value[0]))


def _plot_switch(value, text):
    from zmap_embedding import plot_choice_in

    return plot_choice_in(text) == "new"


@dataclass(frozen=True)
class Question:
    field: str
    accepts_fn: Callable
    blocking: bool = True
    remembered: bool = True       # kept by zmap_memory for a few turns after the user moves on

    def accepts(self, value, text):
        try:
            return bool(self.accepts_fn(value, text))
        except Exception:  # noqa: BLE001 — a parser that cannot read the message means "not an answer"
            return False


QUESTIONS = (
    Question("pending_source", _source, blocking=False),
    Question("pending_batch", _batch_menu, blocking=False),
    Question("pending_batch_label", _batch_label),
    Question("pending_batch_amend", _batch_amend, remembered=False),
    Question("pending_doublets", _doublets),
    Question("pending_embedding", _embedding),
    Question("pending_plot", _plot),
    Question("pending_params", _params),
    Question("pending_harmony", _harmony),
    Question("pending_differential", _differential),
    Question("pending_preprocess", _preprocess),
    Question("pending_literature", _literature, blocking=False),
    Question("pending_save", _save, blocking=False),
    Question("pending_intent", _intent),
    Question("pending_which", _which, remembered=False),
    Question("pending_label_column", _label_column),
    Question("recent_plot_choice", _plot_switch, blocking=False, remembered=False),   # only 「2」 right after 「1」
)
BY_FIELD = {question.field: question for question in QUESTIONS}
REMEMBERED = tuple(question.field for question in QUESTIONS if question.remembered)


def accepts(field, value, text):
    question = BY_FIELD.get(field)
    return bool(question and question.accepts(value, text))


def open_questions(dialog):
    """(question, value) for every question open on this dialog, in priority order."""
    return [(question, getattr(dialog, question.field, None)) for question in QUESTIONS
            if getattr(dialog, question.field, None) is not None]


def blocking(dialog):
    """An open question whose answer the next message is taken to be (「1」「是」 …), whatever it says."""
    return any(question.blocking for question, _ in open_questions(dialog))


def waiting_for(dialog, text):
    """This message answers (or may answer) something we asked: never refuse it as off topic."""
    if blocking(dialog):
        return True
    return any(question.accepts(value, text) for question, value in open_questions(dialog))
