"""Question memory: a short reply may answer a question asked a few turns back.

The dialog asks things and waits (「用哪种方法算双细胞」「想用哪些指标」「画现有的，还是重新生成」…). Each waiting state
used to be dropped as soon as the next message was about something else, so a 「7」 two messages later meant
nothing. Here every such question is remembered for five turns. When a message is not an answer to anything open
now, the remembered questions it does answer are looked up, newest first:

* one fits   → that question is reopened and the message answers it (the reply says which question it took);
* several fit → the user is asked which one (「「2」是在回答哪个问题？」), and the answer is replayed;
* none fits  → the message goes the normal way.

The current open question always comes first: a 「1」 right after a menu answers that menu.
"""

import re

from zmap_i18n import T

from zmap_questions import REMEMBERED as FIELDS, accepts  # noqa: F401 — the questions and their answers live there

LOOKBACK = 5           # turns
SHORT = 24             # characters: only replies this short are tried against older questions


def begin(dialog):
    dialog.turn_no = getattr(dialog, "turn_no", 0) + 1
    dialog.before_turn = {field: getattr(dialog, field, None) for field in FIELDS}


def end(dialog, text, reply_message):
    """After a reply: forget questions this message answered, keep the ones it skipped, note new ones."""
    asked = getattr(dialog, "asked_questions", [])
    before = getattr(dialog, "before_turn", {}) or {}
    for field in FIELDS:
        then, now = before.get(field), getattr(dialog, field, None)
        if then is not None and now is not then and accepts(field, then, text):
            asked = [entry for entry in asked if entry["value"] is not then]          # answered
        if now is not None and now is not then:                                       # asked (again) now
            asked = [entry for entry in asked if entry["field"] != field]
            asked.append({"field": field, "value": now, "turn": dialog.turn_no, "prompt": _first_line(reply_message)})
    dialog.asked_questions = [entry for entry in asked if dialog.turn_no - entry["turn"] < LOOKBACK]
    dialog.before_turn = None


def _first_line(message):
    line = next((line for line in str(message).splitlines() if line.strip()), "")
    line = re.split(r"（| \(", line)[0]          # drop 「（可多选，★ 为推荐）」-style asides
    return line[:80]


def recall(dialog, text):
    """('restored', entry) / ('ask', candidates) / (None, None) for this message."""
    if len(text.strip()) > SHORT:
        return None, None
    for field in FIELDS:                       # an open question takes its answer first
        value = getattr(dialog, field, None)
        if value is not None and accepts(field, value, text):
            return None, None
    candidates = [entry for entry in reversed(getattr(dialog, "asked_questions", []))
                  if getattr(dialog, entry["field"], None) is None and dialog.turn_no - entry["turn"] <= LOOKBACK
                  and accepts(entry["field"], entry["value"], text)]
    if len(candidates) == 1:
        restore(dialog, candidates[0])
        return "restored", candidates[0]
    if len(candidates) > 1:
        dialog.pending_which = (candidates, text)
        return "ask", candidates
    return None, None


def restore(dialog, entry):
    setattr(dialog, entry["field"], entry["value"])
    if entry["field"] == "pending_batch":
        dialog.pending_batch_keep = 3
    dialog.asked_questions = [e for e in dialog.asked_questions if e is not entry]
    dialog.recalled = entry


def which_question(candidates, text):
    lines = [T("「{0}」可能是在回答前面的哪个问题？", text.strip())]
    for i, entry in enumerate(candidates, 1):
        lines.append(f"{i}  {entry['prompt']}")
    lines.append(T("回复编号；如果都不是，换个说法重新问。"))
    return "\n".join(lines)


def which_answer(dialog, text):
    """The answer to which_question: the original message and its question restored, or None."""
    pending = getattr(dialog, "pending_which", None)
    dialog.pending_which = None
    if not pending:
        return None
    candidates, original = pending
    lower = text.strip().rstrip("。.!！")
    if re.fullmatch(r"[1-9]", lower) and int(lower) <= len(candidates):
        restore(dialog, candidates[int(lower) - 1])
        return original
    return None


def note(entry):
    return T("（按前面的问题理解：{0}）", entry["prompt"])
