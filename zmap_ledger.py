"""Long-term memory of one conversation, beyond the last few turns the model sees.

The prompt keeps only the last 3 turns (zmap_prompt.TURNS) and the last result for 4 turns, so a batch column
chosen ten messages ago is forgotten. This ledger keeps, without any model and so without invented facts:

* the files used, newest last;
* every result: what was computed, on which file, with which settings (from the result's zmap_topics.Topic);
* the questions that dropped out of the window of recent turns (shortened).

It is a few hundred tokens at most (each part is capped), and goes into the model's prompt after the file block
(zmap_prompt.messages). 「你记得什么」 shows it; 「忘掉之前的」 clears it.
"""

import re

from zmap_i18n import T

SHORT_REPLY = re.compile(r"\s*(?:\d{1,2}(?:\s*[,， ]\s*\d{1,2})*|确认|取消|好的?|是的?|对|可以|保存|不保存|yes|no|ok|okay|"
                         r"confirm|cancel|save|sure)\s*[。.!！]?\s*", re.I)
MAX_RESULTS = 10
MAX_EARLIER = 8
MAX_FILES = 4
QUESTION_CHARS = 80
PARAMS_CHARS = 160

SHOW = re.compile(r"你(?:还)?记得(?:什么|哪些|些什么)|记住了(?:什么|哪些)|(?:这次|之前的?)?对话(?:的)?(?:摘要|总结|记录)|"
                  r"(?<![a-z])(?:what\s+do\s+you\s+remember|what\s+have\s+you\s+remembered|"
                  r"summar(?:y|ize|ise)\s+(?:of\s+)?(?:our|this|the)\s+conversation|conversation\s+summary)(?![a-z])", re.I)
CLEAR = re.compile(r"忘掉|忘记(?:之前|前面|刚才)|清空(?:对话)?(?:记忆|摘要)|重新开始记|"
                   r"(?<![a-z])(?:forget\s+(?:everything|what\s+we|the\s+earlier|earlier)|clear\s+(?:the\s+)?(?:memory|summary))(?![a-z])",
                   re.I)


def ledger(dialog):
    found = getattr(dialog, "ledger", None)
    if found is None:
        found = dialog.ledger = {"files": [], "results": [], "earlier": []}
    return found


def note_file(dialog, name):
    if not name:
        return
    files = ledger(dialog)["files"]
    if name in files:
        files.remove(name)
    files.append(name)
    del files[:-MAX_FILES]


def note_topic(dialog, topic):
    """A result: its kind, what it was about and its settings. The same result again replaces the older line."""
    if topic is None or not getattr(topic, "name", ""):
        return
    params = "; ".join(f"{name} {value}" for name, value, *_ in topic.params if str(value).strip())
    entry = {"turn": getattr(dialog, "turn_no", 0), "kind": topic.kind, "name": topic.name,
             "params": params[:PARAMS_CHARS]}
    results = [r for r in ledger(dialog)["results"] if not (r["kind"] == entry["kind"] and r["name"] == entry["name"])]
    results.append(entry)
    ledger(dialog)["results"] = results[-MAX_RESULTS:]


def note_dropped(dialog, turns):
    """Turns that leave the window of recent turns: their questions are kept, shortened."""
    earlier = ledger(dialog)["earlier"]
    for turn in turns:
        question = re.sub(r"\s+", " ", str(turn.get("question") or "")).strip()
        if question and not SHORT_REPLY.fullmatch(question):     # 「确认」「1」 say nothing on their own
            earlier.append(question if len(question) <= QUESTION_CHARS else question[:QUESTION_CHARS - 1] + "…")
    del earlier[:-MAX_EARLIER]


def clear(dialog):
    dialog.ledger = {"files": [], "results": [], "earlier": []}


def block(dialog):
    """The part of the model's prompt; empty when there is nothing yet."""
    data = getattr(dialog, "ledger", None) or {}
    lines = []
    if data.get("files"):
        lines.append("Files used: " + ", ".join(data["files"]))
    for r in data.get("results") or []:
        lines.append(f"Result (turn {r['turn']}): {r['name']}" + (f" — {r['params']}" if r["params"] else ""))
    if data.get("earlier"):
        lines.append("Earlier questions: " + " | ".join(data["earlier"]))
    return ("Earlier in this conversation (beyond the last turns):\n" + "\n".join(lines)) if lines else ""


def shown(dialog):
    """「你记得什么」: the same ledger, for the user."""
    data = getattr(dialog, "ledger", None) or {}
    if not any(data.get(key) for key in ("results", "earlier")):
        return T("这次对话还没有需要长期记住的内容（最近几轮问答本来就在上下文里）。")
    lines = [T("这次对话里，除了最近几轮，我还记得：")]
    if data.get("files"):
        lines.append(T("· 用过的文件：{0}", "、".join(data["files"])))
    for r in data.get("results") or []:
        lines.append(T("· 第 {0} 轮的结果：{1}", r["turn"], r["name"]) + (f"（{r['params']}）" if r["params"] else ""))
    if data.get("earlier"):
        lines.append(T("· 更早的问题：{0}", " | ".join(data["earlier"])))
    lines.append(T("这些只在这次对话里有效，不会写进文件；说「忘掉之前的」可以清空。"))
    return "\n".join(lines)
