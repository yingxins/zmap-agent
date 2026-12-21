"""Is this message an answer, a follow-up on the current topic, or a new question?

Instead of keeping the last answer's topic for a fixed number of turns, every message is classified first:

* ``answer``  – it answers a question the agent asked (「7」「1 2 3」「组织那一列」, zmap_questions): the topic stays.
* ``follow``  – it asks more about the current topic: it points back (「那…呢」「它」「为什么」 "what about", "and the…"),
                uses a word of the last answer (MAD, unintegrated, a parameter name), or asks for parameters, meaning,
                interpretation or next steps without a subject of its own. The topic stays alive (however long the
                chain of follow-ups) and the follow-up is answered from it.
* ``new``     – it has its own subject (a gene, a column or label of the file, a ZMAP cell type, an action such as
                「画」「算」), says so (「另外」「换个问题」"by the way"), comes after a long pause, or the user clicked
                「这是新问题」. The topic is closed (kept in a short history so 「回到刚才的批次评估」 finds it again).
* ``unsure``  – none of these: the topic stays, and the rules — or, last, the local model, which sees the topic —
                decide what the message asks.

The page shows 「接着：<topic>」 on an answer given as a follow-up, with a 「这是新问题」 button that asks again as new.
"""

import re
import time

from zmap_topics import INTERPRET, MEANING, NEXT, PARAMS, REFERS, _term

PAUSE = 30 * 60          # seconds: after this long, a message starts a new topic
HISTORY = 3              # earlier topics kept for 「回到刚才的…」

NEW_WORDS = re.compile(r"另外|换个问题|换一个问题|新问题|另一个问题|顺便|别的问题|不说这个|"
                       r"(?<![a-z])(?:by\s+the\s+way|btw|new\s+question|another\s+question|different\s+question|"
                       r"unrelated|separately|on\s+another\s+note|switching\s+topics?)(?![a-z])", re.I)
BACK_WORDS = re.compile(r"回到|再说回|说回|回头看|(?<![a-z])(?:back\s+to|going\s+back|return\s+to|revisit)(?![a-z])", re.I)
POINTS_BACK = re.compile(
    r"^\s*(?:那|那么|还有|也|再|所以|然后|为什么|为啥|怎么会)|呢\s*[?？]?\s*$|它|它们|这个|这些|那个|上面|刚才|前面|你说的|提到的|"
    r"(?<![a-z])(?:what\s+about|how\s+about|and\s+(?:the|what|how|why)|also|so\s+|then|why|its?|this|that|these|those|"
    r"you\s+(?:mentioned|said|showed)|the\s+(?:result|plan|test|score|plot|baseline|threshold|run))(?![a-z])", re.I)
ACTION_WORDS = re.compile(r"画|绘|着色|计算|算一下|算出|评估|注释|映射|投影|比较|对比|统计|列出|找出|过滤|保存|另存|"
                          r"(?<![a-z])(?:plot|draw|show\s+me|colou?r|compute|calculate|evaluate|annotate|map|project|align|"
                          r"compare|count|list|find|filter|save|run|recompute)(?![a-z])", re.I)

# the words of each kind of topic, for 「回到刚才的批次评估」 "back to the distribution"
KIND_WORDS = {
    "batch_plan": r"批次|batch|scib|lisi|kbet", "batch_result": r"批次|batch|scib|lisi|kbet",
    "distribution": r"分布|distribution|violin|小提琴|阈值|threshold", "doublets": r"双细胞|doublet|scrublet|scdblfinder",
    "annotation": r"注释|annotat|预测|predict", "embedding": r"umap|pca|嵌入|embedding",
    "harmony": r"harmony|scanorama|scvi|去批次|批次校正|校正|correction",
    "preprocess": r"预处理|标准化|归一化|normaliz|log1p|scale|hvg|高变基因|preprocess",
    "differential": r"差异表达|pseudo-?bulk|deseq|edger|differential\s+expression",
    "abundance": r"差异丰度|比例|propeller|milo|sccoda|abundance|proportion",
}


def own_subject(dialog, text, context, root=None):
    """Words in the message that make it a question of its own: a gene, a file column or label, a ZMAP type."""
    from zmap_scope import EVERYDAY_GENE_WORDS, TOKEN, _named_types, file_mention

    lower = text.casefold()
    genes = [t for t in TOKEN.findall(lower) if t in (dialog.genes or {}) and len(t) >= 3
             and t not in EVERYDAY_GENE_WORDS]
    if genes:
        return genes[0]
    said = file_mention(root, text, context) if root is not None and isinstance(context, dict) else None
    if said:
        return said.casefold()
    types = _named_types(text, getattr(dialog, "aliases", ()) or ())
    return types[0] if types else None


def classify(dialog, text, context=None, root=None, new_topic=False, now=None):
    """(kind, reason): kind is answer / follow / new / unsure (see the module docstring)."""
    from zmap_questions import waiting_for
    from zmap_topics import current

    now = time.time() if now is None else now
    gap = now - getattr(dialog, "last_at", now)
    lower = text.strip().casefold()
    if new_topic:
        return "new", "clicked"
    if waiting_for(dialog, text) or dialog.batch_amendment(text) is not None:
        return "answer", "open question"
    topic = current(dialog)
    back = BACK_WORDS.search(lower)
    pointing = bool(POINTS_BACK.search(lower) or REFERS.search(lower))
    if back or pointing:
        # 「回到刚才的批次评估」「这个分布说明什么」: an earlier topic named by its kind
        named_current = topic is not None and re.search(KIND_WORDS.get(topic.kind, r"(?!x)x"), lower, re.I)
        if not named_current:
            for earlier in reversed(getattr(dialog, "topics", [])):
                if re.search(KIND_WORDS.get(earlier.kind, r"(?!x)x"), lower, re.I):
                    return "follow", f"back to {earlier.kind}"
    if gap > PAUSE:
        return "new", "pause"
    if NEW_WORDS.search(lower):
        return "new", "says so"
    if topic is None:
        return "new", "no topic"
    points_back = bool(POINTS_BACK.search(lower) or REFERS.search(lower))
    uses_its_words = bool(_term(topic, lower))
    asks_about = bool(PARAMS.search(lower) or INTERPRET.search(lower) or NEXT.search(lower) or MEANING.search(lower))
    subject = own_subject(dialog, text, context, root)
    acts = bool(ACTION_WORDS.search(lower))
    about = " ".join([topic.name] + [f"{name} {value}" for name, value, _ in topic.params]).casefold()
    if subject and subject not in about and not uses_its_words:
        return "new", f"own subject {subject}"       # 「那 cdx4 在 ZMAP 里哪里表达」: a subject the topic is not about
    if acts and not points_back:
        return "new", "action"                         # 「画 total_counts 的分布」 asks for something new
    if points_back or uses_its_words:
        return "follow", "points back" if points_back else "its words"
    if asks_about:
        return "follow", "asks about it"
    return "unsure", "nothing decisive"


def begin_turn(dialog, text, context=None, root=None, new_topic=False):
    """Classify the message and keep the topic (follow), close it (new) or leave it (answer / unsure)."""
    kind, reason = classify(dialog, text, context, root, new_topic)
    dialog.segment = (kind, reason)
    topic = dialog.topic
    if kind == "follow" and reason.startswith("back to "):
        wanted = reason[len("back to "):]
        for index in range(len(dialog.topics) - 1, -1, -1):
            if dialog.topics[index].kind == wanted:
                earlier = dialog.topics.pop(index)
                if topic is not None:
                    dialog.topics.append(topic)
                dialog.topic = topic = earlier
                break
    if kind == "follow" and topic is not None:
        topic.turn = dialog.turn_no            # alive for as long as the follow-ups go on
    elif kind == "new" and topic is not None:
        dialog.topics.append(topic)
        del dialog.topics[:-HISTORY]
        dialog.topic = None
    dialog.last_at = time.time()
    return kind, reason


def following(dialog):
    """The topic this turn is a follow-up on, for the 「接着：…」 line, or None."""
    kind, _ = getattr(dialog, "segment", ("unsure", ""))
    return dialog.topic if kind == "follow" else None
