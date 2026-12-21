"""The last step before giving up: the local model reads the question into a structure, the code answers it.

The old last step (ReAct, zmap_react.py) let the 4B model explore the file with tools and write the answer itself;
in real use it mostly listed the file's shape instead of answering. Here the model does one thing it is good at —
understanding a phrasing the rules have not seen — and nothing else:

    question (+ the last turns, the selected file's real columns and labels, the tool cards)
        → one JSON object, constrained by a JSON schema whose choices are only what really exists:
          {"kind": "action", "action": "<card key>"}                       → that card runs (C4 cards: a plan only)
          {"kind": "query", "op": …, "column": …, "filters": […], …}      → zmap_query checks and runs it
          {"kind": "unclear"}                                              → "I did not understand", with examples

Column names, labels' columns, cards and operations are enums built from the file, so the model cannot invent one;
the Query is checked (zmap_query._checked) before it runs, and every number in the reply comes from the code. The
reply starts with the usual 「解读：…」 line, so a misreading is visible at once.
"""

import json
import os
import re

from zmap_i18n import T

OPS = ("count", "aggregate", "values", "list", "distribution")
AGGS = ("median", "mean", "max", "min", "sum", "range")
FILTER_OPS = ("eq", "ne", "gt", "ge", "lt", "le")
MAX_COLUMNS = 80
MAX_LABELS = 40


class ParserUnavailable(Exception):
    pass


def schema(columns, groupable, actions, terms=None):
    """The JSON schema of one reading; every name is an enum of what exists."""
    column = {"enum": [""] + columns}
    kinds = ["action", "query", "unclear"] + (["follow_up"] if terms is not None else [])
    extra = {"about": {"enum": ["", "params", "explain", "interpret", "next"]},
             "term": {"enum": [""] + list(terms)}} if terms is not None else {}
    return {
        "type": "object",
        "properties": {
            **extra,
            "kind": {"enum": kinds},
            "action": {"enum": [""] + actions},
            "op": {"enum": [""] + list(OPS)},
            "agg": {"enum": [""] + list(AGGS)},
            "column": column,
            "group_by": {"enum": [""] + groupable},
            "filters": {"type": "array", "maxItems": 3, "items": {
                "type": "object",
                "properties": {"column": {"enum": columns or [""]}, "op": {"enum": list(FILTER_OPS)},
                               "value": {"type": "string", "maxLength": 60}},
                "required": ["column", "op", "value"]}},
        },
        "required": ["kind", "action", "op", "agg", "column", "group_by", "filters"],
    }


SYSTEM = """You read one question about single-cell data into JSON. You never answer it yourself.
kind:
- "action": the user asks for one of the listed tools to be run. Put its key in action.
- "query": a lookup on the selected file:
  op count = count rows (cells in obs, genes in var), optionally with filters;
  op aggregate = one statistic (agg) of one numeric column;
  op distribution = the distribution of one numeric column;
  op values = which values a column takes;
  op list = list the rows that match filters.
  Columns are written "obs.name" (cells) or "var.name" (genes); use only the listed ones.
  Filter values are label texts exactly as listed, or plain numbers.
- "follow_up" (only when a previous answer is described): the question asks about that answer — how it was set up
  or its parameters (about params), what one of its terms means (about explain, with the term), what the result
  means or whether it is good (about interpret) or what to do next (about next). When a previous answer is
  described and the question is about it, choose follow_up, never an action that would run the same tool again.
- "unclear": anything else, or when you are not sure. Prefer unclear over a guess.
Leave every field that does not apply empty ("" or []). Set group_by ONLY when the question asks for a result per
group ("each", "per", "by", "每个", "各", "分别"). "it"/"它"/"this" refer to what the previous turns were about."""


def describe_file(lexicon):
    """A compact view of the selected file for the prompt: columns with their kind and a few labels."""
    lines, columns, groupable = [], [], []
    for table in ("obs", "var"):
        for name, column in list(lexicon.columns.get(table, {}).items())[:MAX_COLUMNS]:
            key = f"{table}.{name}"
            columns.append(key)
            labels = list(column.labels or ())[:MAX_LABELS] if column.kind in ("category", "bool") else []
            if table == "obs" and column.kind in ("category", "bool") and 1 < len(column.labels or ()) <= 300:
                groupable.append(name)
            lines.append(f"{key} ({column.kind}" + (f": {', '.join(map(str, labels))}" if labels else "") + ")")
    return "\n".join(lines), columns, groupable


def read(question, lexicon, recent, decide, topic=None):
    """The model's reading of the question, as a dict that fits the schema (or ParserUnavailable)."""
    from zmap_cards import ACTIONS

    # preprocessing is asked for by name (zmap_preprocess catches every wording before this): listing it here only
    # gives the model one more card to misread a count question as
    actions = [card for card in ACTIONS if card.action not in ("help", "chitchat", "preprocess")]
    if lexicon is None:
        actions = [card for card in actions if not card.upload]
        listing, columns, groupable = "(no file selected)", [], []
    else:
        listing, columns, groupable = describe_file(lexicon)
    tools = "\n".join(f"{card.key}: {card.summary_en or card.summary}" for card in actions)
    before = "\n".join(f"- {turn.get('question')}  →  {str(turn.get('reply', ''))[:120]}" for turn in recent[-2:])
    terms = None
    about = ""
    if topic is not None:
        from zmap_topics import term_names

        terms = term_names(topic)
        about = (f"The previous answer was about: {topic.name}\n"
                 f"Its parameters: {', '.join(name for name, _, _ in topic.params) or '-'}\n"
                 f"Terms it can explain: {', '.join(terms) or '-'}\n\n")
    user = (f"Tools:\n{tools}\n\nSelected file columns:\n{listing}\n\n"
            + (f"Previous turns:\n{before}\n\n" if before else "") + about
            + f"Question: {question}")
    messages = [{"role": "system", "content": SYSTEM}, {"role": "user", "content": user}]
    reading = decide(messages, schema(columns, groupable, [card.key for card in actions], terms))
    if not isinstance(reading, dict) or reading.get("kind") not in ("action", "query", "unclear", "follow_up"):
        raise ParserUnavailable("no reading")
    return reading


def _number(text):
    try:
        return float(str(text).replace(",", ""))
    except ValueError:
        return None


STAT_WORDS = re.compile(r"平均|均值|中位|典型|一般|最多|最大|最高|最少|最小|最低|范围|"
                        r"(?<![a-z])(?:average|mean|median|typical|typically|max(?:imum)?|min(?:imum)?|highest|lowest|"
                        r"most|least|deepest|range)(?![a-z])", re.I)


def settle(reading, question):
    """The small model's op, corrected by the plain words of the question: the slots (column, filters, agg) are its
    reading, but 「多少」 asks for a count and "average" for a statistic, whatever op it picked."""
    from zmap_query import COUNT, DISTRIBUTION_CUE, GROUP, PLOT_WORD

    from zmap_metadata import normalized

    text = normalized(question)
    reading = dict(reading)
    op, agg = reading.get("op") or "", reading.get("agg") or ""
    plotting = DISTRIBUTION_CUE.search(text) or PLOT_WORD.search(text)
    if COUNT.search(text) and not STAT_WORDS.search(text) and not plotting:
        op = "count"
    elif agg and not plotting and (op in ("", "distribution", "count") or STAT_WORDS.search(text)):
        op = "aggregate"
    elif op == "aggregate" and not agg:
        op = "distribution" if plotting else ""
    if op == "aggregate" and re.search(r"典型|一般|通常|(?<![a-z])(?:typical(?:ly)?|usually)(?![a-z])", text, re.I):
        reading["agg"] = "median"              # "the typical number" is the median, not the mean
    reading["op"] = op
    if op != "aggregate":
        reading["agg"] = ""
    # per group only when the question says so ("per sample", 「每个样本」), not "per cell"
    group_words = [m for m in GROUP.finditer(text)
                   if not re.match(r"\s*(?:个|一个)?\s*(?:cells?|细胞)", text[m.end():m.end() + 8], re.I)]
    if reading.get("group_by") and not group_words:
        reading["group_by"] = ""
    # a group that is also a filter column groups nothing: 「RA 里有多少」 is one number
    if reading.get("group_by") and any(str(f.get("column", "")).endswith("." + reading["group_by"])
                                       for f in reading.get("filters") or []):
        reading["group_by"] = ""
    return reading


def add_evidence(reading, question, lexicon):
    """Conditions the question states plainly that the model left out: a label of the file (「PSM」) and a number
    with a comparison on the column it named ("more than 3000")."""
    from zmap_query import COMPARE, NUMBER

    from zmap_metadata import normalized

    reading = dict(reading)
    filters = list(reading.get("filters") or [])
    have = {(str(f.get("column")), str(f.get("value")).casefold()) for f in filters}
    mentions, text = lexicon.link(normalized(question))
    # A label condition with nothing in the question behind it — neither the label nor a word for its column — is the
    # model's guess, not the user's: 「多少细胞检出 3000 个以上基因」 has no reason to keep only WT.
    named = {f"{m.table}.{m.column}" for m in mentions if m.kind in ("column", "role", "value") and m.column}
    for m in mentions:
        named.update(f"{m.table}.{c}" for c in m.candidates or ())
    filters = [f for f in filters if f.get("op") not in ("eq", "ne") or str(f.get("column")) in named
               or str(f.get("value", "")).casefold() in text.casefold()]
    labelled = {}
    for mention in mentions:
        if mention.kind == "value" and mention.column and not mention.candidates:
            labelled.setdefault(f"{mention.table}.{mention.column}", []).append(str(mention.value))
    for column, values in labelled.items():
        if any(str(f.get("column")) == column for f in filters):
            continue          # the model already put a condition on this column
        if len(values) == 1 and (column, values[0].casefold()) not in have:
            filters.append({"column": column, "op": "eq", "value": values[0]})
    column = reading.get("column") or ""
    info = lexicon.column(*column.split(".", 1)) if "." in column else None
    if info is not None and info.kind == "numeric" and not any(f.get("op") in ("gt", "ge", "lt", "le") for f in filters):
        for op, pattern in COMPARE[:4]:
            found = re.search(rf"(?:{pattern})\s*{NUMBER}", text)
            if found:
                filters.append({"column": column, "op": op, "value": found[1]})
                if reading.get("op") == "count":
                    reading["column"] = ""
                break
    reading["filters"] = filters[:4]
    return reading


def to_query(reading, lexicon):
    """The reading as a checked zmap_query.Query, or NotCompiled."""
    from zmap_query import Filter, NotCompiled, Query, _checked

    op = reading.get("op") or ""
    column = reading.get("column") or ""
    table, _, name = column.partition(".") if column else ("obs", "", "")
    filters = []
    for item in reading.get("filters") or []:
        f_table, _, f_name = str(item.get("column", "")).partition(".")
        if not f_name:
            continue
        if column and f_table != table:
            raise NotCompiled(T("条件和统计的列不在同一张表里"))
        table = f_table
        value = str(item.get("value", "")).strip()
        if item.get("op") in ("gt", "ge", "lt", "le"):
            number = _number(value)
            if number is None:
                raise NotCompiled(T("数值条件不是数字"))
            value = value if number is None else str(number)
        info = lexicon.column(f_table, f_name)
        if info is not None and info.kind == "bool" and value.casefold() in ("true", "false", "yes", "no", "是", "否"):
            value = value.casefold() in ("true", "yes", "是")
        filters.append(Filter(f_name, item.get("op") or "eq", value))
    group = reading.get("group_by") or None
    if group and table != "obs":
        raise NotCompiled(T("只能按 obs 的列分组"))
    if op == "count":
        query = Query(table, "count", filters=filters, group_by=group)
    elif op == "aggregate" and name and reading.get("agg"):
        query = Query(table, "aggregate", name, filters, group, reading["agg"])
    elif op == "distribution" and name:
        query = Query(table, "distribution", name, filters, group, plot="violin")
    elif op == "values" and name:
        query = Query(table, "values", name)
    elif op == "list" and filters:
        query = Query(table, "list", filters=filters)
    else:
        raise NotCompiled(T("模型的解读不完整"))
    checked = _checked(query, lexicon)
    if checked.op in ("aggregate", "distribution") and lexicon.column(table, name).kind != "numeric":
        raise NotCompiled(T("{0} 不是数值列", name))
    return checked


def answer(root, question, context, recent, decide, topic=None):
    """("action", card) / ("reply", reply dict) / ("unclear", reply dict) for a question nothing else took;
    with a topic (zmap_topics), also a follow-up on the last answer."""
    import h5py

    from zmap_cards import BY_KEY
    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload, normalized
    from zmap_query import NotCompiled, execute

    context = context if isinstance(context, dict) else {}
    path = file = None
    if context.get("upload_id"):
        try:
            path, file = current_upload(root, normalized(question), context)
        except (MetadataInput, OSError):
            path = None
    if path is None:
        reading = read(question, None, recent, decide, topic)
        followed = _follow(reading, topic, question)
        if followed is not None:
            return "reply", followed, reading
        if reading["kind"] == "action" and reading.get("action") in BY_KEY:
            return "action", BY_KEY[reading["action"]], reading
        return "unclear", unclear_reply(question, reading), reading
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        reading = read(question, lexicon, recent, decide, topic)
        followed = _follow(reading, topic, question)
        if followed is not None:
            return "reply", followed, reading
        if reading["kind"] == "action" and reading.get("action") in BY_KEY:
            return "action", BY_KEY[reading["action"]], reading
        if reading["kind"] == "query":
            reading = add_evidence(settle(reading, question), question, lexicon)
            try:
                query = to_query(reading, lexicon)
            except (NotCompiled, KeyError, AttributeError, TypeError, ValueError):
                # no lookup to make of it: the tool it named, if any, is what was asked for
                if reading.get("action") in BY_KEY:
                    return "action", BY_KEY[reading["action"]], reading
                return "unclear", unclear_reply(question, reading), reading
            reply = execute(dataset, file, query, lexicon)
            from zmap_provenance import mark

            used = [query.column, query.group_by, *(f.column for f in query.filters)]
            reply = mark(reply, dataset, used)
            reply["routing"] = {**(reply.get("routing") or {}), "via": "parser"}
            reply["message"] = str(reply.get("message", "")) + "\n" + T("（这个问题由本机模型解读成上面的查询，数字由代码计算；如果解读不对，请换个说法。）")
            return "reply", reply, reading
    return "unclear", unclear_reply(question, reading), reading


def _follow(reading, topic, question=""):
    if topic is None:
        return None
    from zmap_topics import TOPIC_CARD, answer_about

    if reading.get("kind") == "action" and reading.get("action") == TOPIC_CARD.get(topic.kind):
        reading = {**reading, "kind": "follow_up", "about": ""}       # "how will you set this up" after a plan
    if reading.get("kind") != "follow_up":
        return None
    reply = answer_about(topic, reading.get("about") or "", reading.get("term") or "", question)
    if reply is not None:
        reply["routing"] = {**reply["routing"], "via": "parser"}
    return reply


def unclear_reply(question, reading=None):
    from zmap_cards import ACTIONS, say, title

    examples = [f"· {title(card)}：「{say(card)}」" for card in ACTIONS if card.action not in ("help", "chitchat")][:6]
    message = "\n".join([T("没看懂「{0}」想问什么。可以换个说法，或者参考这些问法：", question.strip()[:60])] + examples
                        + [T("说「你能做什么」可以看全部功能。")])
    return {"message": message, "routing": {"method": "parser", "op": "unclear"}, "local_metadata": True}


# ───────────────────────────── the model ─────────────────────────────

_LLAMA = None


def local_decide():
    """A decide(messages, schema) -> dict for the app's model: llama-server on the Mac, or, with
    ZMAP_CHAT_GGUF=<path>, llama-cpp-python in process (tests and tuning in the cloud)."""
    gguf = os.environ.get("ZMAP_CHAT_GGUF")
    if gguf:
        return _nullcontext(in_process(gguf))
    from zmap_react_model import local_model

    return local_model()


def in_process(gguf):
    """decide() on llama-cpp-python in this process; the model is loaded once."""
    def decide(messages, schema_, max_tokens=220):
        global _LLAMA
        from llama_cpp import Llama

        if _LLAMA is None:
            _LLAMA = Llama(model_path=gguf, n_ctx=6144, n_threads=os.cpu_count() or 2, verbose=False)
            # Consecutive calls already reuse their common beginning. A RAM cache also keeps older prompt states, so
            # that the dispatcher's prompt (zmap_prompt) and this reader's prompt do not push each other out; each
            # state is a few hundred MB for this model, so it is off unless ZMAP_LLAMA_CACHE_MB asks for it.
            megabytes = int(os.environ.get("ZMAP_LLAMA_CACHE_MB", "0"))
            if megabytes > 0:
                try:
                    from llama_cpp import LlamaRAMCache

                    _LLAMA.set_cache(LlamaRAMCache(capacity_bytes=megabytes << 20))
                except ImportError:
                    pass
        last = dict(messages[-1])
        last["content"] = last["content"] + " /no_think"
        out = _LLAMA.create_chat_completion(messages=[*messages[:-1], last], temperature=0, max_tokens=max_tokens,
                                            response_format={"type": "json_object", "schema": schema_})
        text = out["choices"][0]["message"]["content"]
        return json.loads(re.sub(r"(?s)<think>.*?</think>", "", text).strip())
    return decide


class _nullcontext:
    def __init__(self, value):
        self.value = value

    def __enter__(self):
        return self.value

    def __exit__(self, *exc):
        return False
