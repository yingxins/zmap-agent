"""One prompt layout for every call to the local model, so that its key-value cache can be reused.

llama-server (and llama-cpp-python) keep the computed prompt of the last request and only compute what differs
after the longest common beginning. Routing and free answers (zmap_agent) and judging a result (zmap_judge) used to
start with different texts, so nothing could be reused. Now each of these calls is

    system:  who the assistant is, the tool list and the rules of every task (the same for every call)
    user:    the selected file (columns, labels, embeddings, layers)        (the same while the file is)
             the last result, the last turns                                (the same within one question)
             reference notes (free answers only)
             Task: which of the tasks this call is, and in which language to write
             Message: the user's message

so a call only computes from the first part that changed — usually the task and the message.

Reading a question into a query (zmap_parser) keeps its own prompt: moved into this layout, the 4B model picked
wrong columns on eval/hard.jsonl (6 of 18 failed). llama-server gets two slots (zmap_react_model), so that prompt
and this one each keep their own cache.
"""

from pathlib import Path

IDENTITY = """You are the assistant inside ZMAP Agent, a local app for zebrafish single-cell data: the ZMAP atlas and
the user's own .h5ad files. Each call ends with a task saying what to do and what to return. The app's tools compute
things exactly; their ids:"""

TURNS = 3
TURN_CHARS = 200


def tools():
    """Every tool card (zmap_cards) by key — the same list for every call."""
    from zmap_cards import CARDS

    seen, lines = set(), []
    for card in CARDS:
        if card.key in seen:
            continue
        seen.add(card.key)
        lines.append(f"- {card.key}: {card.title_en or card.title}. {card.summary_en or card.summary}")
    lines.append("- data_query: counts, lists, summaries, cross-tables, gene expression and statistics computed "
                 "from the selected file (cells per group, which columns/labels/genes exist, means, fractions).")
    lines.append("- zmap_lookup: facts from the ZMAP zebrafish atlas or Zebrahub (where a gene is expressed, cell "
                 "types and stages in the reference).")
    return "\n".join(lines)


SYSTEM = None


def tasks():
    """The rules of every task, in the system part: the small model follows rules given there much better than
    rules at the end of the user's part (measured on eval/hard.jsonl), and they still cost nothing after the
    first call."""
    from zmap_agent import ANSWER_TASK, ROUTE_TASK
    from zmap_judge import TASK as JUDGE_TASK

    return "\n\n".join(f"Task {name}:\n{text.strip()}" for name, text in
                        (("ROUTE", ROUTE_TASK), ("ANSWER", ANSWER_TASK), ("JUDGE", JUDGE_TASK)))


def system():
    global SYSTEM
    if SYSTEM is None:
        SYSTEM = IDENTITY + "\n" + tools() + "\n\n" + tasks()
    return SYSTEM


_FILES = {}


def file_block(path, lexicon=None):
    """The selected file: size, every column with its kind and some labels, embeddings and layers.
    Cached per file version, so the text — and the model's cache of it — stays the same between calls."""
    if path is None:
        return "Selected file: none."
    import h5py

    from zmap_lexicon import lexicon_for
    from zmap_parser import describe_file

    path = Path(path)
    key = (str(path), path.stat().st_mtime_ns)
    if key in _FILES:
        return _FILES[key]
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon or lexicon_for(path, dataset)
        listing = describe_file(lexicon)[0]
        obsm = ", ".join(dataset["obsm"].keys()) if "obsm" in dataset else "none"
        layers = ", ".join(dataset["layers"].keys()) if "layers" in dataset else "none"
    rows = lexicon.rows
    text = (f"Selected file: {path.name} ({rows.get('obs', '?')} cells x {rows.get('var', '?')} genes)\n"
            f"Columns (obs.* = per cell, var.* = per gene):\n{listing}\n"
            f"Embeddings (obsm): {obsm or 'none'}\nLayers: {layers or 'none'}")
    if len(_FILES) > 16:
        _FILES.clear()
    _FILES[key] = text
    return text


def topic_block(topic, evidence=None):
    """The last result: what it was, its parameters, readings, evidence and the terms it can explain."""
    if topic is None:
        return ""
    from zmap_judge import evidence_text
    from zmap_topics import term_names

    evidence = list(evidence if evidence is not None else (topic.extra.get("evidence") or ()))
    terms = term_names(topic)
    return ("Last result:\n" + evidence_text(topic, evidence)
            + (f"\nTerms it can explain: {', '.join(terms)}" if terms else ""))


def turns_block(recent):
    if not recent:
        return ""
    return "Last turns:\n" + "\n".join(f"Q: {turn.get('question')}\nA: {str(turn.get('reply', ''))[:TURN_CHARS]}"
                                       for turn in list(recent)[-TURNS:])


def messages(path, topic, recent, task, message, notes=(), lexicon=None, evidence=None, language=None, memory=""):
    """``task`` is ROUTE, ANSWER or JUDGE (its rules are in the system part). ``memory``: zmap_ledger.block, what
    the conversation established beyond the last turns (after the file block, which stays cached)."""
    parts = [file_block(path, lexicon), memory, topic_block(topic, evidence), turns_block(recent)]
    if notes:
        parts.append("Reference notes (accurate, from this app):\n" + "\n".join(f"- {note}" for note in notes))
    parts += [f"Task: {task}" + (f" (write in {language})" if language else ""), f"Message: {message}"]
    return [{"role": "system", "content": system()},
            {"role": "user", "content": "\n\n".join(part for part in parts if part)}]
