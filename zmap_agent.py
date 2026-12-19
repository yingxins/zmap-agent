"""The local model as the dialog's dispatcher: it decides whether a question belongs to one of the tools (the
rule-based routes) or should be answered in its own words.

Fast lane first — no model, exact and quick:
* answers to an open question (a confirmation, a menu choice, 「保存」), handled by the steps before this one;
* commands (「帮我去除批次效应」「画 UMAP」「run harmony」): not questions, so they go straight to the rules;
* data questions the structured query layer answers exactly (「每个 cluster 有多少细胞」).

Every other question goes to the model with the list of tools, the selected file's outline, the last result and
the last few turns. It returns ``{"route": "tool" | "answer", "tool": …, "answer": …}``:
* ``tool``: the question needs something a tool computes → the rule-based steps take the message as it is;
* ``answer``: explanations, concepts, method comparisons, advice, interpretation of what is in the context →
  the model's answer is shown. Numbers about the user's data may only be ones the context has: a line with any
  other number is dropped (small counts such as 「三种方法」 are allowed). If nothing survives, the rules answer.

Without the model (not installed, ``agent_engine: off``, or an error) the rules answer as before.
"""

import os
import re
from pathlib import Path

from zmap_i18n import T, current as language

QUESTION = re.compile(
    r"[?？]|吗\s*$|呢\s*$|么\s*$|什么|怎么|为什么|为啥|如何|哪个|哪些|哪种|是否|能否|能不能|可不可以|会不会|要不要|"
    r"区别|差别|不同在|对比一下|比较一下|解释|介绍|意思|原理|建议|应该|该不该|好不好|行不行|有用吗|合适吗|"
    r"^(?:what|why|how|which|who|when|where|is|are|does|do|did|can|could|should|would|will|shall)\b|"
    r"(?<![a-z])(?:explain|difference|differ|meaning|recommend|suggest|tell me about|pros and cons|versus|vs\.?)(?![a-z])",
    re.I)
# Requests phrased as questions are still commands: 「能帮我画个 UMAP 吗」"can you run harmony"
COMMAND = re.compile(
    r"^(?:请|帮我|麻烦|给我|能不能帮我|可以帮我|能帮我|你能帮我)|帮我(?:画|算|做|跑|计算|去除|注释|映射|保存)|"
    r"^(?:can|could|would|will)\s+you\s+(?:please\s+)?(?:plot|draw|run|compute|calculate|recompute|remove|annotate|map|"
    r"project|save|show|make|do)\b|^please\b",
    re.I)

# Questions that ask for advice or an explanation even when they name something countable
# (「怎么选高变基因的数量」 is not 「有多少高变基因」): the query layer does not take them.
ADVICE = re.compile(
    r"怎么选|如何选|怎么定|如何确定|应该|该不该|为什么|为啥|区别|差别|是什么意思|什么意思|什么是|是什么|原理|解释|"
    r"(?<![a-z])(?:how\s+should|how\s+do\s+i\s+(?:choose|pick|decide|set)|should\s+i|why|difference|what\s+is|"
    r"what\s+are|what\s+does|explain|meaning)(?![a-z])", re.I)

# Quantities about the data (「平均每个细胞测到多少基因」"how deeply were the cells sequenced"): the rules and the query
# layer compute them; the model must not answer them in words.
DATA = re.compile(
    r"多少|几个|几种|平均|中位|均值|总共|一共|比例|占比|分布|测序深度|每个细胞|"
    r"(?<![a-z])(?:how\s+many|how\s+much|how\s+deep(?:ly)?|average|mean|median|typical|per\s+cell|fraction|"
    r"proportion|percentage|distribution|total)(?![a-z])", re.I)

SMALL = 10              # 「三种方法」「两步」: counts this small need no source
MAX_ANSWER = 1400       # characters


def enabled(config):
    if (config or {}).get("agent_engine", "first") == "off":
        return False
    if os.environ.get("ZMAP_CHAT_GGUF"):
        return True
    try:
        from zmap_react_model import EXECUTABLE, MODEL
    except ImportError:
        return False
    return EXECUTABLE.is_file() and MODEL.is_file()


def is_question(text):
    """A question for the dispatcher, not a command for the rules."""
    lower = text.strip().casefold()
    return bool(QUESTION.search(lower)) and not COMMAND.search(lower)


def wants_advice(text):
    return bool(ADVICE.search(text.strip().casefold()))


def asks_for_data(text):
    """A quantity about the selected data, not advice about it."""
    return bool(DATA.search(text.strip().casefold())) and not wants_advice(text)


def general_notes():
    """Short, checked notes on common concepts the app's own texts do not cover."""
    return (
        (r"高变基因|highly\s+variable|hvg", T("高变基因（HVG）：在细胞之间变化最大的基因，用来做 PCA、聚类和整合，去掉主要是噪声的基因。"
                                          "常用 2000 个左右（scanpy、Seurat 的默认），数据很异质或细胞类型很多时可以用 3000–5000；"
                                          "太少会漏掉稀有类型的标记基因，太多会引入噪声。有多个批次时按批次挑选（batch_key）更稳。")),
        (r"质控|质量控制|(?<![a-z])qc(?![a-z])|quality\s+control|线粒体|mitochondri|pct_counts_mt|total_counts|n_genes",
         T("质控（QC）：常看每个细胞的总计数（total_counts）、检测到的基因数（n_genes_by_counts）和线粒体基因占比（pct_counts_mt）。"
           "计数或基因数太低多是空液滴或破损细胞，太高可能是双细胞；线粒体占比高常是濒死细胞。阈值要看分布定，不同组织差别很大。")),
        (r"归一化|标准化|normali[sz]|log1p|对数", T("归一化：把每个细胞的总计数缩放到相同（常用 1e4，normalize_total），再取 log1p，减小测序深度的影响。"
                                                  "差异表达和可视化常用 log 归一化后的值；scVI 这类模型直接用原始计数。")),
        (r"聚类|leiden|louvain|cluster", T("聚类：在 PCA（或校正后的嵌入）上建 kNN 图，再用 Leiden 算法分群；resolution 越大群越多。"
                                           "群的数量没有唯一正确答案，要结合标记基因和生物学判断。")),
        (r"双细胞|doublet", T("双细胞：一个液滴里装进了两个细胞，表达像两种细胞的混合。常用 Scrublet（模拟双细胞后打分）和 scDblFinder；"
                               "要按样本分别算，阈值附近的细胞要结合标记基因判断。")),
        (r"umap|t-?sne|pca|降维|主成分", T("PCA 是线性降维，主成分按解释的方差排序，常作为近邻图、聚类和整合的输入；UMAP 是非线性的二维可视化，"
                                         "保留局部近邻关系，但群之间的距离和群的大小没有定量含义，不应据此下结论。")),
        (r"批次效应|batch\s+effect|批次", T("批次效应：不同样本、测序批次或平台带来的技术差异，会让同一种细胞按批次分开。去批次的目的是让同类细胞跨批次混在一起，"
                                          "同时保留不同细胞类型、处理条件之间的真实差异；如果批次和处理条件完全重合，去批次会把处理效应也去掉。")),
    )


def notes_for(question):
    """The app's own explanations (metrics, methods, parameters) and the general notes that the question names."""
    from zmap_harmony import METHODS, methods_comparison, settings
    from zmap_topics import _batch_terms, baseline_term, embedding_plot, harmony

    lower = question.casefold()
    # most specific first: the comparison of the methods, each method's own words, the metrics, then general notes
    entries = [(r"(?:harmony|scanorama|scvi).*(?:harmony|scanorama|scvi)|三种方法|these\s+methods", methods_comparison())]
    for method in METHODS:
        entries += list(harmony({"harmony": settings(method, "batch")}, "", [], 0).terms)
    entries += list(_batch_terms()) + [baseline_term()] + list(general_notes())
    entries += [entry for entry in embedding_plot("X_umap", "", 0).terms if not entry[1].startswith("X_")]
    found = []
    for pattern, text in entries:
        if re.search(pattern, lower, re.I) and text not in found:
            found.append(text)
    return found[:5]


def tools():
    """「id: what it does」 for every tool card (zmap_cards), in English to keep the prompt short."""
    from zmap_cards import CARDS

    seen, lines = set(), []
    for card in CARDS:
        key = card.action or card.key
        if key in seen:
            continue
        seen.add(key)
        lines.append(f"- {key}: {card.title_en or card.title}. {card.summary_en or card.summary}")
    lines.append("- data_query: counts, lists, summaries, cross-tables, gene expression and statistics computed "
                 "from the selected file (cells per group, which columns/labels/genes exist, means, fractions).")
    lines.append("- zmap_lookup: facts from the ZMAP zebrafish atlas or Zebrahub (where a gene is expressed, cell "
                 "types and stages in the reference).")
    return "\n".join(lines)


def file_outline(path):
    """The selected upload in a few lines: size, obs columns (with a few labels), obsm keys, layers."""
    import h5py

    from zmap_h5ad import child, frame_info

    lines = [f"Selected file: {Path(path).name}"]
    try:
        with h5py.File(path, "r") as dataset:
            obs = child(dataset, "obs")
            n_obs, _, columns = frame_info(obs)
            n_vars = frame_info(child(dataset, "var"))[0]
            lines.append(f"{n_obs} cells x {n_vars} genes")
            shown = []
            for name in list(columns)[:25]:
                node = obs[name] if name in obs else None
                labels = ""
                if isinstance(node, h5py.Group) and "categories" in node:
                    cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:6]]
                    labels = f" ({len(node['categories'])} labels, e.g. {', '.join(cats)})"
                shown.append(name + labels)
            lines.append("obs columns: " + "; ".join(shown))
            if "obsm" in dataset:
                lines.append("obsm (embeddings): " + ", ".join(dataset["obsm"].keys()))
            if "layers" in dataset:
                lines.append("layers: " + (", ".join(dataset["layers"].keys()) or "none"))
    except (OSError, KeyError, TypeError, ValueError):
        pass
    return "\n".join(lines)


def context_text(path, topic, recent):
    from zmap_judge import evidence_text

    parts = []
    if path is not None:
        parts.append(file_outline(path))
    else:
        parts.append("No file is selected.")
    if topic is not None:
        parts.append("Last result:\n" + evidence_text(topic, list(topic.extra.get("evidence") or [])))
    if recent:
        parts.append("Last turns:\n" + "\n".join(f"Q: {r.get('question')}\nA: {str(r.get('reply'))[:300]}"
                                                 for r in recent[-3:]))
    return "\n\n".join(parts)


ROUTE_SCHEMA = {
    "type": "object",
    "properties": {"route": {"enum": ["tool", "answer"]}, "tool": {"type": "string", "maxLength": 32}},
    "required": ["route", "tool"],
}
ANSWER_SCHEMA = {"type": "object", "properties": {"answer": {"type": "string", "maxLength": MAX_ANSWER}},
                 "required": ["answer"]}

ROUTE_SYSTEM = """You route messages inside ZMAP Agent, a local app for zebrafish single-cell data (the ZMAP atlas
and the user's own .h5ad files). Its tools compute things exactly:
{tools}

route "tool" (with the tool id) when the message asks for something a tool does, or needs numbers, genes, labels,
plots or results from the user's data or the ZMAP atlas that are not in the context.
route "answer" (tool "") when it can be answered from general knowledge and the context: explaining concepts,
methods or parameters, comparing methods, interpreting results already in the context, advice on what to do next,
how to use this app, general biology, or anything unrelated to this app."""

ANSWER_SYSTEM = """You are the assistant inside ZMAP Agent, a local app for zebrafish single-cell data (the ZMAP atlas
and the user's own .h5ad files). Answer the user's message in {language}, concisely and concretely (short paragraphs
or lines starting with "· "). When reference notes are given, base the answer on them and do not contradict them;
if you are not sure about something, say so instead of guessing. Never invent numbers, genes, columns or results about the user's data: only copy
numbers that appear in the context. When a computation would help, name the request to type in this app (for
example 「评估批次效应」 / "evaluate the batch effect", 「去除批次效应」 / "remove the batch effect", 「画 UMAP」 /
"plot the UMAP"). If the message has nothing to do with single-cell analysis, zebrafish biology or this app, say in
one sentence that you can only help with those."""


def _allowed(context):
    from zmap_judge import _numbers

    return _numbers(context) | {str(n) for n in range(SMALL + 1)}


def clean(answer, context):
    """The answer without lines whose numbers the context does not have."""
    from zmap_judge import _numbers

    allowed = _allowed(context)
    kept = []
    for line in str(answer or "").strip().splitlines():
        sentences = re.split(r"(?<=[。！？!?；;])|(?<=\.)\s+", line)
        good = [s for s in sentences if s.strip() and _numbers(s) <= allowed]
        if good:
            kept.append("".join(good).strip() if len(good) < len(sentences) else line.strip())
    return "\n".join(kept).strip()


def dispatch(question, path, topic, recent, decide):
    """("tool", tool) | ("answer", text) | (None, None) when the model gives nothing usable.

    Two calls: a short routing decision (tools listed), then — only for an answer — the answer itself (no tool
    list, so it starts sooner)."""
    context = context_text(path, topic, recent)
    user = f"Context:\n{context}\n\nUser message: {question}"
    route = call(decide, [{"role": "system", "content": ROUTE_SYSTEM.replace("{tools}", tools())},
                          {"role": "user", "content": user}], ROUTE_SCHEMA, 40)
    if not isinstance(route, dict):
        return None, None
    if route.get("route") == "tool":
        return "tool", str(route.get("tool") or "")
    if route.get("route") != "answer":
        return None, None
    lang = "Chinese (简体中文)" if language() == "zh" else "English"
    notes = notes_for(question)
    if notes:
        user = "Reference notes (accurate, from this app):\n" + "\n".join(f"- {n}" for n in notes) + "\n\n" + user
    out = call(decide, [{"role": "system", "content": ANSWER_SYSTEM.replace("{language}", lang)},
                        {"role": "user", "content": user}], ANSWER_SCHEMA, 520)
    text = clean((out or {}).get("answer") if isinstance(out, dict) else "", context + "\n".join(notes))
    return ("answer", (text, bool(notes))) if text else (None, None)


def call(decide, messages, schema, max_tokens):
    try:
        return decide(messages, schema, max_tokens=max_tokens)
    except TypeError:                                   # a decide() without max_tokens
        return decide(messages, schema)


def reply(answer):
    text, from_notes = answer
    footer = T("（本机模型根据软件里的说明回答；涉及你数据的数字只引用已经算出的结果。）") if from_notes else \
        T("（本机小模型凭一般知识回答，可能不准确，重要的结论请核对文献；涉及你数据的数字只引用已经算出的结果。）")
    return {"message": text + "\n" + footer, "local_metadata": True,
            "routing": {"method": "agent", "op": "answer", "notes": from_notes}}
