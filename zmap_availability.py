"""「数据里有没有 doublet score」「is the doublet score available in this dataset?」

Whether the selected upload already holds something: obs / var columns, obsm embeddings and layers whose names
match what the question names (a column name, or a concept such as doublets, HVGs, cell types). The answer lists
what was found with a one-line summary of each, or says plainly that nothing matches and what could be done.
"""

import re

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

PRESENCE = re.compile(r"有没有|有无|是否有|是否包含|有.{0,24}吗|包含.{0,24}吗|存在.{0,12}吗|在不在|"
                      r"(?<![a-z])(?:is|are)\s+(?:there\s+)?(?:an?\s+|the\s+|any\s+)?.{0,40}\b(?:available|present|included|stored|there)\b|"
                      r"(?<![a-z])(?:is|are)\s+there\b|(?<![a-z])(?:does|do)\s+(?:this|the|my|it).{0,40}\b(?:have|contain|include)\b|"
                      r"(?<![a-z])(?:already\s+)?(?:has|have)\s+(?:a|an|any)\b")
COUNT = re.compile(r"多少|几个|几种|(?<![a-z])how\s+many(?![a-z])")
# Concepts with no role of their own in the lexicon: words → name fragments of columns / keys.
EXTRA = {   # pattern, name fragments, where to look
    "doublet score": (r"双细胞(?:分数|得分|评分)|doublet[\s_-]*scores?", ("doublet_score", "doublet_scores", "scrublet",
                                                                            "scdblfinder"), ("obs",)),
    "umap": (r"(?<![a-z0-9])umap(?![a-z])", ("umap",), ("obsm",)),
    "pca": (r"(?<![a-z0-9])pca(?![a-z])|主成分", ("pca",), ("obsm",)),
    "counts": (r"原始计数|(?<![a-z])raw\s+counts?(?![a-z])|(?<![a-z_])counts?\s+(?:layer|matrix)|计数(?:矩阵|层)?(?=.{0,6}(?:吗|没有))",
               ("counts", "raw_nolog", "raw_counts", "raw"), ("layers", "X")),
    # a share per cell (「线粒体比例」 "percent mito") is an obs metric, not the var flag of mitochondrial genes
    "mito share": (r"线粒体(?:基因)?(?:的)?(?:比例|占比|百分比|含量|比率)|(?<![a-z])(?:percent|pct|fraction|share)[\s_-]*(?:of[\s_-]*)?(?:mito(?:chondrial)?|mt)(?![a-z])|"
                   r"(?<![a-z])mito(?:chondrial)?[\s_-]*(?:percent(?:age)?|fraction|ratio|reads?)(?![a-z])",
                   ("pct_counts_mt", "pct_counts_mito", "percent_mito", "percent.mt", "pct_mt", "mito_frac", "frac_mito", "total_counts_mt"), ("obs",)),
    "ribo share": (r"核糖体(?:基因)?(?:的)?(?:比例|占比|百分比|含量)|(?<![a-z])(?:percent|pct|fraction)[\s_-]*(?:of[\s_-]*)?ribo(?:somal)?(?![a-z])",
                   ("pct_counts_ribo", "percent_ribo", "pct_ribo", "total_counts_ribo"), ("obs",)),
    "cell cycle": (r"细胞周期|cell[\s_-]*cycle", ("phase", "s_score", "g2m_score", "cell_cycle", "cycle"), ("obs",)),
    "qc": (r"质控|(?<![a-z])qc(?![a-z])", ("n_genes", "total_counts", "pct_counts", "n_counts"), ("obs",)),
}
EVERYWHERE = ("obs", "var", "obsm", "layers")


def wants_availability(text):
    lower = normalized(text)
    return bool(PRESENCE.search(lower)) and not COUNT.search(lower)


def _fragments(lower, lexicon):
    """Name fragments to look for, from roles and the extra concepts named in the question."""
    from zmap_lexicon import ROLES

    fragments, concepts = [], []          # (fragment, tables); concepts: the question's own words
    for name, (pattern, names, tables) in EXTRA.items():
        match = re.search(pattern, lower)
        if match:
            concepts.append(_words(match.group(0), name))
            fragments += [(n, tables) for n in names]
    for name, (pattern, table, _, names, contains) in ROLES.items():
        match = re.search(pattern, lower)
        if match and not any(match.group(0) in c or c in match.group(0) for c in concepts):
            concepts.append(_words(match.group(0), name))
            fragments += [(n.casefold(), (table,)) for n in names] + ([(contains.casefold(), (table,))] if contains else [])
    return fragments, concepts


ENGLISH = {"mito share": "mitochondrial share", "ribo share": "ribosomal share", "cell cycle": "cell cycle", "counts": "raw counts", "qc": "QC metrics", "doublet": "doublets", "ribo": "ribosomal genes",
           "mito": "mitochondrial genes", "hvg": "highly variable genes", "celltype": "cell types", "cluster": "clusters",
           "individual": "individuals", "stage": "stages"}


def _words(found, concept):
    """The question's own words in Chinese replies; a plain English name in English ones."""
    from zmap_i18n import current

    found = found.strip()
    if current() == "en" and re.search(r"[\u3400-\u9fff]", found):
        return ENGLISH.get(concept, concept)
    return found


GENERIC = set("""a an the any this that these those my our it its is are was be been there here have has had does do did
include includes included contain contains stored store available present already data dataset datasets file files h5ad
anndata object column columns field fields value values cell cells gene genes score scores info information in of for
with on and or any some what which how whether i we you please can could would""".split())


def _plain_words(lower):
    """For a thing no vocabulary knows (「cell cycle scores」): look for its own English words in every table.

    Returns name fragments the way _fragments does. Chinese-only phrases give none — the question goes on to the
    other answerers rather than being matched character by character."""
    words = [w for w in re.findall(r"[a-z][a-z0-9]{2,}", lower) if w not in GENERIC]
    if not words:
        return [], []
    fragments = ["_".join(words)] + words if len(words) > 1 else words
    return [(f, EVERYWHERE) for f in dict.fromkeys(fragments)], [" ".join(words)]


def _contains(name, fragment):
    """fragment occurs in name at a word start: 「s_score」 is in 「S_score」 but not in 「diff_neurons_score」."""
    return bool(re.search(r"(?<![a-z0-9])" + re.escape(fragment), name.casefold()))


def _summary(dataset, table, column):
    from zmap_analysis import _cell_labels
    from zmap_h5ad import child, frame_info, frame_values

    frame = child(dataset, table)
    n, _, _ = frame_info(frame)
    info = column
    if info.kind == "bool":
        labels = _cell_labels(frame, n, info.name)
        true = int(sum(1 for v in labels if str(v).casefold() == "true"))
        return T("True/False，{0:,} 个为 True", true)
    if info.kind == "category":
        return T("类别，{0:,} 种", info.distinct)
    if info.kind == "numeric":
        values = np.asarray([float(v) for v in frame_values(frame, info.name, slice(0, n)) if v is not None], dtype=float)
        values = values[np.isfinite(values)]
        if len(values):
            return T("数值，{0:.4g}–{1:.4g}，中位数 {2:.4g}", values.min(), values.max(), float(np.median(values)))
    return T("{0}，{1:,} 种取值", info.kind, info.distinct)


def _table_text(table, n):
    return {"obs": lambda: T("obs 的 {0:,} 列", n), "var": lambda: T("var 的 {0:,} 列", n),
            "obsm": lambda: T("obsm 的 {0:,} 个嵌入", n), "layers": lambda: T("layers 的 {0:,} 个表达层", n)}[table]()


def _search_report(dataset, lexicon, fragments):
    """(where it looked, the name fragments it used, the closest names it saw) for a "not found" reply."""
    import difflib

    from zmap_embedding import obsm_keys
    from zmap_h5ad import child

    layers = child(dataset, "layers")
    names = {"obs": list(lexicon.columns.get("obs", {})), "var": list(lexicon.columns.get("var", {})),
             "obsm": list(obsm_keys(dataset)), "layers": list(layers.keys()) if layers is not None else []}
    tables = [t for t in EVERYWHERE if any(t in where for _, where in fragments)] or list(EVERYWHERE)
    searched = "、".join(_table_text(t, len(names[t])) for t in tables)
    looked_for = list(dict.fromkeys(f for f, _ in fragments))
    pool = {f"{t}.{n}": n.casefold() for t in tables for n in names[t]}
    scored = []
    for label, name in pool.items():
        score = max((difflib.SequenceMatcher(None, f, name).ratio() for f in looked_for), default=0)
        if score >= 0.5:
            scored.append((score, label))
    closest = [label for _, label in sorted(scored, reverse=True)[:3]]
    return searched, looked_for, closest


def availability(dataset, file, lexicon, text):
    from zmap_embedding import obsm_keys
    from zmap_h5ad import child

    lower = normalized(text)
    fragments, concepts = _fragments(lower, lexicon)
    mentions, _ = lexicon.link(lower)
    named = {(m.table, m.column) for m in mentions if m.kind == "column" and m.column}
    if any(m.kind == "value" for m in mentions):        # 「RA 组有双细胞吗」 asks about cells, not about columns
        return None
    if not fragments and not named:
        if any(m.kind == "gene" for m in mentions) or any(w in lexicon.genes for w in re.findall(r"[a-z0-9][a-z0-9._-]+", lower)):
            return None                          # 「文件里有没有 cdx4」 is a gene question, answered elsewhere
        fragments, concepts = _plain_words(lower)
        if not fragments:
            return None
    hits = []
    match = lambda key, table: any(_contains(key, f) and table in tables for f, tables in fragments)
    for table in ("obs", "var"):
        for name, column in lexicon.columns.get(table, {}).items():
            if (table, name) in named or match(name, table):
                hits.append((table, name, _summary(dataset, table, column)))
    for name, shape in obsm_keys(dataset).items():
        if match(name, "obsm"):
            hits.append(("obsm", name, T("{0:,} × {1}", shape[0], shape[1])))
    layers = child(dataset, "layers")
    for name in (layers.keys() if layers is not None else []):
        if match(name, "layers"):
            from zmap_analysis import _sample_values

            values = _sample_values(layers[name])
            values = values[values != 0]
            integer = len(values) and bool(np.all(np.mod(values, 1) == 0)) and bool((values >= 0).all())
            hits.append(("layers", name, T("整数计数") if integer else T("非整数（已归一化或取过对数）")))
    if any("X" in tables for _, tables in fragments):
        from zmap_analysis import choose_matrix

        try:
            kind, matrix, _ = choose_matrix(dataset, lexicon.rows["obs"], lexicon.rows["var"])
            if kind == "counts" and matrix == "X":
                hits.append(("", "X", T("主矩阵是整数计数")))
        except Exception:
            pass
    asked = "、".join(concepts) or "、".join(c for _, c in sorted(named))
    if not hits:
        looked = {f for f, _ in fragments}
        if looked & {"doublet_score", "scrublet"} or "doublet" in concepts:
            hint = T("可以说「算一下双细胞分数」在 C4 上计算。")
        elif looked & {"umap", "pca"}:
            hint = T("可以说「计算 UMAP」在 C4 上计算，结果另存为新文件。")
        else:
            hint = T("可以说「这个文件有哪些列」查看全部列。")
        searched, looked_for, closest = _search_report(dataset, lexicon, fragments)
        lines = [T("没有。{0} 里没有找到和「{1}」相关的列、嵌入或表达层。", file["name"], asked),
                 T("查找范围：{0}。", searched)]
        if looked_for:
            lines.append(T("按名字包含这些片段查找：{0}。", "、".join(looked_for)))
        if closest:
            lines.append(T("名字最接近的是 {0}，但不像同一样东西；如果其实就是它，可以直接说列名。", "、".join(closest)))
        lines.append(hint)
        return {"message": "\n".join(lines),
                "routing": {"method": "query", "op": "availability",
                            "query": {"concepts": concepts, "found": [], "fragments": looked_for, "closest": closest}},
                "dataset_context": {**file}}
    from zmap_provenance import provenance

    predicted = provenance(dataset)
    marked = lambda table, name: T("（本工具预测/计算）") if (name in predicted or f"obsm.{name}" in predicted) else ""
    lines = [f"· {table + '.' if table else ''}{name}：{summary}{marked(table, name)}" for table, name, summary in hits[:20]]
    more = T("……另有 {0} 项", len(hits) - 20) if len(hits) > 20 else ""
    first = next(((t, n) for t, n, _ in hits if t in ("obs", "var")), None)
    numeric = next((n for t, n, _ in hits if t in ("obs", "var") and lexicon.column(t, n).kind == "numeric"), None)
    embedded = next((n for t, n, _ in hits if t == "obsm"), None)
    tip = T("可以说「画 {0} 的分布」查看。", numeric) if numeric else (T("可以说「画 {0}」查看。", embedded) if embedded else "")
    message = T("有。{0} 里和「{1}」相关的有：\n{2}{3}\n{4}", file["name"], asked, "\n".join(lines), more, tip).rstrip("\n")
    return {"message": message + "\n" + T("来源 {0}", file["name"]),
            "routing": {"method": "query", "op": "availability",
                        "query": {"concepts": concepts, "found": [f"{t}.{n}" for t, n, _ in hits]}},
            "dataset_context": {**file, **({"table": first[0], "column": first[1]} if first else {})}}


def try_availability(root, question, context):
    import h5py
    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    if not wants_availability(question):
        return None
    context = context if isinstance(context, dict) else {}
    if not context.get("upload_id"):
        return None
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    if not file["name"].casefold().endswith(".h5ad"):
        return None
    with h5py.File(path, "r") as dataset:
        return availability(dataset, file, lexicon_for(path, dataset), question)
