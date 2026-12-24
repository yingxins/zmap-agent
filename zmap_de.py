"""Differential expression, confirmed before it runs: the comparison, the method, its parameters and the plots.

Methods: Wilcoxon on cells (here, fast; p-values too small when cells of one sample are compared as if
independent), or pseudobulk on C4 (PyDESeq2, edgeR; needs biological replicates and raw counts). The default is
pseudobulk PyDESeq2 when the file has replicates for the compared groups, Wilcoxon otherwise.

Plots: volcano, MA, heatmap of the top genes (cells for Wilcoxon, samples for pseudobulk), dot plot and violins
(Wilcoxon). Marker genes per group (「每个 cluster 的 marker」) are not this module's: they run directly.
"""

import re

import numpy as np

from zmap_differential import (LABELS, METHOD_WORDS, NotDifferential, _nested, celltype_column, named_method,
                               obs_columns, per_group_samples, replicate_column, wants_de)
from zmap_i18n import T
from zmap_metadata import normalized

PLOTS = ("volcano", "ma", "heatmap", "dotplot", "violin")
PSEUDOBULK_PLOTS = ("volcano", "ma", "heatmap")
PLOT_WORDS = {"volcano": r"火山图?|volcano", "ma": r"(?<![a-z])ma\s*(?:图|plot)|(?<![a-z])ma(?![a-z])|md\s*plot",
              "heatmap": r"热图|heat\s*-?map", "dotplot": r"点图|气泡图|dot\s*-?plot|bubble",
              "violin": r"小提琴图?|violins?"}
DE_METHODS = ("wilcoxon", "pydeseq2", "edger")
DEFAULTS = {"fdr": 0.05, "log2fc": 0.5, "top_n": 20, "min_cells": 10}
RANGES = {"fdr": (0.001, 0.5, float), "log2fc": (0.0, 10.0, float), "top_n": (5, 100, int), "min_cells": (1, 1000, int)}
PARAM_WORDS = {"fdr": r"(?<![a-z])(?:fdr|padj|q)(?![a-z])|错误发现率",
               "log2fc": r"log2\s*_?\s*fc|log2\s*fold\s*change|倍数(?:变化)?(?:阈值)?",
               "top_n": r"top[_\s-]?n|(?<![a-z])top(?![a-z])|前",
               "min_cells": r"min[_\s-]?cells|最少细胞数?"}
MARKER_WORDS = re.compile(r"marker|标记基因|标志基因|特征基因|标记物")
HEATMAP_CELLS = 200      # cells per group shown in the Wilcoxon heatmap
VIOLIN_CELLS = 1500
VIOLIN_GENES = 6


def plot_label(name):
    return {"volcano": T("火山图"), "ma": T("MA 图"), "heatmap": T("热图"), "dotplot": T("点图"),
            "violin": T("小提琴图")}[name]


def is_pseudobulk(plan):
    return plan["method"] in ("pydeseq2", "edger")


LAYER_QUESTION = re.compile(
    r"(?:哪个|哪一个|哪层|哪一层|什么|哪些)\s*(?:layer|层|矩阵|数据|表达值|counts?)|用(?:的)?(?:是)?\s*(?:哪|什么)|"
    r"(?<![a-z])(?:which|what)\s+(?:layer|matrix|data|counts?|expression\s+values?)|"
    r"(?<![a-z])(?:raw\s+counts?|normali[sz]ed)\s*\?", re.I)


def asks_layer(text):
    """「差异表达用的是哪个 layer」"which layer do you use for DE? raw counts?": a question, answered from the file."""
    from zmap_analysis import DE_CUE

    lower = normalized(text)
    return bool(LAYER_QUESTION.search(lower) and (DE_CUE.search(lower) or wants_de(lower) or re.search(r"(?<![a-z])de(?![a-z])", lower)))


def layer_answer(dataset, file_name):
    """Which matrix each DE method reads in this file, and why."""
    from zmap_analysis import choose_matrix, unit_text
    from zmap_h5ad import child, frame_info
    from zmap_preprocess import inspect

    state = inspect(dataset)
    n_cells = frame_info(child(dataset, "obs"))[0]
    n_genes = frame_info(child(dataset, "var"))[0]
    lines = [T("{0} 里差异表达用的矩阵：", file_name)]
    if state["zmap_preprocessed"] and state["x_kind"] == "log":
        lines.append(T("· Wilcoxon（本机）：X，已经按 ZMAP 的做法预处理过（log1p），直接用。"))
    else:
        try:
            kind, matrix, _ = choose_matrix(dataset, n_cells, n_genes)
            lines.append(T("· Wilcoxon（本机）：{0}，按 {1} 算。", matrix, unit_text(kind)))
        except Exception:  # noqa: BLE001
            lines.append(T("· Wilcoxon（本机）：没有找到非负的表达矩阵。"))
    lines.append(T("· pseudobulk（PyDESeq2 / edgeR，C4）：原始计数 {0}，每个样本×细胞类型加起来，不先 normalize（DESeq2 / edgeR 自己做）。",
                   state["counts"]) if state["counts"] else T("· pseudobulk：这份文件里没有找到原始计数，做不了。"))
    others = [f"{m['path']}" for m in state["matrices"] if m["path"] != state["counts"]]
    if others:
        lines.append(T("其他矩阵（{0}）不用来做差异表达：它们不是整数计数，或已经 log / scale 过。", "、".join(others)))
    lines.append(T("做差异表达时，确认计划里也会写出用哪个矩阵，可以说「表达值用 <layer>」改。"))
    return "\n".join(lines)


# ───────────────────────────── the plan ─────────────────────────────

def plan_de(path, dataset, text):
    """The plan for a two-group expression comparison, or None when the message is not one (marker genes per group,
    or a DE question the rules answer or decline themselves)."""
    from zmap_analysis import DE_CUE, NotAnalysis, choose_matrix, parse_de
    from zmap_differential import choose_columns
    from zmap_h5ad import child, frame_info
    from zmap_lexicon import lexicon_for
    from zmap_preprocess import inspect

    lower = normalized(text)
    if MARKER_WORDS.search(lower) and not wants_de(text):
        return None                          # 「PSM 有哪些 marker」: marker look-ups run directly
    columns, n_cells = obs_columns(dataset)
    parsed, missing = None, None
    if DE_CUE.search(lower):
        try:
            parsed = parse_de(lower, lexicon_for(path, dataset))
        except NotAnalysis as exc:
            missing = str(exc)               # 「做差异表达」 with no groups: perhaps the file has an obvious condition
        if parsed and parsed["markers"]:
            return None
    if parsed:
        condition, test = parsed["column"], str(parsed["a"][0])
        reference = str(parsed["b"][0]) if parsed["b"] else None
        filters = {c: [str(v) for v in values] for c, values in parsed["filters"].items()}
    elif wants_de(text) or missing:
        try:
            condition, groups, _, _ = choose_columns(columns, text, "de")
        except NotDifferential:
            if missing:
                raise NotDifferential(missing) from None
            raise
        reference, test = groups
        filters = {}
    else:
        return None
    named = [name for name in columns if re.search(r"(?<![\w.])" + re.escape(normalized(name)) + r"(?![\w])", lower)]
    sample = replicate_column(columns, condition, (reference, test), named) if reference else None
    celltype = celltype_column(columns, condition, sample, named)
    state = inspect(dataset)
    counts = state["counts"]
    n_genes = frame_info(child(dataset, "var"))[0]
    if state["zmap_preprocessed"] and state["x_kind"] == "log":
        expression = {"path": "X", "kind": "log", "preprocessed": True}
    else:
        try:
            kind, matrix, _ = choose_matrix(dataset, n_cells, n_genes)
            expression = {"path": matrix, "kind": kind, "preprocessed": False}
        except Exception:  # noqa: BLE001
            expression = None
    method = named_method(text)
    if method not in DE_METHODS:
        method = "pydeseq2" if sample and reference and counts else "wilcoxon"
    plan = {"kind": "de", "method": method, "condition_key": condition, "groups": [reference, test],
            "filters": filters, "sample_key": sample, "celltype_key": celltype, "columns": sorted(columns),
            "counts": counts, "count_layer": (counts.split("/", 1)[1] if counts and counts.startswith("layers/") else ""),
            "matrix_kind": "counts" if counts else "", "matrix": counts or "", "expression": expression,
            "matrices": [m["path"] for m in state["matrices"]], "n_cells": n_cells, "plots": ["volcano"], **DEFAULTS}
    plan["samples"] = per_group_samples(columns, plan) if sample and reference else {}
    labels = columns.get(condition)
    if labels is not None:                   # cells per compared group (zmap_pitfalls: too few cells)
        keep = [all(str(columns[c][i]) in values for c, values in filters.items() if c in columns) for i in range(len(labels))]
        plan["group_cells"] = {str(g): sum(1 for v, k in zip(labels, keep) if k and str(v) == str(g))
                               for g in (reference, test) if g is not None}
    from zmap_pitfalls import confounded_batches

    plan["confounded"] = confounded_batches(columns, condition, (reference, test), skip=(sample,))
    update(plan, text, first=True)
    check(plan)
    return plan


def check(plan):
    reference, test = plan["groups"]
    if is_pseudobulk(plan):
        if reference is None:
            raise NotDifferential(T("pseudobulk 要比较两组条件；现在是 {0} 对其余细胞。请写出两组，例如「{0} 和 <另一组>」，"
                                    "或说「用 Wilcoxon」。", test))
        if not plan.get("sample_key"):
            raise NotDifferential(T("pseudobulk 需要生物学重复：没有找到在 {0} 和 {1} 里各有至少 2 个样本的列。请说「样本列 <列名>」，"
                                    "或说「用 Wilcoxon」在细胞层面比较。", reference, test))
        if not plan.get("counts"):
            raise NotDifferential(T("pseudobulk 需要原始计数（整数），这份文件里没有找到。可以说「用 Wilcoxon」。"))
    elif not plan.get("expression"):
        raise NotDifferential(T("这份文件里找不到非负的表达矩阵，做不了 Wilcoxon 检验。"))
    allowed = PSEUDOBULK_PLOTS if is_pseudobulk(plan) else PLOTS
    plan["plots"] = [p for p in plan["plots"] if p in allowed] or ["volcano"]


def question(plan):
    reference, test = plan["groups"]
    method = plan["method"]
    lines = [T("差异表达，计算前请确认比较、方法、参数和作图：")]
    against = reference if reference is not None else T("其余细胞")
    lines.append(T("· 比较：obs.{0} 里 {1} 相对 {2}", plan["condition_key"], test, against)
                 + (T("（{0} 是参照组）", reference) if reference is not None else ""))
    for column, values in plan["filters"].items():
        lines.append(T("· 只看：obs.{0} = {1}", column, "、".join(values)))
    others = [m for m in DE_METHODS if m != method]
    if method == "wilcoxon":
        lines.append(T("· 方法：Wilcoxon 秩和检验（本机，按细胞检验，快）。可换：{0}",
                       "、".join(T("「用 {0}」", LABELS[m]) for m in others)))
        e = plan["expression"]
        unit = T("预处理后的 log1p 值") if e.get("preprocessed") else {
            "counts": T("计数现算 log1p(每万计数)"), "tpm": T("log1p(TPM/100)"), "log": T("文件里的对数值")}.get(e["kind"], e["kind"])
        lines.append(T("· 表达值：{0}（{1}）", e["path"], unit))
    else:
        test_name = T("PyDESeq2（DESeq2 的 Wald 检验）") if method == "pydeseq2" else T("edgeR（filterByExpr、TMM、拟似然 F 检验）")
        lines.append(T("· 方法：pseudobulk + {0}，在 C4 上算。可换：{1}", test_name,
                       "、".join(T("「用 {0}」", LABELS[m]) for m in others)))
        lines.append(T("· 重复：obs.{0}（{1}）", plan["sample_key"], _samples_text(plan)))
        lines.append(T("· 细胞类型：obs.{0}（每种分别比较）", plan["celltype_key"]) if plan.get("celltype_key")
                     else T("· 细胞类型：不分，全部细胞一起"))
        lines.append(T("· 计数：{0}，每个样本×细胞类型加起来；少于 {1} 个细胞的样本不计", plan["counts"], plan["min_cells"]))
    lines.append(T("· 参数：FDR < {0:g}，|log2FC| ≥ {1:g}，列出和作图用前 {2} 个基因（上调、下调各一半）",
                   plan["fdr"], plan["log2fc"], plan["top_n"]))
    allowed = PSEUDOBULK_PLOTS if is_pseudobulk(plan) else PLOTS
    lines.append(T("· 作图：{0}（可选：{1}）", "、".join(plot_label(p) for p in plan["plots"]),
                   "、".join(plot_label(p) for p in allowed)))
    example = "min_cells 20" if is_pseudobulk(plan) else T("表达值用 {0}", next(
        (m for m in plan["matrices"] if m != plan["expression"]["path"]), "X"))
    from zmap_pitfalls import block, de_plan

    warnings = block(de_plan(plan))
    if warnings:
        lines.append(warnings)
    lines.append(T("回复「确认」开始；要改就直接写，例如「用 edgeR」「FDR 0.1」「log2FC 1」「top 30」「加热图」「只要火山图和 MA 图」"
                   "「参照组 {0}」「{1}」；回复「取消」放弃。", test, example))
    return "\n".join(lines)


def _samples_text(plan):
    reference, test = plan["groups"]
    return T("{0} 组 {1} 个样本，{2} 组 {3} 个样本", reference, plan["samples"].get(reference, "?"), test,
             plan["samples"].get(test, "?"))


def update(plan, text, first=False):
    """Changes written in reply to the question (or in the request itself, ``first``); returns the names changed."""
    lower = normalized(text)
    changed = []
    method = named_method(text)
    if method and method != plan["method"] and not first:
        if method not in DE_METHODS:
            raise NotDifferential(T("{0} 不是差异表达的方法；可选：{1}。", LABELS[method],
                                    "、".join(LABELS[m] for m in DE_METHODS)))
        plan["method"] = method
        changed.append("method")
    columns = plan.get("columns") or []
    if not first:
        def column_after(words):
            m = re.search(rf"(?:{words})\s*(?:用|是|改成|改为|为|=|:|：)?\s*(?:obs\.)?(.+)$", lower)
            if not m:
                return None
            rest = m.group(1).strip()
            return next((c for c in sorted(columns, key=len, reverse=True) if rest.startswith(normalized(c))), None)

        for key, words in (("sample_key", r"样本列|重复列|sample\s+column|replicates?\s+(?:column|is)"),
                           ("celltype_key", r"细胞类型列|类型列|cell\s*type\s+column")):
            name = column_after(words)
            if name and name != plan.get(key):
                plan[key] = name
                changed.append(key)
        if re.search(r"不分细胞类型|全部细胞一起|all\s+cells\s+together|ignore\s+cell\s*types?", lower):
            plan["celltype_key"] = None
            changed.append("celltype_key")
        m = re.search(r"(?:参照组|对照组|reference(?:\s+group)?|control(?:\s+group)?)\s*(?:用|是|改成|为|=|:|：)?\s*(\S+)", lower)
        if m:
            reference, test = plan["groups"]
            if reference is None:
                raise NotDifferential(T("现在是和其余细胞比较，没有参照组可换。"))
            if normalized(m.group(1)) == normalized(test):
                plan["groups"] = [test, reference]
                changed.append("groups")
            elif normalized(m.group(1)) != normalized(reference):
                raise NotDifferential(T("参照组只能是 {0} 或 {1}。", reference, test))
        m = re.search(r"(?:表达值|表达矩阵|expression|matrix)\s*(?:用|是|改成|=|:|：|from|use)?\s*((?:layers/)?[\w.\-]+)", lower)
        if m:
            wanted = m.group(1)
            found = next((p for p in plan["matrices"] if p.casefold() in (wanted, f"layers/{wanted}")), None)
            if found is None:
                raise NotDifferential(T("文件里没有 {0}；可选：{1}。", wanted, "、".join(plan["matrices"])))
            if found != plan["expression"]["path"]:
                plan["expression"] = {"path": found, "kind": None, "preprocessed": False}
                changed.append("expression")
    for name, words in PARAM_WORDS.items():
        m = re.search(rf"(?:{words})\s*(?:=|:|：|为|是|改成|<|≥|>=)?\s*([0-9]+(?:\.[0-9]+)?)", lower)
        if not m:
            continue
        low, high, kind = RANGES[name]
        value = kind(float(m.group(1)))
        if not low <= value <= high:
            raise NotDifferential(T("{0} 要在 {1:g}–{2:g} 之间。", name, low, high))
        if plan.get(name) != value:
            plan[name] = value
            changed.append(name)
    plots = [name for name, pattern in PLOT_WORDS.items() if re.search(pattern, lower)]
    if re.search(r"全部图|所有图|都画|(?<![a-z])all\s+(?:the\s+)?plots", lower):
        plan["plots"] = list(PSEUDOBULK_PLOTS if is_pseudobulk(plan) else PLOTS)
        changed.append("plots")
    elif plots:
        if re.search(r"去掉|不要|不画|删掉|(?<![a-z])(?:remove|drop|without|no)(?![a-z])", lower):
            plan["plots"] = [p for p in plan["plots"] if p not in plots]
        elif re.search(r"只要|只画|只看|(?<![a-z])only(?![a-z])", lower) or first:
            plan["plots"] = [p for p in PLOTS if p in plots]
        else:
            plan["plots"] = plan["plots"] + [p for p in plots if p not in plan["plots"]]
        changed.append("plots")
    return changed


def recount(plan, dataset):
    """After a change: samples per group again, the matrix unit, and the checks."""
    from zmap_preprocess import describe_matrix

    columns, _ = obs_columns(dataset)
    reference, test = plan["groups"]
    if plan.get("sample_key") and reference is not None:
        if _nested(columns[plan["sample_key"]], columns[plan["condition_key"]]) is None:
            raise NotDifferential(T("obs.{0} 里有样本同时属于两组，不能当重复列。", plan["sample_key"]))
        plan["samples"] = per_group_samples(columns, plan)
    e = plan.get("expression")
    if e and e.get("kind") is None:
        m = describe_matrix(e["path"], dataset[e["path"]])
        if m["kind"] not in ("counts", "log", "other") or m["negative"]:
            raise NotDifferential(T("{0} 有负数（像 scale 过），不能用来做 Wilcoxon。", e["path"]))
        e["kind"] = {"counts": "counts", "log": "log"}.get(m["kind"], "tpm" if "tpm" in e["path"] else "log")
    check(plan)


def analysis_plan(plan):
    """The plan zmap_analysis.differential_expression reads (Wilcoxon)."""
    reference, test = plan["groups"]
    e = plan["expression"]
    return {"column": plan["condition_key"], "a": [test], "b": [reference] if reference is not None else None,
            "filters": plan["filters"], "markers": False, "matrix_path": e["path"], "matrix_kind": e["kind"],
            "fdr": plan["fdr"], "log2fc": plan["log2fc"], "top_n": plan["top_n"], "plots": plan["plots"],
            "sample_key": plan.get("sample_key")}


def job_spec(plan):
    """The C4 pseudobulk job (zmap_annotate_c4.validate_differential)."""
    return {"method": plan["method"], "condition_key": plan["condition_key"], "groups": plan["groups"],
            "sample_key": plan["sample_key"], "celltype_key": plan.get("celltype_key") or "", "matrix_kind": "counts",
            "min_cells": int(plan["min_cells"]), "only": plan.get("filters") or {}, "top_n": int(plan["top_n"]),
            "heatmap": "heatmap" in plan["plots"]}


# ───────────────────────────── plots (Wilcoxon, here) ─────────────────────────────

def _encode(values, dtype=np.float32):
    from base64 import b64encode

    return b64encode(np.ascontiguousarray(values, dtype=dtype).tobytes()).decode("ascii")


def _gene_matrix(node, kind, rows, genes, n_genes):
    """Normalised values of ``genes`` for ``rows`` (cells × genes, dense)."""
    from zmap_analysis import normalise, read_rows

    indptr, columns, data = read_rows(node, rows, n_genes)
    values = normalise(kind, indptr, data)
    where = np.full(n_genes, -1, dtype=np.int64)
    where[genes] = np.arange(len(genes))
    out = np.zeros((len(rows), len(genes)), dtype=np.float32)
    cell = np.repeat(np.arange(len(rows)), np.diff(indptr))
    hit = where[columns] >= 0
    out[cell[hit], where[columns[hit]]] = values[hit]
    return out


def _top_genes(ctx, n):
    up, down = ctx["up"][:max(n // 2, 1)], ctx["down"][:max(n // 2, 1)]
    genes = np.concatenate([up, down]).astype(np.int64)
    if not len(genes):
        tested, p = ctx["tested"], ctx["result"]["p"]
        genes = tested[np.argsort(p[tested])[:n]]
    return genes


def _sample_rows(mask, limit, seed=0):
    rows = np.flatnonzero(mask)
    if len(rows) > limit:
        rows = np.sort(np.random.default_rng(seed).choice(rows, limit, replace=False))
    return rows


def wilcoxon_charts(ctx, plots):
    """[{label, chart}] in the order asked."""
    from zmap_analysis import unit_text

    a_label, b_label = ctx["labels"]
    names, result, tested = ctx["names"], ctx["result"], ctx["tested"]
    file_name, reading = ctx["file"]["name"], ctx["reading"]
    out = []
    for plot in plots:
        if plot == "volcano":
            chart = ctx["volcano"]
        elif plot == "ma":
            n_a, n_b = result["n_a"], result["n_b"]
            average = np.log1p((result["mean_a"] * n_a + result["mean_b"] * n_b) / (n_a + n_b))   # means are linear
            chart = {"kind": "ma", "title": T("{0} 相对 {1}：MA 图", a_label, b_label), "source": file_name,
                     "scope": T("{0:,} 个基因", len(tested)), "reading": reading, "a": a_label, "b": b_label,
                     "genes": list(names[tested]), "x": _encode(average[tested]),
                     "y": _encode(np.clip(result["log2fc"][tested], -12, 12)), "fdr": _encode(result["fdr"][tested]),
                     "x_label": T("平均表达 log1p(均值)，均值按{0}算", unit_text(ctx["kind"])),
                     "fdr_cutoff": ctx["fdr"], "log2fc_cutoff": ctx["log2fc"]}
        elif plot in ("heatmap", "dotplot", "violin"):
            genes = _top_genes(ctx, ctx["top_n"] if plot != "violin" else VIOLIN_GENES)
            if not len(genes):
                continue
            if plot == "dotplot":
                chart = {"kind": "dotplot", "title": T("{0} 相对 {1}：前 {2} 个基因", a_label, b_label, len(genes)),
                         "source": file_name, "scope": T("{0} 组", 2), "reading": reading,
                         "genes": [str(names[g]) for g in genes], "groups": [a_label, b_label],
                         "pct": [[float(result["pct_a"][g]) for g in genes], [float(result["pct_b"][g]) for g in genes]],
                         "mean": [[float(np.log1p(result["mean_a"][g])) for g in genes],
                                  [float(np.log1p(result["mean_b"][g])) for g in genes]],
                         "value_label": T("log1p(平均)，平均按{0}算", unit_text(ctx["kind"]))}
            else:
                limit = HEATMAP_CELLS if plot == "heatmap" else VIOLIN_CELLS
                parts = [_sample_rows(mask, limit, seed) for seed, mask in enumerate(ctx["masks"])]
                blocks = [_gene_matrix(ctx["node"], ctx["kind"], rows, genes, ctx["n_genes"]) for rows in parts]
                if plot == "heatmap":
                    values = np.vstack(blocks).T                       # genes × cells
                    sd = values.std(axis=1, keepdims=True)
                    z = np.clip((values - values.mean(axis=1, keepdims=True)) / np.where(sd > 0, sd, 1), -3, 3)
                    chart = {"kind": "expression_heatmap",
                             "title": T("{0} 相对 {1}：前 {2} 个基因的表达", a_label, b_label, len(genes)),
                             "source": file_name, "scope": T("每组最多 {0} 个细胞", HEATMAP_CELLS), "reading": reading,
                             "genes": [str(names[g]) for g in genes], "columns": [],
                             "column_groups": [a_label] * len(parts[0]) + [b_label] * len(parts[1]),
                             "z": _encode(z), "value_label": T("z 分数（每个基因在所示细胞中标准化）")}
                else:
                    chart = {"kind": "violins", "title": T("{0} 相对 {1}：最显著的 {2} 个基因", a_label, b_label, len(genes)),
                             "source": file_name, "scope": T("每组最多 {0} 个细胞", VIOLIN_CELLS), "reading": reading,
                             "genes": [str(names[g]) for g in genes], "groups": [a_label, b_label],
                             "values": [[_encode(block[:, j]) for block in blocks] for j in range(len(genes))],
                             "value_label": unit_text(ctx["kind"])}
        else:
            continue
        out.append({"label": plot_label(plot), "chart": chart})
    return out


# ───────────────────────────── plots (pseudobulk, from C4) ─────────────────────────────

def pseudobulk_charts(file_name, plan, rows, summaries):
    """[{label, chart}] for the cell types with the most DE genes, each in the plots asked."""
    from zmap_differential import de_volcano

    reference, test = plan["groups"]
    ranked = sorted(summaries, key=lambda s: -(s["up"] + s["down"]))[:8]
    out = []
    for s in ranked:
        name = s["cell_type"]
        for plot in plan["plots"]:
            if plot == "volcano":
                chart = de_volcano(file_name, plan, rows, name)
                chart.update(fdr_cutoff=plan["fdr"], log2fc_cutoff=plan["log2fc"])
            elif plot == "ma":
                mine = [r for r in rows if r["cell_type"] == name and r["log2fc"] is not None and r.get("a") is not None]
                if not mine:
                    continue
                chart = {"kind": "ma", "title": T("{0}：{1} 相对 {2}（MA 图）", name, test, reference), "source": file_name,
                         "scope": T("{0:,} 个基因", len(mine)), "reading": T("{0} pseudobulk", LABELS[plan["method"]]),
                         "a": test, "b": reference, "genes": [r["gene"] for r in mine],
                         "x": _encode([r["a"] for r in mine]), "y": _encode(np.clip([r["log2fc"] for r in mine], -12, 12)),
                         "fdr": _encode([1.0 if r["fdr"] is None else r["fdr"] for r in mine]),
                         "x_label": T("平均表达（log CPM）") if plan["method"] == "edger" else T("平均计数（log10 baseMean）"),
                         "fdr_cutoff": plan["fdr"], "log2fc_cutoff": plan["log2fc"]}
            elif plot == "heatmap":
                h = s.get("heatmap")
                if not h or not h.get("genes"):
                    continue
                values = np.asarray(h["values"], dtype=np.float64)            # genes × samples, log2 CPM
                sd = values.std(axis=1, keepdims=True)
                z = np.clip((values - values.mean(axis=1, keepdims=True)) / np.where(sd > 0, sd, 1), -3, 3)
                chart = {"kind": "expression_heatmap", "title": T("{0}：前 {1} 个基因（pseudobulk）", name, len(h["genes"])),
                         "source": file_name, "scope": T("{0} 个样本", len(h["samples"])),
                         "reading": T("每列是一个样本，log2 CPM 按基因标准化"), "genes": h["genes"],
                         "columns": h["samples"], "column_groups": h["conditions"], "z": _encode(z),
                         "value_label": T("z 分数（log2 CPM）")}
            else:
                continue
            out.append({"label": f"{name} · {plot_label(plot)}", "chart": chart})
    return out


__all__ = ["plan_de", "question", "update", "recount", "check", "analysis_plan", "job_spec", "wilcoxon_charts",
           "pseudobulk_charts", "METHOD_WORDS"]
