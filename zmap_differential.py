"""Differential expression between conditions with replicates (pseudobulk: PyDESeq2, edgeR) and differential
abundance of cell types or neighbourhoods (propeller, Milo, scCODA).

* propeller runs here (it only needs the cell counts per sample and cell type);
* PyDESeq2, edgeR, Milo and scCODA run on C4 (zmap_annotate_c4.compute_differential).

The plan names the condition column and its two groups (reference first), the sample column (the replicates),
the cell-type column and the method's settings; nothing runs before the user confirms it. The cell-level Wilcoxon
test of zmap_analysis stays for quick comparisons; with replicates it suggests the pseudobulk methods.
"""

import math
import re

import numpy as np

from zmap_i18n import T
from zmap_lexicon import normalized

DE_WORDS = re.compile(r"pseudo-?bulk|伪批量|(?<![a-z])(?:py)?deseq2?(?![a-z])|(?<![a-z])edger(?![a-z])")
DA_WORDS = re.compile(
    r"差异丰度|丰度(?:分析|变化|差异)|比例(?:变化|差异|有没有变|有变化|的变化|变了|有没有差别|不一样)|组成(?:变化|差异|有没有变)|"
    r"哪些细胞(?:类型)?(?:变多|变少|多了|少了)|细胞(?:类型)?(?:变多|变少)|"
    r"(?<![a-z])(?:differential(?:ly)?\s+abundan\w*|(?:cell[- ]?type\s+)?composition(?:al)?\s+(?:change|analysis|difference)s?|"
    r"(?:proportions?|abundance)\s+(?:change|differ)\w*|chang\w*\s+in\s+(?:cell[- ]?type\s+)?(?:proportions?|abundance|composition)|"
    r"milo|sccoda|propeller)(?![a-z])")
METHOD_WORDS = (("pydeseq2", r"(?<![a-z])(?:py)?deseq2?(?![a-z])"), ("edger", r"(?<![a-z])edger(?![a-z])"),
                ("milo", r"(?<![a-z])milo(?![a-z])"), ("sccoda", r"(?<![a-z])sccoda(?![a-z])"),
                ("propeller", r"(?<![a-z])propeller(?![a-z])"), ("wilcoxon", r"(?<![a-z])wilcoxon(?![a-z])"))
LABELS = {"pydeseq2": "PyDESeq2", "edger": "edgeR", "milo": "Milo", "sccoda": "scCODA", "propeller": "propeller",
          "wilcoxon": "Wilcoxon"}
DE_METHODS, DA_METHODS = ("pydeseq2", "edger"), ("propeller", "milo", "sccoda")
ON_C4 = ("pydeseq2", "edger", "milo", "sccoda")

SAMPLE_NAMES = re.compile(r"sample|replicate|donor|embryo|individual|orig\.?ident|library|mouse|fish|animal|patient|"
                          r"样本|重复|胚胎|个体", re.I)
CONDITION_NAMES = re.compile(r"condition|treatment|group|genotype|perturbation|disease|status|stimul|treat|"
                             r"处理|条件|分组|基因型", re.I)
CELLTYPE_NAMES = re.compile(r"cell.?type|celltype|annot|tissue|lineage|label|cluster|leiden|louvain|细胞类型|注释|组织", re.I)
CONTROL = re.compile(r"^(?:wt|wildtype|wild.type|control|ctrl|ctl|untreated|vehicle|dmso|mock|sham|baseline|"
                     r"normal|healthy|naive|对照|野生型)$|ctrl|control", re.I)
DEFAULTS = {"min_cells": 10, "k": 30, "prop": 0.1, "num_samples": 10000, "fdr": 0.2}
RANGES = {"min_cells": (1, 1000, int), "k": (5, 200, int), "prop": (0.01, 0.5, float),
          "num_samples": (1000, 100000, int), "fdr": (0.01, 0.5, float)}
PARAM_WORDS = {"min_cells": r"min[_\s-]?cells|最少细胞数?", "k": r"(?<![a-z])k(?![a-z])|knn|近邻数", "prop": r"prop|比例参数",
               "num_samples": r"num[_\s-]?samples|采样数|mcmc", "fdr": r"(?<![a-z])fdr(?![a-z])"}


class NotDifferential(ValueError):
    pass


EXPLAIN = re.compile(
    r"区别|差别|哪个好|哪种好|哪个更|选哪个|怎么选|优缺点|是什么|什么意思|原理|解释一下|介绍一下|为什么要|适合|该用哪|应该用哪|"
    r"(?<![a-z])(?:difference|which\s+(?:one|method|is\s+better)|pros\s+and\s+cons|what(?:'s|\s+is|\s+are|\s+does)|"
    r"explain|how\s+does|tell\s+me\s+about|why\s+(?:use|should)|which\s+should|better|best)(?![a-z])")


def explains(text):
    """「Milo 和 scCODA 有什么区别」「pseudobulk 是什么」: a question about the methods, not a request to run one."""
    lower = normalized(text)
    return bool(EXPLAIN.search(lower) and (named_method(text) or wants_de(text) or wants_da(text)))


def methods_comparison(text):
    """The local answer to explains(): the methods of the kind the question is about."""
    method = named_method(text)
    abundance = wants_da(text) or method in DA_METHODS
    if abundance:
        lines = [T("差异丰度（细胞类型比例的变化）的三种方法："),
                 T("· propeller：每个样本里各细胞类型的比例，做反正弦平方根变换，再用 limma 的经验贝叶斯 t 检验比较两组；快，在本机算，结果是每个细胞类型一个 FDR。"),
                 T("· Milo：不依赖细胞类型的划分，在 kNN 图上取许多有重叠的邻域，按样本数每个邻域的细胞，用负二项模型检验；能发现一个类型内部某个状态的变化（空间 FDR）。在 C4 上算。"),
                 T("· scCODA：贝叶斯组成模型，同时考虑所有类型的比例之和为 1（一个变多别的就显得变少），需要一个假定不变的参照类型；结果是“可信变化”。在 C4 上算，要几分钟。"),
                 T("怎么选："),
                 T("· 先用 propeller 快速看；"),
                 T("· 担心比例此消彼长造成假阳性，用 scCODA 确认；"),
                 T("· 怀疑变化只在某种细胞的一部分（某个状态、某段轨迹），用 Milo。"),
                 T("三种方法都需要生物学重复（每组至少 2 个样本），说「RA 和 WT 的细胞比例有没有变化」开始。")]
    else:
        lines = [T("差异表达的几种做法："),
                 T("· Wilcoxon（本机）：把每个细胞当独立样本的秩和检验，快，适合找 marker；比较处理条件时同一样本的细胞相关，p 值会偏小。"),
                 T("· pseudobulk：把每个样本×细胞类型的原始计数加起来，当成 bulk RNA-seq 比较，重复单位是样本，假阳性少得多。有生物学重复时比较条件应优先用它。"),
                 T("· PyDESeq2：DESeq2 的 Python 实现，负二项模型 + Wald 检验，离散度向趋势收缩。"),
                 T("· edgeR：负二项模型 + 拟似然 F 检验（QL），样本少时对离散度更保守，通常给出的差异基因更少、更稳。"),
                 T("两者在 C4 上算，结果一般高度一致；都显著的基因更可靠。说「用 DESeq2 做 RA 和 WT 的差异表达」开始。")]
    return "\n".join(lines)


def wants_de(text):
    """A pseudobulk differential expression request (the plain 「差异表达」 stays with the quick Wilcoxon test)."""
    return bool(DE_WORDS.search(normalized(text)))


def wants_da(text):
    return bool(DA_WORDS.search(normalized(text)))


def named_method(text):
    lower = normalized(text)
    found = [name for name, pattern in METHOD_WORDS if re.search(pattern, lower)]
    return found[0] if len(found) == 1 else None


# ───────────────────────────── reading the file ─────────────────────────────
def obs_columns(dataset):
    """{name: values (object array, None for missing)} for the categorical-like obs columns (2–500 values)."""
    from zmap_analysis import _cell_labels
    from zmap_h5ad import child, frame_info

    obs = child(dataset, "obs")
    n, _, names = frame_info(obs)
    out = {}
    for name in names:
        node = obs.get(name)
        if node is None:
            continue
        categorical = hasattr(node, "keys") and "categories" in node
        if not categorical and getattr(node, "dtype", None) is not None and node.dtype.kind in "fiu":
            continue                                       # numbers (scores, counts) are not groups
        values = _cell_labels(obs, n, name)
        distinct = {v for v in values if v is not None}
        if 2 <= len(distinct) <= 500:
            out[name] = values
    return out, n


def _nested(samples, conditions):
    """{sample: condition} when every sample belongs to one condition, else None."""
    owner = {}
    for s, c in zip(samples, conditions):
        if s is None or c is None:
            continue
        if owner.setdefault(s, c) != c:
            return None
    return owner


def choose_columns(columns, text, kind):
    """(condition, groups [reference, test], sample, cell type) from the question and the file."""
    lower = normalized(text)

    def mentioned(name):
        return bool(re.search(r"(?<![\w.])" + re.escape(normalized(name)) + r"(?![\w])", lower))

    named = sorted((name for name in columns if mentioned(name)), key=len, reverse=True)
    # labels written in the question, per column, in the order they appear
    labels = {}
    for name, values in columns.items():
        distinct = {v for v in values if v is not None}
        if len(distinct) > 60:
            continue
        hits = sorted(((m.start(), v) for v in distinct
                       for m in [re.search(r"(?<![\w])" + re.escape(normalized(str(v))) + r"(?![\w])", lower)] if m))
        if hits:
            labels[name] = [v for _, v in hits]
    condition = next((c for c in labels if len(labels[c]) >= 2), None) or \
        next((c for c in named if CONDITION_NAMES.search(c)), None) or next(iter(labels), None)
    candidates = [c for c in columns if CONDITION_NAMES.search(c) and 2 <= len({v for v in columns[c] if v}) <= 6]
    if condition is None and candidates:
        condition = candidates[0]
    if condition is None:
        raise NotDifferential(T("没有找到处理条件列（比如 condition、treatment）。请说「按 <列名> 比较」，或写出要比较的两组，例如「RA 和 WT」。"))
    levels = sorted({v for v in columns[condition] if v is not None}, key=str)
    said = labels.get(condition, [])
    if len(said) >= 2:
        test, reference = said[0], said[1]                 # 「RA 和 WT」/「RA vs WT」: RA against WT
    elif len(said) == 1:
        test = said[0]
        others = [v for v in levels if v != test]
        reference = next((v for v in others if CONTROL.search(str(v))), others[0] if len(others) == 1 else None)
        if reference is None:
            raise NotDifferential(T("obs.{0} 有 {1} 组，请说和哪一组比较，例如「{2} 和 {3}」。", condition, len(levels), test,
                                    others[0]))
    elif len(levels) == 2:
        reference = next((v for v in levels if CONTROL.search(str(v))), levels[0])
        test = next(v for v in levels if v != reference)
    else:
        raise NotDifferential(T("obs.{0} 有 {1} 组（{2}），请说比较哪两组，例如「{3} 和 {4}」。", condition, len(levels),
                                "、".join(map(str, levels[:8])), levels[0], levels[1]))
    sample = replicate_column(columns, condition, (reference, test), named)
    celltype = celltype_column(columns, condition, sample, named)
    return condition, [str(reference), str(test)], sample, celltype


def replicate_column(columns, condition, groups, named=()):
    """The replicates: a column nested in the condition with at least two values per compared group."""
    if condition not in columns or any(g is None for g in groups):
        return None

    def score(name):
        if name == condition or not (name in named or SAMPLE_NAMES.search(name)):
            return None                      # clusters nested in a cell type are not replicates
        owner = _nested(columns[name], columns[condition])
        if owner is None:
            return None
        per = {g: sum(1 for c in owner.values() if str(c) == str(g)) for g in groups}
        if min(per.values()) < 2:
            return None
        return (0 if name in named else 1, 0 if SAMPLE_NAMES.search(name) else 1, len(owner))

    scored = sorted((value, name) for name in columns if (value := score(name)) is not None)
    return scored[0][1] if scored else None


def celltype_column(columns, condition, sample, named=()):
    """The cell types: a label column that is neither the condition nor the replicates."""
    def score(name):
        if name in (condition, sample):
            return None
        n = len({v for v in columns[name] if v is not None})
        if not 2 <= n <= 200 or (condition in columns and _nested(columns[name], columns[condition]) is not None
                                 and n <= 12):
            return None
        if not CELLTYPE_NAMES.search(name) and name not in named:
            return None
        rank = 0 if name in named else 1 if re.search(r"cell.?type|annot|label", name, re.I) else \
            2 if re.search(r"tissue|lineage", name, re.I) else 3
        return (rank, n)

    typed = sorted((value, name) for name in columns if (value := score(name)) is not None)
    return typed[0][1] if typed else None


def per_group_samples(columns, plan):
    if not plan.get("sample_key"):
        return {}
    owner = _nested(columns[plan["sample_key"]], columns[plan["condition_key"]]) or {}
    return {g: sum(1 for c in owner.values() if str(c) == g) for g in plan["groups"]}


def _embedding(dataset):
    keys = list(dataset["obsm"].keys()) if "obsm" in dataset else []
    corrected = [k for k in keys if re.search(r"harmony|scvi|scanorama", k, re.I) and "umap" not in k.casefold()]
    return (corrected or [k for k in keys if k.casefold() == "x_pca"] or [k for k in keys if "pca" in k.casefold()]
            or [None])[0]


def plan_for(path, dataset, text, kind):
    """The plan to confirm (kind: "de" or "da")."""
    from zmap_analysis import choose_matrix
    from zmap_h5ad import child, frame_info

    columns, n_cells = obs_columns(dataset)
    condition, groups, sample, celltype = choose_columns(columns, text, kind)
    method = named_method(text)
    if kind == "de":
        method = method if method in DE_METHODS else "pydeseq2"
    else:
        method = method if method in DA_METHODS else "propeller"
    n_genes = frame_info(child(dataset, "var"))[0]
    try:
        matrix_kind, matrix, _ = choose_matrix(dataset, n_cells, n_genes)
    except Exception:  # noqa: BLE001 — only pseudobulk needs counts; it says so when it is chosen
        matrix_kind, matrix = "", "X"
    layer = matrix.split("/", 1)[1] if matrix.startswith("layers/") else ""
    plan = {"kind": kind, "method": method, "condition_key": condition, "groups": groups, "sample_key": sample,
            "celltype_key": celltype, "embedding": _embedding(dataset), "matrix_kind": matrix_kind,
            "matrix": matrix, "count_layer": layer, "n_cells": n_cells, **DEFAULTS}
    plan["samples"] = per_group_samples(columns, plan)
    plan["columns"] = sorted(columns)
    check(plan)
    return plan


def check(plan):
    if not plan.get("sample_key"):
        raise NotDifferential(T("没有找到样本（重复）列：{0} 和 {1} 各需要至少 2 个样本，每个样本只属于一组。请说「样本列 <列名>」。"
                                "没有生物学重复时，可以用细胞层面的 Wilcoxon 检验：说「{1} 和 {0} 的差异表达」。",
                                plan["groups"][0], plan["groups"][1]))
    if plan["method"] in ("pydeseq2", "edger") and plan.get("matrix_kind") != "counts":
        raise NotDifferential(T("pseudobulk 需要原始计数（整数），这份文件里没有找到计数矩阵。可以改用细胞层面的 Wilcoxon 检验。"))
    if plan["kind"] == "da" and not plan.get("celltype_key"):
        raise NotDifferential(T("差异丰度要按细胞类型（或聚类）比较比例，没有找到细胞类型列。请说「细胞类型列 <列名>」。"))
    if plan["method"] == "milo" and not plan.get("embedding"):
        raise NotDifferential(T("Milo 需要一个嵌入（X_pca 或校正后的嵌入）来建近邻图，这份文件里没有。请先说「计算 PCA」。"))


# ───────────────────────────── the confirmation ─────────────────────────────
def question(plan):
    reference, test = plan["groups"]
    method = plan["method"]
    where = T("在本机算") if method == "propeller" else T("在 C4 上算")
    others = [m for m in (DE_METHODS if plan["kind"] == "de" else DA_METHODS) if m != method]
    what = T("差异表达") if plan["kind"] == "de" else T("差异丰度")
    lines = [T("用 {0} 做{1}（{2}），计算前请确认（也可以换：{3}）：", LABELS[method], what, where,
               "、".join(T("「用 {0}」", LABELS[m]) for m in others)),
             T("· 比较：obs.{0} 里 {1} 相对 {2}（{2} 是参照组）", plan["condition_key"], test, reference),
             T("· 重复：obs.{0}（{1} 组 {2} 个样本，{3} 组 {4} 个样本）", plan["sample_key"], reference,
               plan["samples"].get(reference, "?"), test, plan["samples"].get(test, "?"))]
    if plan.get("celltype_key"):
        lines.append(T("· 细胞类型：obs.{0}（每种细胞类型分别比较）", plan["celltype_key"]) if plan["kind"] == "de" else
                     T("· 细胞类型：obs.{0}", plan["celltype_key"]))
    else:
        lines.append(T("· 细胞类型：不分，全部细胞一起"))
    if method in ("pydeseq2", "edger"):
        lines.append(T("· pseudobulk：把每个样本×细胞类型的原始计数（{0}）加起来；少于 {1} 个细胞的样本不计；两组都至少 2 个样本的细胞类型才检验",
                       plan["matrix"], plan["min_cells"]))
        lines.append(T("· 检验：PyDESeq2（DESeq2 的 Wald 检验，BH 校正）") if method == "pydeseq2" else
                     T("· 检验：edgeR（filterByExpr 过滤、TMM 标准化、拟似然 F 检验，BH 校正）"))
    elif method == "propeller":
        lines.append(T("· 方法：每个样本里各细胞类型的比例，做反正弦平方根变换后，用 limma 式的经验贝叶斯 t 检验比较两组（BH 校正）"))
    elif method == "milo":
        lines.append(T("· 方法：在 {0} 上建 k={1} 的近邻图，随机取 {2:g} 的细胞作邻域中心，按样本数邻域里的细胞，检验 {3} 相对 {4} 的变化（空间 FDR）",
                       plan["embedding"], plan["k"], plan["prop"], test, reference))
    else:
        lines.append(T("· 方法：贝叶斯组成模型（各类型比例之和为 1），自动选参照细胞类型，MCMC 采样 {0} 次，FDR {1:g}",
                       plan["num_samples"], plan["fdr"]))
    example = {"pydeseq2": "min_cells 20", "edger": "min_cells 20", "propeller": T("细胞类型列 {0}", "leiden"),
               "milo": "k 50", "sccoda": "fdr 0.1"}[method]
    from zmap_pitfalls import block, da_plan, de_plan

    warnings = block(de_plan(plan) if plan["kind"] == "de" else da_plan(plan))
    if warnings:
        lines.append(warnings)
    lines.append(T("回复「确认」开始；要改就直接写，例如「参照组 {0}」「样本列 {1}」「{2}」；回复「取消」放弃。", test,
                   plan["sample_key"], example))
    return "\n".join(lines)


def update(plan, text):
    """Changes written in reply to the question; returns the names changed (or raises NotDifferential)."""
    lower = normalized(text)
    changed = []
    method = named_method(text)
    if method and method != plan["method"]:
        allowed = DE_METHODS + ("wilcoxon",) if plan["kind"] == "de" else DA_METHODS
        if method not in allowed:
            raise NotDifferential(T("{0} 不是{1}的方法；可选：{2}。", LABELS[method],
                                    T("差异表达") if plan["kind"] == "de" else T("差异丰度"),
                                    "、".join(LABELS[m] for m in allowed)))
        plan["method"] = method
        changed.append("method")
    columns = plan.get("columns") or []

    def column_after(words):
        m = re.search(rf"(?:{words})\s*(?:用|是|改成|改为|为|=|:|：)?\s*(?:obs\.)?(.+)$", lower)
        if not m:
            return None
        rest = m.group(1).strip()
        return next((c for c in sorted(columns, key=len, reverse=True) if rest.startswith(normalized(c))), None)

    for key, words in (("sample_key", r"样本列|重复列|sample\s+column|samples?\s+(?:is|are|=)|replicates?\s+(?:column|is)"),
                       ("celltype_key", r"细胞类型列|类型列|cell\s*type\s+column|cell\s*types?\s+(?:is|are|=)|按"),
                       ("condition_key", r"条件列|处理列|condition\s+column|比较列")):
        name = column_after(words)
        if name and name != plan.get(key):
            plan[key] = name
            changed.append(key)
    if re.search(r"不分细胞类型|全部细胞一起|all\s+cells\s+together|ignore\s+cell\s*types?", lower) and plan["kind"] == "de":
        plan["celltype_key"] = None
        changed.append("celltype_key")
    m = re.search(r"(?:参照组|对照组|reference(?:\s+group)?|control(?:\s+group)?)\s*(?:用|是|改成|为|=|:|：)?\s*(\S+)", lower)
    if m:
        value = m.group(1)
        if normalized(value) == normalized(plan["groups"][1]):
            plan["groups"] = plan["groups"][::-1]
            changed.append("groups")
        elif normalized(value) != normalized(plan["groups"][0]):
            raise NotDifferential(T("参照组只能是 {0} 或 {1}。", *plan["groups"]))
    for name, words in PARAM_WORDS.items():
        m = re.search(rf"(?:{words})\s*(?:=|:|：|为|是|改成)?\s*([0-9]+(?:\.[0-9]+)?)", lower)
        if not m:
            continue
        low, high, kind = RANGES[name]
        value = kind(float(m.group(1)))
        if not low <= value <= high:
            raise NotDifferential(T("{0} 要在 {1:g}–{2:g} 之间。", name, low, high))
        plan[name] = value
        changed.append(name)
    return changed


def recount(plan, dataset):
    """After a column changed: the samples per group again, and the checks."""
    columns, _ = obs_columns(dataset)
    if plan.get("sample_key") and plan["sample_key"] in columns and plan["condition_key"] in columns:
        if _nested(columns[plan["sample_key"]], columns[plan["condition_key"]]) is None:
            raise NotDifferential(T("obs.{0} 里有样本同时属于两组，不能当重复列。", plan["sample_key"]))
    plan["samples"] = per_group_samples(columns, plan)
    if min(plan["samples"].values() or [0]) < 2:
        raise NotDifferential(T("两组都需要至少 2 个样本（现在：{0}）。", "、".join(f"{g} {n}" for g, n in plan["samples"].items())))
    check(plan)


def job_spec(plan):
    keys = ("method", "condition_key", "groups", "sample_key", "celltype_key", "matrix_kind")
    spec = {key: plan[key] for key in keys}
    spec["celltype_key"] = spec["celltype_key"] or ""
    spec.update({"min_cells": plan["min_cells"]} if plan["method"] in DE_METHODS else {})
    spec.update({"embedding": plan["embedding"], "k": plan["k"], "prop": plan["prop"]} if plan["method"] == "milo" else {})
    spec.update({"num_samples": plan["num_samples"], "fdr": plan["fdr"]} if plan["method"] == "sccoda" else {})
    return spec


# ───────────────────────────── propeller (here) ─────────────────────────────
# Special functions without scipy: the local Python may have a scipy whose compiled parts do not load (a missing
# LAPACK on macOS), and propeller runs here. Accurate to ~1e-11, checked against scipy and R limma in the tests.
def _digamma(x):
    x = np.asarray(x, dtype=float).copy()
    result = np.zeros_like(x)
    while np.any(x < 6):
        small = x < 6
        result[small] -= 1 / x[small]
        x[small] += 1
    inv = 1 / x
    inv2 = inv * inv
    return result + np.log(x) - 0.5 * inv - inv2 * (1 / 12 - inv2 * (1 / 120 - inv2 * (1 / 252 - inv2 * (1 / 240 - inv2 / 132))))


def _polygamma(n, x):
    """Trigamma (n=1) and tetragamma (n=2)."""
    x = np.asarray(x, dtype=float).copy()
    result = np.zeros_like(x)
    while np.any(x < 10):
        small = x < 10
        result[small] += (1 / x[small] ** 2) if n == 1 else (-2 / x[small] ** 3)
        x[small] += 1
    inv = 1 / x
    if n == 1:
        series = inv + inv ** 2 / 2 + inv ** 3 / 6 - inv ** 5 / 30 + inv ** 7 / 42 - inv ** 9 / 30 + 5 * inv ** 11 / 66
    else:
        series = -inv ** 2 - inv ** 3 - inv ** 4 / 2 + inv ** 6 / 6 - inv ** 8 / 6 + 3 * inv ** 10 / 10 - 5 * inv ** 12 / 6
    return result + series


def _betacf(a, b, x):
    """Continued fraction of the regularised incomplete beta function (Numerical Recipes)."""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 1000):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > tiny else tiny)
        c = 1 + aa / c if abs(1 + aa / c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > tiny else tiny)
        c = 1 + aa / c if abs(1 + aa / c) > tiny else tiny
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return h


def _betainc(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1) / (a + b + 2):
        return front * _betacf(a, b, x) / a
    return 1 - front * _betacf(b, a, 1 - x) / b


def _t_two_sided(t, df):
    """Two-sided p-values of a t statistic (normal when df is infinite)."""
    out = []
    for value in np.atleast_1d(np.asarray(t, dtype=float)):
        if not math.isfinite(value):
            out.append(0.0 if math.isinf(value) else float("nan"))
        elif math.isinf(df):
            out.append(math.erfc(abs(value) / math.sqrt(2)))
        else:
            out.append(_betainc(df / 2, 0.5, df / (df + value * value)))
    return np.asarray(out)


def _trigamma_inverse(x):
    """limma's trigammaInverse: y with trigamma(y) = x (Newton iteration)."""
    polygamma = _polygamma
    x = np.asarray(x, dtype=float)
    y = np.where(x > 1e7, 1 / np.sqrt(np.maximum(x, 1e-300)), np.where(x < 1e-6, 1 / np.maximum(x, 1e-300), 0.5 + 1 / x))
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.all(np.abs(-dif / y) < 1e-8):
            break
    return y


def squeeze_var(var, df):
    """limma's squeezeVar (fitFDist, not robust): prior df d0 and variance s0², and the posterior variances."""
    digamma, polygamma = _digamma, _polygamma

    var = np.maximum(np.asarray(var, dtype=float), 1e-12)
    z = np.log(var)
    e = z - digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / max(len(e) - 1, 1) - float(np.mean(polygamma(1, df / 2)))
    if evar > 0:
        d0 = 2 * float(_trigamma_inverse(evar))
        s0 = math.exp(emean + float(digamma(d0 / 2)) - math.log(d0 / 2))
        post = (d0 * s0 + df * var) / (d0 + df)
    else:
        d0, s0 = math.inf, float(var.mean())          # limma ≥ 3.58: the plain mean when the prior df is infinite
        post = np.full_like(var, s0)
    return d0, s0, post


def propeller(types, samples, groups_of_sample, reference, test):
    """speckle's propeller for two groups: per-sample cell-type proportions, arcsine square root, a two-group linear
    model per cell type, empirical-Bayes moderated t (limma eBayes, not robust), BH-adjusted."""
    from zmap_analysis import benjamini_hochberg

    names = sorted({c for c in types if c is not None}, key=str)
    keep_samples = sorted({s for s, g in groups_of_sample.items() if g in (reference, test)}, key=str)
    counts = np.zeros((len(keep_samples), len(names)))
    index = {s: i for i, s in enumerate(keep_samples)}
    column = {c: j for j, c in enumerate(names)}
    for c, s in zip(types, samples):
        if c is not None and s in index:
            counts[index[s], column[c]] += 1
    totals = counts.sum(axis=1, keepdims=True)
    props = counts / np.maximum(totals, 1)
    transformed = np.arcsin(np.sqrt(props))
    in_test = np.array([groups_of_sample[s] == test for s in keep_samples])
    a, b = transformed[~in_test], transformed[in_test]
    n_a, n_b = len(a), len(b)
    diff = b.mean(axis=0) - a.mean(axis=0)
    df = n_a + n_b - 2
    var = (((a - a.mean(axis=0)) ** 2).sum(axis=0) + ((b - b.mean(axis=0)) ** 2).sum(axis=0)) / df
    d0, _, post = squeeze_var(var, np.full(len(names), float(df)))
    t_stat = diff / np.sqrt(post * (1 / n_a + 1 / n_b))
    total_df = min(df + d0, df * len(names))          # limma: df.total capped at the pooled residual df
    p = _t_two_sided(t_stat, float(total_df))
    fdr = benjamini_hochberg(p)
    mean_a, mean_b = props[~in_test].mean(axis=0), props[in_test].mean(axis=0)
    rows = []
    for j, name in enumerate(names):
        ratio = mean_b[j] / mean_a[j] if mean_a[j] > 0 else math.inf
        rows.append({"cell_type": str(name), "baseline": float(props[:, j].mean()), "prop_reference": float(mean_a[j]),
                     "prop_test": float(mean_b[j]), "ratio": ratio, "t": float(t_stat[j]), "p": float(p[j]),
                     "fdr": float(fdr[j])})
    return sorted(rows, key=lambda r: r["p"]), {"samples": {reference: n_a, test: n_b}, "prior_df": d0}


def run_propeller(dataset, plan):
    columns, _ = obs_columns(dataset)
    owner = _nested(columns[plan["sample_key"]], columns[plan["condition_key"]])
    owner = {s: str(g) for s, g in owner.items()}
    reference, test = plan["groups"]
    rows, info = propeller(columns[plan["celltype_key"]], columns[plan["sample_key"]], owner, reference, test)
    return rows, info


# ───────────────────────────── results ─────────────────────────────
def _fmt_p(value):
    return "—" if value is None or (isinstance(value, float) and math.isnan(value)) else f"{value:.2g}"


def abundance_chart(file_name, plan, rows, mode, reading):
    reference, test = plan["groups"]
    return {"kind": "abundance", "mode": mode, "title": T("{0} 相对 {1} 的细胞比例变化", test, reference),
            "source": file_name, "scope": T("{0} 种细胞类型", len({r["cell_type"] for r in rows})), "reading": reading,
            "a": test, "b": reference, "rows": rows}


def propeller_reply(file_name, plan, rows, info):
    reference, test = plan["groups"]
    significant = [r for r in rows if r["fdr"] < 0.05]
    lines = [T("读法：按 obs.{0} 数每个样本（obs.{1}）里各细胞类型的比例，{2} 组 {3} 个样本、{4} 组 {5} 个样本，用 propeller 比较 {2} 相对 {4}。",
               plan["celltype_key"], plan["sample_key"], test, info["samples"][test], reference, info["samples"][reference]),
             T("FDR < 0.05 的细胞类型：{0} 种。", len(significant))]
    for r in rows[:8]:
        change = T("升高") if r["ratio"] > 1 else T("降低")
        lines.append(T("· {0}：{1:.1%} → {2:.1%}（{3}，比例比 {4:.2f}，FDR {5}）", r["cell_type"], r["prop_reference"],
                       r["prop_test"], change, r["ratio"] if math.isfinite(r["ratio"]) else float("inf"), _fmt_p(r["fdr"])))
    lines.append(T("每组样本少时检验力有限；比例是相对的，一种类型变多会让其他类型的比例看起来变少。可以再用 scCODA（考虑比例之和为 1）或 Milo（不依赖聚类）确认。"))
    chart_rows = [{"cell_type": r["cell_type"], "log2fc": math.log2(r["ratio"]) if 0 < r["ratio"] < math.inf else None,
                   "fdr": r["fdr"], "reference": r["prop_reference"], "test": r["prop_test"]} for r in rows]
    return "\n".join(lines), abundance_chart(file_name, plan, chart_rows, "bars", T("横轴：log2 比例比；深色为 FDR < 0.05"))


def c4_reply(file_name, plan, data):
    """The message and chart for a finished C4 job."""
    method = data.get("method") or plan["method"]
    reference, test = plan["groups"]
    if method in DE_METHODS:
        summaries = data.get("summaries") or []
        lines = [T("读法：{0} pseudobulk，按 obs.{1} 分细胞类型、obs.{2} 作重复，比较 {3} 相对 {4}（{5}）。", LABELS[method],
                   plan.get("celltype_key") or T("（不分）"), plan["sample_key"], test, reference,
                   f"pydeseq2 {data.get('pydeseq2')}" if method == "pydeseq2" else f"edgeR {data.get('edger', '?')}")]
        ranked = sorted(summaries, key=lambda s: -(s["up"] + s["down"]))
        lines.append(T("FDR < 0.05 的基因数（{0} 中升高 / 降低）：", test))
        for s in ranked[:12]:
            top = "、".join(f"{g['gene']}（{g['log2fc']:+.1f}）" for g in s["top"][:5])
            lines.append(T("· {0}：{1} / {2}（{3} 个细胞，检验 {4:,} 个基因）", s["cell_type"], s["up"], s["down"], s["n_cells"],
                           s["tested"]) + (T("；最显著：{0}", top) if top else ""))
        skipped = data.get("skipped") or {}
        if skipped:
            lines.append(T("没有检验的细胞类型（两组不都有 2 个以上合格样本，或模型出错）：{0}", "、".join(list(skipped)[:12])))
        from zmap_pitfalls import block, pseudobulk_result

        warnings = block(pseudobulk_result(plan, summaries))
        if warnings:
            lines.append(warnings)
        return "\n".join(lines), None
    if method == "milo":
        rows = data.get("nhoods") or []
        sig = [r for r in rows if (r.get("spatial_fdr") is not None and r["spatial_fdr"] < 0.1)]
        by_type = {}
        for r in rows:
            entry = by_type.setdefault(r["cell_type"], {"n": 0, "up": 0, "down": 0})
            entry["n"] += 1
            if r in sig:
                entry["up" if (r.get("log2fc") or 0) > 0 else "down"] += 1
        lines = [T("读法：Milo（pertpy {0}）在 {1} 上建了 {2} 个邻域，按 obs.{3} 计数，检验 {4} 相对 {5}；空间 FDR < 0.1 的邻域 {6} 个。",
                   data.get("pertpy", "?"), plan["embedding"], len(rows), plan["sample_key"], test, reference, len(sig))]
        for name, e in sorted(by_type.items(), key=lambda kv: -(kv[1]["up"] + kv[1]["down"]))[:10]:
            lines.append(T("· {0}：{1} 个邻域，{2} 个变多、{3} 个变少", name, e["n"], e["up"], e["down"]))
        if sig:
            lines.append(T("一个细胞类型里只有部分邻域变化，说明变化集中在这类细胞的某个状态里，可以在 UMAP 上看这些邻域的位置。"))
        else:
            lines.append(T("样本数少时检验力有限；没有显著结果不等于没有变化。"))
        return "\n".join(lines), abundance_chart(file_name, plan, rows, "nhoods", T("每个点是一个邻域；纵轴按细胞类型分开，横轴是 log2 倍数变化，深色为空间 FDR < 0.1"))
    rows = data.get("effects") or []
    credible = [r for r in rows if r.get("effect")]
    lines = [T("读法：scCODA（pertpy {0}），参照细胞类型 {1}，比较 {2} 相对 {3}；FDR {4:g} 下有可信变化的细胞类型 {5} 种。",
               data.get("pertpy", "?"), data.get("reference_cell_type") or "?", test, reference, plan["fdr"], len(credible))]
    for r in sorted(rows, key=lambda r: -(r.get("inclusion") or 0))[:10]:
        lines.append(T("· {0}：log2 倍数变化 {1:+.2f}，纳入概率 {2:.2f}", r["cell_type"], r.get("log2fc") or 0, r.get("inclusion") or 0)
                     + (T("（可信）") if r.get("effect") else ""))
    lines.append(T("scCODA 的变化是相对参照细胞类型说的：参照类型选得不同，结论可能不同。"))
    chart_rows = [{"cell_type": r["cell_type"], "log2fc": r.get("log2fc"), "credible": bool(r.get("effect")),
                   "inclusion": r.get("inclusion")} for r in rows]
    return "\n".join(lines), abundance_chart(file_name, plan, chart_rows, "bars", T("横轴：log2 倍数变化；深色为可信变化"))


def de_volcano(file_name, plan, table, cell_type):
    """A volcano for one cell type from the full pseudobulk table (gene, log2fc, fdr, cell_type)."""
    from base64 import b64encode

    from zmap_analysis import SIGNIFICANT_FDR, SIGNIFICANT_LOG2FC

    rows = [r for r in table if r["cell_type"] == cell_type and r["fdr"] is not None and r["log2fc"] is not None]
    encode = lambda values: b64encode(np.ascontiguousarray(values, dtype=np.float32).tobytes()).decode("ascii")
    reference, test = plan["groups"]
    fdr = np.maximum(np.array([r["fdr"] for r in rows], dtype=float), 1e-300)
    return {"kind": "volcano", "title": T("{0}：{1} 相对 {2}（pseudobulk）", cell_type, test, reference), "source": file_name,
            "scope": T("{0:,} 个基因", len(rows)), "reading": T("{0} pseudobulk；点到基因可查看", LABELS[plan["method"]]),
            "a": test, "b": reference, "genes": [r["gene"] for r in rows],
            "log2fc": encode(np.clip([r["log2fc"] for r in rows], -12, 12)), "neglog10_fdr": encode(-np.log10(fdr)),
            "fdr_cutoff": SIGNIFICANT_FDR, "log2fc_cutoff": SIGNIFICANT_LOG2FC}


def read_table(gzip_b64):
    import base64
    import csv
    import gzip
    import io

    text = gzip.decompress(base64.b64decode(gzip_b64)).decode("utf-8")
    rows = []
    for row in csv.DictReader(io.StringIO(text)):
        number = lambda key: (float(row[key]) if row.get(key) not in (None, "", "nan", "NaN") else None)
        base = number("log_cpm") if row.get("log_cpm") not in (None, "") else number("base_mean")
        if base is not None and row.get("log_cpm") in (None, ""):
            base = float(np.log10(base + 1))
        rows.append({"gene": row.get("gene") or row.get("") or "", "cell_type": row.get("cell_type"),
                     "log2fc": number("log2fc"), "p": number("p"), "fdr": number("fdr"), "a": base})
    return rows, text


def replicates_hint(dataset, column, labels):
    """For the cell-level Wilcoxon: a nudge towards pseudobulk when the groups have replicates."""
    try:
        columns, _ = obs_columns(dataset)
    except Exception:  # noqa: BLE001
        return ""
    if column not in columns:
        return ""
    name = replicate_column(columns, column, tuple(labels))
    if not name:
        return ""
    return T("这里每个细胞算一个样本，细胞之间并不独立，p 值偏小。obs.{0} 看起来是生物学重复（每组至少 2 个），更可靠的是 pseudobulk："
             "说「用 DESeq2 做 {1} 和 {2} 的差异表达」或「用 edgeR 做…」。", name, labels[0], labels[1])
    if column not in columns:
        return ""
    for name in columns:
        if name == column:
            continue
        owner = _nested(columns[name], columns[column])
        if owner and all(sum(1 for g in owner.values() if str(g) == str(label)) >= 2 for label in labels):
            return T("这里每个细胞算一个样本，细胞之间并不独立，p 值偏小。obs.{0} 看起来是生物学重复（每组至少 2 个），更可靠的是 pseudobulk："
                     "说「用 DESeq2 做 {1} 和 {2} 的差异表达」或「用 edgeR 做…」。", name, labels[0], labels[1])
    return ""
