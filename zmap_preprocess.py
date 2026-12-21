"""Preprocessing of an upload, the ZMAP way (zmap-tools ``preprocess_adata_query``), confirmed before it runs.

1. the raw count matrix: every matrix in the file is looked at (integers? non-negative? library sizes) and the one
   that holds raw counts is proposed;
2. normalize: each cell's counts scaled to ``target_sum`` (1e6, as ZMAP; 1e4 is scanpy's usual choice);
3. log1p: natural log(1 + x);
4. highly variable genes, unless the file already marks them (``var.highly_variable``);
5. scale: the highly variable genes only, centred and divided by their standard deviation, clipped at ±max_value,
   unless the file already has them scaled (``obsm['X_scaled_hvg']``).

The statistics are computed on C4 (scanpy): per-cell totals, the HVG table and each HVG's mean and sd. The new
file is then written here from those numbers, so the full matrix never has to come back over the network:
    X                          log1p(counts / total × target_sum), CSR float32
    layers[counts]             the raw counts (moved there when they were in X)
    layers['X_before_preprocessing']   the old X, when it was not the counts
    var.highly_variable (+ means, dispersions_norm / variances_norm, scale_mean, scale_std)
    obsm['X_scaled_hvg']       cells × HVG, in var order of the HVGs
    uns['ZMAP_preprocessing']['query']   the settings, keys as zmap-tools writes them plus ours
The original upload is never changed; the new file waits for 「保存」 like other computed files.
"""

import json
import re
import secrets
import shutil
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

DEFAULTS = {"target_sum": 1e6, "log1p": True, "n_top_genes": 2000, "flavor": "seurat", "batch_key": None,
            "max_value": 10.0, "zero_center": True}
FLAVORS = ("seurat", "cell_ranger", "seurat_v3")
PREFERRED = ("layers/counts", "layers/raw_counts", "layers/raw_nolog", "layers/raw", "layers/umi", "X", "raw/X")
SCALED_KEY = "X_scaled_hvg"
ROW_BLOCK = 4096
SAMPLE_ROWS = 400

ACTION = (r"(?:做|进行|帮我|给我|请|要|再|来|重新)\s*(?:一下|个)?\s*(?:标准化|归一化|对数化|对数转换|log\s*1p|log\s*转换|scale|缩放)|"
          r"(?:标准化|归一化|对数化|log\s*1p|scale|缩放)\s*(?:一下|下|和|与|并)")
WORDS = re.compile(
    r"预处理|" + ACTION + r"|"
    r"(?:选|找|计算|算|重选|重新选|筛选?)\s*(?:一下)?\s*(?:出)?\s*(?:高变基因|hvgs?)|"
    r"(?<![a-z])(?:pre-?process\w*|(?:log-?)?normali[sz]e(?![a-z])|normali[sz]ation|log-?transform\w*|"
    r"scale\s+(?:the\s+)?(?:data|genes|expression|counts)|"
    r"(?:select|find|compute|pick)\s+(?:the\s+)?(?:highly\s+variable\s+genes|hvgs?))(?![a-z])", re.I)
STATE_WORDS = re.compile(r"预处理|标准化|归一化|log\s*1p|scale|缩放|(?<![a-z])(?:normali[sz]\w*|log|scaled|preprocess\w*)(?![a-z])",
                         re.I)
STATE_QUESTION = re.compile(
    r"有没有|是否|吗|是不是|做过|已经|了没|"
    r"(?<![a-z])(?:is|are|was|were|has|have|did)\s+(?:the\s+|my\s+|this\s+|it\s+)?(?:data|file|x|matrix|counts?|it)?\s*"
    r"(?:already\s+|been\s+)*(?:normali[sz]ed|log|scaled|preprocessed)", re.I)
REQUEST = re.compile(r"帮我|帮忙|能不能|可不可以|能否|可以.{0,6}吗|能.{0,4}吗|请|麻烦|"
                     r"(?<![a-z])(?:can|could|would|will)\s+you|please(?![a-z])", re.I)
EXPLAIN = re.compile(r"为什么|为啥|是什么|什么意思|原理|区别|怎么选|(?<![a-z])(?:why|what\s+is|what\s+does|difference|explain)(?![a-z])",
                     re.I)


class NotPreprocess(Exception):
    """Not possible as asked; the message says why."""


# ───────────────────────────── what the file holds ─────────────────────────────

def wants_preprocess(text):
    lower = normalized(text)
    return bool(WORDS.search(lower)) and not EXPLAIN.search(lower) and \
        (REQUEST.search(lower) is not None or not STATE_QUESTION.search(lower))


def asks_state(text):
    """「数据有没有标准化过」"is X already log-normalised": a question about the file, answered from inspect()."""
    lower = normalized(text)
    return bool(STATE_WORDS.search(lower) and STATE_QUESTION.search(lower)) and not \
        re.search(r"后的|之后的|(?<![a-z])after(?![a-z])", lower) and not REQUEST.search(lower)


def _matrices(dataset, n_cells, n_genes):
    from zmap_h5ad import child, matrix_shape

    found = []
    node = child(dataset, "X")
    if node is not None:
        found.append(("X", node))
    layers = child(dataset, "layers")
    if layers is not None:
        for name in layers:
            found.append((f"layers/{name}", layers[name]))
    raw = child(dataset, "raw")
    if raw is not None and child(raw, "X") is not None:
        found.append(("raw/X", raw["X"]))
    return [(path, node) for path, node in found if matrix_shape(node) == (n_cells, n_genes)]


def _sample(node):
    """(values of the first rows, their per-row totals)."""
    import h5py

    if isinstance(node, h5py.Dataset):
        rows = np.asarray(node[:min(node.shape[0], SAMPLE_ROWS)], dtype=np.float64)
        return rows.ravel(), rows.sum(axis=1)
    from zmap_h5ad import encoding

    pointers = node["indptr"]
    if "csc" in (encoding(node) or ""):
        stop = int(pointers[min(len(pointers) - 1, 2000)])
        return np.asarray(node["data"][:stop], dtype=np.float64), None
    n = min(len(pointers) - 1, SAMPLE_ROWS)
    edges = np.asarray(pointers[:n + 1], dtype=np.int64)
    values = np.asarray(node["data"][:int(edges[-1])], dtype=np.float64)
    return values, np.add.reduceat(values, edges[:-1]) if len(values) else np.zeros(n)


def describe_matrix(path, node):
    values, totals = _sample(node)
    nonzero = values[values != 0]
    integer = bool(len(nonzero)) and bool(np.all(np.abs(nonzero - np.round(nonzero)) < 1e-3))
    negative = bool((nonzero < 0).any()) if len(nonzero) else False
    top = float(nonzero.max()) if len(nonzero) else 0.0
    kind = "counts" if integer and not negative and top > 1 else \
        "log" if not negative and 0 < top < 50 and not integer else "scaled" if negative else "other"
    return {"path": path, "kind": kind, "integer": integer, "negative": negative, "max": top,
            "median_total": float(np.median(totals)) if totals is not None and len(totals) else None}


def inspect(dataset):
    """What the file holds: its matrices, which one has the raw counts, and what was done to it already."""
    from zmap_h5ad import child, frame_info, frame_values

    n_cells = frame_info(child(dataset, "obs"))[0]
    n_genes = frame_info(child(dataset, "var"))[0]
    matrices = [describe_matrix(path, node) for path, node in _matrices(dataset, n_cells, n_genes)]
    counts = [m for m in matrices if m["kind"] == "counts"]
    rank = {path: i for i, path in enumerate(PREFERRED)}
    counts.sort(key=lambda m: (rank.get(m["path"], len(rank)), m["path"]))
    uns = child(dataset, "uns")
    var = child(dataset, "var")
    obsm = child(dataset, "obsm")
    hvg = None
    if var is not None and "highly_variable" in var:
        try:
            values = np.asarray(frame_values(var, "highly_variable", slice(0, n_genes)))
            hvg = int(np.sum(values.astype(bool)))
        except (TypeError, ValueError, KeyError):
            hvg = None
    x = next((m for m in matrices if m["path"] == "X"), None)
    return {"n_cells": n_cells, "n_genes": n_genes, "matrices": matrices,
            "counts": counts[0]["path"] if counts else None,
            "x_kind": x["kind"] if x else None,
            "zmap_preprocessed": bool(uns is not None and "ZMAP_preprocessing" in uns),
            "log1p": bool(uns is not None and "log1p" in uns),
            "hvg": hvg, "scaled": bool(obsm is not None and SCALED_KEY in obsm),
            "batch_columns": _batch_columns(dataset)}


def _batch_columns(dataset):
    from zmap_differential import obs_columns

    try:
        columns, _ = obs_columns(dataset)
    except Exception:  # noqa: BLE001
        return []
    return sorted(columns)


def state_answer(file_name, state):
    """「数据有没有标准化过」: what the file says, without computing anything."""
    kinds = {"counts": T("原始计数（整数）"), "log": T("像是已经 log 过的值"), "scaled": T("有负数，像是 scale 过"),
             "other": T("非整数、非对数的值（比如 TPM）")}
    lines = [T("{0} 里现在的情况：", file_name)]
    lines.append(T("· X：{0}", kinds.get(state["x_kind"], T("没有 X"))))
    lines.append(T("· 原始计数：{0}", state["counts"]) if state["counts"] else T("· 原始计数：没找到整数的计数矩阵"))
    lines.append(T("· uns['ZMAP_preprocessing']：{0}", T("有（按 ZMAP 的做法预处理过）") if state["zmap_preprocessed"] else T("没有")))
    lines.append(T("· 高变基因：var.highly_variable 有 {0:,} 个", state["hvg"]) if state["hvg"] is not None else T("· 高变基因：还没选"))
    lines.append(T("· scale：obsm['{0}'] 已有", SCALED_KEY) if state["scaled"] else T("· scale：还没做"))
    lines.append(T("要预处理就说「预处理」，会先列出参数给你确认。"))
    return "\n".join(lines)


# ───────────────────────────── the plan ─────────────────────────────

def plan_for(dataset, text=""):
    state = inspect(dataset)
    if not state["counts"]:
        listed = "、".join(f"{m['path']}（{_kind_text(m)}）" for m in state["matrices"]) or T("没有矩阵")
        raise NotPreprocess(T("没有找到原始计数（整数、非负）的矩阵：{0}。按 ZMAP 的做法需要从原始计数开始；"
                              "如果确定某一层是计数，说「counts 用 layers/<名字>」。", listed))
    plan = {"state": state, "counts_source": state["counts"], **DEFAULTS,
            "hvg_mode": "reuse" if state["hvg"] else "compute", "scale": not state["scaled"]}
    if text:
        update(plan, text)
    return plan


def _kind_text(m):
    if m["kind"] == "counts":
        return T("整数、非负，每个细胞总计数中位数 {0:,.0f}", m["median_total"] or 0) if m["median_total"] is not None \
            else T("整数、非负")
    return {"log": T("非整数，最大 {0:.3g}，像已经 log 过"), "scaled": T("有负数（最大 {0:.3g}），像 scale 过"),
            "other": T("非整数，最大 {0:.3g}")}[m["kind"]].format(m["max"])


def _sum_text(value):
    return {1e4: T("10,000（每万，scanpy 常用）"), 1e6: T("1,000,000（每百万，ZMAP / zmap-tools 的做法）")}.get(
        float(value), f"{value:,.0f}")


def question(plan):
    state = plan["state"]
    lines = [T("预处理（在 C4 上算，按 ZMAP 的做法），计算前请确认："), T("原始计数（raw count layer）：")]
    for m in state["matrices"]:
        mark = T(" ← 用这个") if m["path"] == plan["counts_source"] else ""
        lines.append(T("· {0}：{1}", m["path"], _kind_text(m)) + mark)
    lines.append(T("1. normalize：每个细胞的计数缩放到 {0}", _sum_text(plan["target_sum"])))
    lines.append(T("2. log1p：自然对数 log(1+x)") if plan["log1p"] else T("2. log1p：不做"))
    if plan["hvg_mode"] == "reuse":
        lines.append(T("3. 高变基因：用文件里已有的 var.highly_variable（{0:,} 个），不重选", state["hvg"] or 0))
    elif plan["hvg_mode"] == "skip":
        lines.append(T("3. 高变基因：不选"))
    else:
        where = T("原始计数") if plan["flavor"] == "seurat_v3" else T("log 值")
        lines.append(T("3. 高变基因：选 {0:,} 个（scanpy flavor {1}，在{2}上算）", plan["n_top_genes"], plan["flavor"], where)
                     + (T("，按 obs.{0} 分批次选", plan["batch_key"]) if plan["batch_key"] else ""))
    if state["scaled"] and not plan["scale"]:
        lines.append(T("4. scale：文件里已有 obsm['{0}']，跳过", SCALED_KEY))
    elif not plan["scale"]:
        lines.append(T("4. scale：不做"))
    else:
        if plan["max_value"] is None:
            lines.append(T("4. scale：只对高变基因，减均值、除以标准差，不截断") if plan["zero_center"]
                         else T("4. scale：只对高变基因，除以标准差（不减均值），不截断"))
        else:
            lines.append(T("4. scale：只对高变基因，减均值、除以标准差，截断在 ±{0:g}", plan["max_value"]) if plan["zero_center"]
                         else T("4. scale：只对高变基因，除以标准差（不减均值），截断在 {0:g}", plan["max_value"]))
    lines.append(T("结果另存为新文件：X 换成 normalize/log 后的值，原始计数留在 {0}，高变基因记在 var，scale 后的值在 obsm['{1}']，"
                   "参数记在 uns['ZMAP_preprocessing']。原文件不变。", target_counts(plan), SCALED_KEY))
    lines.append(T("回复「确认」开始；要改就直接写，例如「counts 用 layers/raw」「target_sum 1e4」「不做 log1p」"
                   "「n_top_genes 3000」「HVG 按 sample」「flavor seurat_v3」「重新选 HVG」「不 scale」「max_value 5」「不截断」，"
                   "或只写要做的步骤编号，例如「1 2」；回复「取消」放弃。"))
    return "\n".join(lines)


def target_counts(plan):
    return "layers/counts" if plan["counts_source"] == "X" else plan["counts_source"]


def update(plan, text):
    """Changes written in reply to the question; returns the names changed (raises NotPreprocess on a bad value)."""
    lower = normalized(text)
    state = plan["state"]
    changed = []
    paths = [m["path"] for m in state["matrices"]]
    steps = re.fullmatch(r"\s*(?:只做|只要|做|就做|only|just|do)?\s*(?:第|step\s*)?([1-4](?:\s*(?:[,，、和与]|and|&|\s)\s*(?:第)?[1-4])*)"
                         r"\s*(?:步|steps?)?\s*(?:就行|就好|吧)?\s*[.。!！]?\s*", lower)
    if steps:                                   # 「1 2」: the numbered steps of the question to keep
        chosen = {int(d) for d in re.findall(r"[1-4]", steps.group(1))}
        if 1 not in chosen:
            raise NotPreprocess(T("第 1 步 normalize 是后面几步的前提，不能跳过。"))
        plan["log1p"] = 2 in chosen
        if 3 in chosen or 4 in chosen:
            plan["hvg_mode"] = plan["hvg_mode"] if plan["hvg_mode"] != "skip" else ("reuse" if state["hvg"] else "compute")
        else:
            plan["hvg_mode"] = "skip"
        plan["scale"] = 4 in chosen
        return ["steps"]
    if re.search(r"(?:原始计数|计数层|counts?|raw\s*count(?:\s*layer)?)\s*(?:用|是|改成|改为|换成|在|=|:|：|"
                 r"(?:is|are|in|from|use|=)\s)", lower):
        named = [p for p in paths if re.search(r"(?<![\w/])" + re.escape(p.casefold()) + r"(?![\w])", lower)] or \
            [p for p in paths if p.startswith("layers/") and
             re.search(r"(?<![\w/])" + re.escape(p.split("/", 1)[1].casefold()) + r"(?![\w])", lower)]
        if not named:
            raise NotPreprocess(T("没认出要用哪一层；可选：{0}。", "、".join(paths)))
        found = max(named, key=len)
        chosen = next(x for x in state["matrices"] if x["path"] == found)
        if chosen["kind"] != "counts":
            raise NotPreprocess(T("{0} 不像原始计数（{1}），不能从它开始 normalize。", found, _kind_text(chosen)))
        if found != plan["counts_source"]:
            plan["counts_source"] = found
            changed.append("counts_source")
    m = re.search(r"target_?sum\s*(?:=|:|：|为|是|改成)?\s*([0-9][0-9.,]*(?:e[+]?\d+)?)", lower)
    value = None
    if m:
        value = float(m.group(1).replace(",", ""))
    elif re.search(r"每万|(?<![\d.])1e4(?![\d])|cp10k", lower):
        value = 1e4
    elif re.search(r"每百万|(?<![\d.])1e6(?![\d])|(?<![a-z])cpm(?![a-z])", lower):
        value = 1e6
    if value is not None:
        if not 1e2 <= value <= 1e8:
            raise NotPreprocess(T("target_sum 要在 100 到 1e8 之间。"))
        plan["target_sum"] = value
        changed.append("target_sum")
    if re.search(r"不(?:做|要|用)?\s*log|(?<![a-z])(?:no|skip|without)\s+log", lower):
        plan["log1p"] = False
        changed.append("log1p")
    elif re.search(r"(?:要|做)\s*log\s*1p|(?<![a-z])(?:do|with)\s+log", lower) and not plan["log1p"]:
        plan["log1p"] = True
        changed.append("log1p")
    m = re.search(r"(?:n_top_genes|高变基因数?|hvgs?)\s*(?:选|=|:|：|为|是|改成)?\s*(\d{3,5})(?!\d)", lower)
    if m:
        n = int(m.group(1))
        if not 200 <= n <= 20000:
            raise NotPreprocess(T("n_top_genes 要在 200 到 20,000 之间。"))
        plan["n_top_genes"], plan["hvg_mode"] = n, "compute"
        changed.append("n_top_genes")
    m = re.search(r"(?<![a-z_])(seurat_v3|cell_ranger|seurat)(?![a-z_0-9])", lower)
    if m and m.group(1) != plan["flavor"]:
        plan["flavor"], plan["hvg_mode"] = m.group(1), "compute"
        changed.append("flavor")
    m = re.search(r"(?:hvgs?|高变基因)?\s*(?:按|by|per|batch_key\s*(?:=|:)?)\s*(?:obs\.)?([\w.\-]+)\s*(?:分批次|分别|批次)?", lower)
    if m and re.search(r"按|batch|per\s|by\s", lower):
        column = next((c for c in state["batch_columns"] if normalized(c) == m.group(1)), None)
        if column:
            plan["batch_key"], plan["hvg_mode"] = column, "compute"
            changed.append("batch_key")
    if re.search(r"不分批次|(?<![a-z])no\s+batch", lower) and plan["batch_key"]:
        plan["batch_key"] = None
        changed.append("batch_key")
    if re.search(r"重新选|重选|recompute\s+(?:the\s+)?hvg|new\s+hvg", lower):
        plan["hvg_mode"] = "compute"
        changed.append("hvg_mode")
    elif re.search(r"用(?:已有|现有|原来)的?\s*(?:hvg|高变基因)|(?<![a-z])(?:keep|reuse)\s+(?:the\s+)?(?:existing\s+)?hvg", lower):
        if not state["hvg"]:
            raise NotPreprocess(T("文件里还没有 var.highly_variable，只能重新选。"))
        plan["hvg_mode"] = "reuse"
        changed.append("hvg_mode")
    elif re.search(r"不(?:选|要)\s*(?:hvg|高变基因)|(?<![a-z])(?:no|skip)\s+hvg", lower):
        plan["hvg_mode"], plan["scale"] = "skip", False
        changed.append("hvg_mode")
    if re.search(r"不\s*(?:做|要)?\s*(?:scale|缩放)|(?<![a-z])(?:no|skip|without)\s+scal", lower):
        plan["scale"] = False
        changed.append("scale")
    elif re.search(r"(?:要|做|重新)\s*(?:scale|缩放)|(?<![a-z])(?:do|redo)\s+(?:the\s+)?scal", lower):
        if plan["hvg_mode"] == "skip":
            raise NotPreprocess(T("scale 只对高变基因做，先要选高变基因。"))
        plan["scale"] = True
        changed.append("scale")
    if re.search(r"不\s*(?:要)?\s*(?:截断|clip)|(?<![a-z])(?:no|without|don'?t)\s+clip\w*|max_?value\s*(?:=|:)?\s*none", lower):
        if plan["hvg_mode"] == "skip":
            raise NotPreprocess(T("scale 只对高变基因做，先要选高变基因。"))
        plan["max_value"], plan["scale"] = None, True          # 「No clip」: scale, but keep the extreme values
        changed.append("max_value")
    m = re.search(r"max_?value\s*(?:=|:|：|为|是|改成)?\s*([0-9.]+)", lower)
    if m:
        value = float(m.group(1))
        if not 0 < value <= 100:
            raise NotPreprocess(T("max_value 要在 0 到 100 之间。"))
        plan["max_value"], plan["scale"] = value, True
        changed.append("max_value")
    if re.search(r"不\s*(?:减|中心化)|zero_?center\s*(?:=|:)?\s*false|(?<![a-z])no\s+(?:zero\s+)?cent", lower):
        plan["zero_center"] = False
        changed.append("zero_center")
    return changed


def job_spec(plan):
    return {"target_sum": float(plan["target_sum"]), "log1p": bool(plan["log1p"]),
            "hvg": {"mode": plan["hvg_mode"], "n_top_genes": int(plan["n_top_genes"]), "flavor": plan["flavor"],
                    "batch_key": plan["batch_key"] or ""},
            "scale": {"do": bool(plan["scale"]),
                      "max_value": None if plan["max_value"] is None else float(plan["max_value"]),
                      "zero_center": bool(plan["zero_center"])}}


def count_layer_argument(plan):
    """What --count-layer tells C4: "" for X, the layer name otherwise."""
    source = plan["counts_source"]
    if source == "X":
        return ""
    if source.startswith("layers/"):
        return source.split("/", 1)[1]
    raise NotPreprocess(T("raw/X 的基因可能和 X 不同，请先把计数放进 layers 里再预处理。"))


# ───────────────────────────── writing the new file ─────────────────────────────

def _attrs(node, kind, version):
    node.attrs["encoding-type"], node.attrs["encoding-version"] = kind, version


def _ensure_dict(parent, name):
    group = parent.require_group(name)
    if "encoding-type" not in group.attrs:
        _attrs(group, "dict", "0.1.0")
    return group


def _scalar(group, name, value):
    import h5py

    if name in group:
        del group[name]
    if isinstance(value, str):
        node = group.create_dataset(name, data=value, dtype=h5py.string_dtype())
        _attrs(node, "string", "0.2.0")
    else:
        node = group.create_dataset(name, data=np.asarray(value))
        _attrs(node, "numeric-scalar", "0.2.0")


def _var_column(var, name, values):
    import h5py

    if name in var:
        del var[name]
    node = var.create_dataset(name, data=values)
    _attrs(node, "array", "0.2.0")
    order = [v.decode() if isinstance(v, bytes) else str(v) for v in var.attrs.get("column-order", [])]
    if name not in order:
        var.attrs.create("column-order", np.asarray(order + [name], dtype=object), dtype=h5py.string_dtype())


def _csr_of(node, n_cells, n_genes):
    """(data, indices, indptr) of a matrix node as CSR (dense and CSC converted)."""
    import h5py

    from zmap_h5ad import encoding

    if isinstance(node, h5py.Dataset):
        rows = []
        indptr, indices, data = [0], [], []
        for start in range(0, n_cells, ROW_BLOCK):
            block = np.asarray(node[start:start + ROW_BLOCK], dtype=np.float32)
            r, c = np.nonzero(block)
            data.append(block[r, c])
            indices.append(c.astype(np.int32))
            counts = np.bincount(r, minlength=block.shape[0])
            indptr.extend((indptr[-1] + np.cumsum(counts)).tolist())
            rows.append(block.shape[0])
        return (np.concatenate(data) if data else np.zeros(0, np.float32),
                np.concatenate(indices) if indices else np.zeros(0, np.int32), np.asarray(indptr, dtype=np.int64))
    data = np.asarray(node["data"][...], dtype=np.float32)
    indices = np.asarray(node["indices"][...], dtype=np.int64)
    indptr = np.asarray(node["indptr"][...], dtype=np.int64)
    if "csc" in (encoding(node) or ""):
        columns = np.repeat(np.arange(n_genes), np.diff(indptr))
        order = np.lexsort((columns, indices))
        rows = indices[order]
        data, indices = data[order], columns[order]
        indptr = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=n_cells))])
    return data, indices, indptr


def write_preprocessed(root, source, arrays, record, plan, pending=True):
    """Copy the upload and write the preprocessed matrices. Returns (upload_id, file name, summary dict)."""
    import h5py

    from zmap_h5ad import child, frame_info, frame_values
    from zmap_metadata import visible_value
    from zmap_uploads import PENDING

    stem = re.sub(r"\.h5ad$", "", source.name, flags=re.I)
    stem = re.sub(r"(?:__(?:embedding|harmony|preprocessed))+$", "", stem)
    filename = f"{stem}__preprocessed.h5ad"
    if shutil.disk_usage(root).free < source.stat().st_size * 2.5:
        raise NotPreprocess(T("本机剩余空间不足，无法保存预处理后的文件。"))
    spec = job_spec(plan)
    with TemporaryDirectory(prefix=".preprocess-", dir=root) as temporary:
        target = Path(temporary) / filename
        shutil.copyfile(source, target)
        with h5py.File(target, "r+") as dataset:
            obs, var = child(dataset, "obs"), child(dataset, "var")
            n_cells, obs_index, _ = frame_info(obs)
            n_genes, var_index, _ = frame_info(var)
            cells = [visible_value(v) for v in frame_values(obs, obs_index, slice(0, n_cells))]
            genes = [visible_value(v) for v in frame_values(var, var_index, slice(0, n_genes))]
            order = {str(v): i for i, v in enumerate(arrays["cell_ids"])}
            if len(order) != n_cells or any(str(c) not in order for c in cells):
                raise NotPreprocess(T("C4 返回的细胞和文件里的对不上，没有保存。"))
            if [str(g) for g in arrays["gene_ids"]] != [str(g) for g in genes]:
                raise NotPreprocess(T("C4 返回的基因和文件里的对不上，没有保存。"))
            totals = np.asarray(arrays["totals"], dtype=np.float64)[[order[str(c)] for c in cells]]
            source_path = plan["counts_source"]
            data, indices, indptr = _csr_of(dataset[source_path], n_cells, n_genes)
            here = np.bincount(np.repeat(np.arange(n_cells), np.diff(indptr)), weights=data, minlength=n_cells)
            if np.any(np.abs(here - totals) > 1e-3 * np.maximum(totals, 1)):
                raise NotPreprocess(T("本机算的每个细胞总计数和 C4 的不一致，没有保存。"))
            layers = _ensure_dict(dataset, "layers")
            moved = {}
            if source_path == "X":
                name = "counts" if "counts" not in layers else "counts_from_X"
                dataset.move("X", f"layers/{name}")
                moved["counts"] = f"layers/{name}"
            else:
                moved["counts"] = source_path
                if "X" in dataset:
                    name = "X_before_preprocessing"
                    if name in layers:
                        del layers[name]
                    dataset.move("X", f"layers/{name}")
                    moved["old_X"] = f"layers/{name}"
            scale_rows = np.divide(spec["target_sum"], totals, out=np.ones_like(totals), where=totals > 0)
            values = data.astype(np.float64) * np.repeat(scale_rows, np.diff(indptr))
            if spec["log1p"]:
                values = np.log1p(values)
            values = values.astype(np.float32)
            x = dataset.create_group("X")
            _attrs(x, "csr_matrix", "0.1.0")
            x.attrs["shape"] = np.asarray([n_cells, n_genes], dtype=np.int64)
            x.create_dataset("data", data=values, compression="gzip", compression_opts=4)
            x.create_dataset("indices", data=indices.astype(np.int32 if n_genes < 2 ** 31 else np.int64),
                             compression="gzip", compression_opts=4)
            x.create_dataset("indptr", data=indptr.astype(np.int64))
            summary = {"counts": moved["counts"], "old_X": moved.get("old_X"), "n_hvg": None, "scaled": False}
            if "hvg" in arrays:
                mask = np.asarray(arrays["hvg"], dtype=bool)
                _var_column(var, "highly_variable", mask)
                for key in arrays:
                    if key.startswith("hvg__"):
                        _var_column(var, key[5:], np.asarray(arrays[key], dtype=np.float32))
                summary["n_hvg"] = int(mask.sum())
                if "scale_mean" in arrays:
                    columns = np.flatnonzero(mask)
                    mean = np.asarray(arrays["scale_mean"], dtype=np.float64)
                    std = np.asarray(arrays["scale_std"], dtype=np.float64)
                    full_mean, full_std = np.full(n_genes, np.nan, np.float32), np.full(n_genes, np.nan, np.float32)
                    full_mean[columns], full_std[columns] = mean, std
                    _var_column(var, "scale_mean", full_mean)
                    _var_column(var, "scale_std", full_std)
                    position = np.full(n_genes, -1, dtype=np.int64)
                    position[columns] = np.arange(len(columns))
                    obsm = _ensure_dict(dataset, "obsm")
                    if SCALED_KEY in obsm:
                        del obsm[SCALED_KEY]
                    scaled = obsm.create_dataset(SCALED_KEY, shape=(n_cells, len(columns)), dtype=np.float32,
                                                 chunks=(min(n_cells, 1024), len(columns)), compression="gzip",
                                                 compression_opts=4)
                    _attrs(scaled, "array", "0.2.0")
                    limit = spec["scale"]["max_value"]
                    centre = spec["scale"]["zero_center"]
                    for start in range(0, n_cells, ROW_BLOCK):
                        stop = min(start + ROW_BLOCK, n_cells)
                        block = np.zeros((stop - start, len(columns)), dtype=np.float64)
                        lo, hi = int(indptr[start]), int(indptr[stop])
                        rows = np.repeat(np.arange(stop - start), np.diff(indptr[start:stop + 1]))
                        where = position[indices[lo:hi]]
                        keep = where >= 0
                        block[rows[keep], where[keep]] = values[lo:hi][keep]
                        block = (block - mean) / std if centre else block / std
                        if limit is not None:
                            block = np.clip(block, -limit, limit) if centre else np.minimum(block, limit)
                        scaled[start:stop] = block.astype(np.float32)
                    summary["scaled"] = True
            uns = _ensure_dict(dataset, "uns")
            if spec["log1p"]:
                _ensure_dict(uns, "log1p")                # scanpy reads a missing base as the natural log
            group = _ensure_dict(_ensure_dict(uns, "ZMAP_preprocessing"), "query")
            effective = ".X" if source_path == "X" else f"layers['{source_path.split('/', 1)[1]}']"
            for key, value in (("counts_source", "X" if source_path == "X" else source_path.split("/", 1)[1]),
                               ("effective_source", effective), ("target_sum", spec["target_sum"]),
                               ("integer_tol", 1e-3), ("strict_counts", False), ("log1p", spec["log1p"]),
                               ("counts_now_in", moved["counts"]),
                               ("hvg", json.dumps({**spec["hvg"], "n": summary["n_hvg"]})),
                               ("scale", json.dumps({**spec["scale"], "genes": "highly_variable", "key": SCALED_KEY,
                                                     "formula": "clip((x - scale_mean) / scale_std)",
                                                     "std": "unbiased (ddof=1); 0 replaced by 1"})),
                               ("run_id", record.get("run_id") or ""), ("scanpy", record.get("scanpy") or ""),
                               ("time", datetime.now().isoformat(timespec="seconds"))):
                _scalar(group, key, value)
        upload_id = secrets.token_hex(16)
        folder = (root / PENDING / upload_id) if pending else (root / upload_id)
        folder.mkdir(parents=True)
        shutil.move(str(target), folder / filename)
    return upload_id, filename, summary


# ───────────────────────────── the reply ─────────────────────────────

def hvg_chart(file_name, arrays, genes):
    """Mean against normalised dispersion (or variance), the highly variable genes coloured."""
    from base64 import b64encode

    y_key = "hvg__dispersions_norm" if "hvg__dispersions_norm" in arrays else "hvg__variances_norm"
    if "hvg__means" not in arrays or y_key not in arrays:
        return None
    means = np.asarray(arrays["hvg__means"], dtype=np.float64)
    keep = means > 0                                  # genes never detected say nothing here
    mask = np.asarray(arrays["hvg"], dtype=bool)[keep]
    genes = np.asarray(genes, dtype=object)[keep]
    x = np.log10(means[keep])
    y = np.nan_to_num(np.asarray(arrays[y_key], dtype=np.float64)[keep], nan=0.0)
    encode = lambda v: b64encode(np.ascontiguousarray(v, dtype=np.float32).tobytes()).decode("ascii")
    top = np.argsort(-np.where(mask, y, -np.inf))[:12]
    return {"kind": "hvg", "title": T("{0}：高变基因（{1:,} 个）", file_name, int(mask.sum())), "source": file_name,
            "scope": T("{0:,} 个有表达的基因", len(mask)), "reading": T("每个点是一个基因；橙色是选中的高变基因"),
            "x": encode(x), "y": encode(y), "hvg": encode(mask.astype(np.float32)),
            "x_label": T("平均表达（log10）"),
            "y_label": T("标准化离散度") if y_key.endswith("dispersions_norm") else T("标准化方差"),
            "labels": [{"gene": str(genes[i]), "x": float(x[i]), "y": float(y[i])} for i in top if mask[i]]}


def reply_lines(file_name, plan, data, summary):
    spec = job_spec(plan)
    lines = [T("已按 ZMAP 的做法预处理并另存为 {0}：", file_name),
             T("· 原始计数：{0}（每个细胞总计数中位数 {1:,.0f}）", summary["counts"], data.get("median_total") or 0),
             T("· X = log1p(计数 / 每个细胞总计数 × {0:,.0f})", spec["target_sum"]) if spec["log1p"]
             else T("· X = 计数 / 每个细胞总计数 × {0:,.0f}（没做 log1p）", spec["target_sum"])]
    if summary.get("old_X"):
        lines.append(T("· 原来的 X 留在 {0}", summary["old_X"]))
    if summary["n_hvg"] is not None:
        how = T("沿用文件里的") if spec["hvg"]["mode"] == "reuse" else T("scanpy flavor {0}", spec["hvg"]["flavor"])
        lines.append(T("· 高变基因：{0:,} 个（{1}），记在 var.highly_variable", summary["n_hvg"], how))
    if summary["scaled"]:
        limit = spec["scale"]["max_value"]
        lines.append(T("· scale：{0:,} 个高变基因，截断在 ±{1:g}，存在 obsm['{2}']，均值和标准差在 var.scale_mean / var.scale_std",
                       summary["n_hvg"], limit, SCALED_KEY) if limit is not None else
                     T("· scale：{0:,} 个高变基因，不截断，存在 obsm['{1}']，均值和标准差在 var.scale_mean / var.scale_std",
                       summary["n_hvg"], SCALED_KEY))
    if data.get("non_integer_fraction"):
        lines.append(T("注意：计数里有 {0:.1%} 的值不是整数。", data["non_integer_fraction"]))
    if data.get("zero_libraries"):
        lines.append(T("注意：{0:,} 个细胞的总计数是 0，保持为 0。", data["zero_libraries"]))
    lines.append(T("参数记在 uns['ZMAP_preprocessing']['query']，键名和 zmap-tools 一致。"))
    return lines
