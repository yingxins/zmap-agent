"""「画 X_umap」「plot the PCA coloured by condition」: a 2-D embedding stored in the upload's obsm.

The embedding (and which two components) comes from the file's own obsm keys; the colour from an obs column or a
gene named in the question, defaulting to the file's cell-type or cluster column. Every categorical obs column with a
sensible number of labels is sent along so the page can switch colours without asking again.
"""

from base64 import b64encode
from pathlib import Path
import re

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

EMBEDDING = re.compile(r"(?<![a-z0-9])(?:x_)?(umap|pca|tsne|t-sne|phate|diffmap|draw_graph_fa|fa)(?![a-z0-9])|降维|主成分|嵌入图|embedding")
NOT_A_PLOT = re.compile(r"多少|几个|几维|维度|(?<![a-z])(?:how\s+many|dimensions?|shape|size)(?![a-z])")
REFERENCE = re.compile(r"参考图谱|官网|(?<![a-z0-9_])(?:zmap|zebrahub|reference|atlas)(?![a-z0-9_])")
COMPONENTS = re.compile(r"(?:pc|主成分|第)\s*(\d{1,2})\s*(?:个主成分)?\s*(?:和|与|跟|对|vs\.?|versus|against|and|,|，|/)\s*(?:pc|第)?\s*(\d{1,2})")
MAX_POINTS = 150_000
MAX_LABELS = 60
EXTRA_COLOURINGS = 8


class NotEmbedding(Exception):
    pass


PROJECTED = re.compile(r"映射(?:的)?结果|投影(?:的)?结果|映射到\s*zmap\s*的|zmap\s+project(?:ion)?|(?<![a-z])(?:projection|mapping|mapped|projected)(?:\s+(?:result|coordinates|umap))?(?![a-z])")


GENE_FOLLOWUP = re.compile(r"表达|着色|上色|呢|画|看看|(?<![a-z])(?:expression|expressed|colou?r|what\s+about|how\s+about|show|plot|draw)(?![a-z])")


def with_gene_panels(dataset, file, lexicon, reply):
    """A UMAP coloured by a gene keeps that gene as a panel; the reply then also offers all kept panels."""
    from zmap_gene_panels import add, gallery_chart

    query = (reply.get("routing") or {}).get("query") or {}
    gene, key = query.get("colour"), query.get("obsm")
    reply["dataset_context"] = {**reply.get("dataset_context", {}), "embedding": key}
    if not gene or gene not in lexicon.genes or "chart" not in reply:
        return reply
    try:
        add(file["upload_id"], gene, key)
        gallery = gallery_chart(dataset, file, lexicon, key)
    except OSError:
        return reply
    if gallery is None:
        return reply
    chart = reply.pop("chart")
    reply["plot_options"] = [{"label": T("{0} 上的 {1}", key, gene), "chart": chart},
                             {"label": T("已画过的基因（{0}）", len(gallery["panels"])), "chart": gallery}]
    reply["plot_start"] = 0
    reply["message"] += "\n" + T("{0} 已加入这份文件的基因面板（共 {1} 个）。可以点上方「已画过的基因」一起看、删掉，或和 ZMAP 对比。", gene, len(gallery["panels"]))
    return reply


def _without_predicted(lower):
    """The question with the names of the upload's own ZMAP columns taken out (ZMAP_CellType_predicted,
    「ZMAP 预测的组织」): what is left says whether the ZMAP reference itself is meant."""
    from zmap_lexicon import PREDICTED, PREDICTED_QUALIFIER

    lower = re.sub(r"zmap_[a-z_]+", " ", lower)
    for noun in PREDICTED.values():
        lower = re.sub(PREDICTED_QUALIFIER + noun, " ", lower)
    return lower


def _reference(text):
    """Does the question point at the ZMAP reference? 「按 ZMAP 预测的组织着色」 and X_umap_zmap name the upload's
    own columns and embedding, so they do not count."""
    return bool(REFERENCE.search(_without_predicted(normalized(text).replace("x_umap_zmap", " "))))


VARIANCE = re.compile(r"(?:解释|贡献|占).{0,8}方差|方差(?:比例|贡献|解释)|(?<![a-z])(?:variance\s+(?:explained|ratio)|explained\s+variance|explains?\s+(?:how\s+much\s+)?(?:of\s+the\s+)?variance)(?![a-z])")


def wants_variance(text):
    """「每个主成分解释多少方差」 "variance explained by each PC": the PCA plot with its scree chart."""
    lower = normalized(text)
    return bool(VARIANCE.search(lower)) and bool(re.search(r"pca|主成分|(?<![a-z])pcs?\d*(?![a-z])|principal", lower))


def wants_embedding(text):
    lower = normalized(text)
    if COMPONENTS.search(lower) and re.search(r"(?<![a-z])pc\d|主成分|第\s*\d+\s*个主成分", lower):
        return not NOT_A_PLOT.search(lower)          # 「PC1 和 PC3 的散点图」
    return bool(EMBEDDING.search(lower)) and not NOT_A_PLOT.search(lower)


def wants_projection_plot(text):
    """「画映射结果」 "show the projection result": the X_umap_zmap a mapping job saved."""
    lower = normalized(text)
    return bool(PROJECTED.search(lower)) and not NOT_A_PLOT.search(lower)


def obsm_keys(dataset):
    from zmap_h5ad import child, matrix_shape

    obsm = child(dataset, "obsm")
    if obsm is None:
        return {}
    keys = {}
    for key in obsm.keys():
        node = obsm[key]
        shape = getattr(node, "shape", None) or matrix_shape(node)
        if shape and len(shape) == 2 and shape[1] >= 2:
            keys[key] = shape
    return keys


def choose_key(text, keys):
    """The obsm key the question means, or raise with the keys that exist."""
    lower = normalized(text)
    for key in sorted(keys, key=len, reverse=True):           # a key written out in full wins
        if re.search(r"(?<![a-z0-9_])" + re.escape(key.casefold()) + r"(?![a-z0-9_])", lower):
            return key
    if "X_umap_zmap" in keys and PROJECTED.search(lower):
        return "X_umap_zmap"
    match = EMBEDDING.search(lower)
    kind = (match.group(1) or "") if match else ""
    if not kind and (COMPONENTS.search(lower) or re.search(r"(?<![a-z])pc\d", lower)):
        kind = "pca"
    kind = {"t-sne": "tsne", "": "pca" if "主成分" in lower else "umap"}.get(kind, kind)
    candidates = [k for k in keys if kind in k.casefold().replace("-", "")]
    if not candidates:
        shown = "、".join(sorted(keys)) or T("（没有）")
        raise NotEmbedding(T("这份文件的 obsm 里没有 {0}。可用的二维嵌入：{1}。", kind.upper(), shown))
    words = set(re.findall(r"[a-z0-9]+", _without_predicted(lower)))
    # X_umap before X_umap_zmap, unless the question says which (「harmony」「zmap」…)
    return min(candidates, key=lambda k: (-len(words & set(re.findall(r"[a-z0-9]+", k.casefold()))) + 0, len(k)))


def _components(text, width):
    match = COMPONENTS.search(normalized(text))
    if not match:
        return 0, 1
    a, b = int(match[1]) - 1, int(match[2]) - 1
    if not (0 <= a < width and 0 <= b < width) or a == b:
        raise NotEmbedding(T("这个嵌入只有 {0} 维，无法画第 {1} 和第 {2} 维。", width, a + 1, b + 1))
    return a, b


def _read_columns(node, columns, rows):
    import h5py

    if isinstance(node, h5py.Dataset):
        block = np.asarray(node[:, sorted(set(columns))] if node.shape[1] > max(columns) else node[:], dtype=np.float64)
        order = sorted(set(columns))
        values = [block[:, order.index(c)] for c in columns]
    else:
        raise NotEmbedding(T("这个嵌入以稀疏格式存储，暂时无法画。"))
    return [v[rows] for v in values]


def _variance(dataset, key):
    """Share of variance of each PC, when scanpy stored it (uns/pca/variance_ratio)."""
    if not key.casefold().startswith("x_pca") or "harmony" in key.casefold():   # uns/pca is X_pca's, uns/pca_new X_pca_new's
        return None
    try:
        ratio = dataset["uns"][key[2:]]["variance_ratio"][:]
        return [float(v) for v in ratio]
    except (KeyError, TypeError, ValueError):
        return None


def _encode(values, dtype):
    return b64encode(np.ascontiguousarray(values, dtype=dtype).tobytes()).decode("ascii")


def _category_colouring(name, labels, rows):
    present = [label for label in labels[rows]]
    names = sorted({str(v) for v in present if v is not None})
    lookup = {label: i for i, label in enumerate(names)}
    codes = np.asarray([lookup[str(v)] if v is not None else -1 for v in present], dtype=np.int16)
    return {"name": name, "kind": "category", "codes": _encode(codes, np.int16), "labels": names}


def embedding_plot(dataset, file, lexicon, text, gene_hint=None):
    from zmap_analysis import _cell_labels
    from zmap_h5ad import child, frame_values
    from zmap_query import gene_vector

    keys = obsm_keys(dataset)
    if not keys:
        raise NotEmbedding(T("这份文件的 obsm 里没有任何二维嵌入（例如 X_umap、X_pca），可以先在 scanpy 里计算后再上传。"))
    key = choose_key(text, keys)
    n_cells = lexicon.rows["obs"]
    a, b = _components(text, keys[key][1])
    rows = np.arange(n_cells)
    sampled = n_cells > MAX_POINTS
    if sampled:
        rows = np.sort(np.random.default_rng(0).choice(n_cells, MAX_POINTS, replace=False))
    x, y = _read_columns(child(dataset, "obsm")[key], [a, b], rows)

    mentions, _ = lexicon.link(normalized(text))
    obs = child(dataset, "obs")
    colourings, chosen = [], None
    genes = [m.value for m in mentions if m.kind == "gene"] or ([normalized(gene_hint)] if gene_hint and normalized(gene_hint) in lexicon.genes else [])
    columns = [m.column for m in mentions if m.table == "obs" and m.kind in ("column", "role", "value") and m.column]
    if genes:
        values, layer, unit = gene_vector(dataset, lexicon.genes[genes[0]], lexicon.rows["var"], n_cells)
        if values is not None:
            if unit is not None:                                       # counts / TPM → log1p for colour
                values = np.log1p(values)
            colourings.append({"name": genes[0], "kind": "value", "values": _encode(values[rows], np.float32),
                               "unit": (f"log1p({unit})" if unit else layer)})
            chosen = genes[0]
    for column in dict.fromkeys(columns):
        info = lexicon.column("obs", column)
        if info is None:
            continue
        if info.kind in ("category", "bool"):
            colourings.append(_category_colouring(column, _cell_labels(obs, n_cells, column), rows))
        else:
            raw = np.asarray([float(v) if v is not None else np.nan for v in frame_values(obs, column, slice(0, n_cells))])
            colourings.append({"name": column, "kind": "value", "values": _encode(raw[rows], np.float32), "unit": ""})
        chosen = chosen or column
    # Columns this tool predicted (ZMAP annotation / mapping, doublets) are always offered: they are usually the
    # reason the file exists, and they come last in obs, where the cap below would otherwise drop them.
    from zmap_provenance import provenance

    predicted = [name for name in provenance(dataset) if not name.startswith("obsm.") and lexicon.column("obs", name)]
    for name in predicted:
        info = lexicon.column("obs", name)
        if any(c["name"] == name for c in colourings) or name.endswith("_best"):
            continue
        if info.kind in ("category", "bool") and 2 <= len(info.labels) <= MAX_LABELS:
            colourings.append(_category_colouring(name, _cell_labels(obs, n_cells, name), rows))
        elif info.kind == "numeric":
            raw = np.asarray([float(v) if v is not None else np.nan for v in frame_values(obs, name, slice(0, n_cells))])
            colourings.append({"name": name, "kind": "value", "values": _encode(raw[rows], np.float32), "unit": ""})
    cap = EXTRA_COLOURINGS + len(colourings)
    defaults = [c for role in ("celltype", "cluster", "condition", "sample") for c in lexicon.resolve_role(role)]
    extras = [c for c in defaults if c.kind == "category"] + \
        [c for c in lexicon.columns.get("obs", {}).values() if c.kind == "category"]
    for info in extras:
        if len(colourings) >= cap or any(c["name"] == info.name for c in colourings):
            continue
        if 2 <= len(info.labels) <= MAX_LABELS:
            colourings.append(_category_colouring(info.name, _cell_labels(obs, n_cells, info.name), rows))
    chosen = chosen or (colourings[0]["name"] if colourings else None)

    is_pca = "pca" in key.casefold()
    variance = _variance(dataset, key)
    axis = (lambda i: f"PC{i + 1}" + (f" ({variance[i]:.1%})" if variance and i < len(variance) else "")) if is_pca else \
        (lambda i: f"{key.removeprefix('X_').split('_')[0].upper()}{i + 1}")
    label = key + (f" · PC{a + 1}/PC{b + 1}" if is_pca else "")
    reading = T("画 obsm.{0} 的第 {1} 和第 {2} 维（{3:,} 个细胞{4}），颜色为 {5}。", key, a + 1, b + 1, len(rows),
                T("，随机抽样") if sampled else "", chosen or T("无"))
    chart = {"kind": "embedding", "title": T("{0}：{1}", file["name"], label), "source": file["name"],
             "scope": T("{0:,} 个细胞", len(rows)) + (T("（从 {0:,} 个中抽样）", n_cells) if sampled else ""),
             "reading": reading, "x": _encode(x, np.float32), "y": _encode(y, np.float32),
             "x_label": axis(a), "y_label": axis(b), "equal_axes": not is_pca,
             "ids": None, "colourings": colourings, "colour": chosen}
    note = T("可以在图上方换颜色（{0}）。", "、".join(c["name"] for c in colourings)) if len(colourings) > 1 else ""
    if is_pca and variance:
        chart["variance"] = [round(v, 6) for v in variance[:100]]
        shown = "、".join(f"PC{i + 1} {v:.1%}" for i, v in enumerate(variance[:5]))
        tens = [n for n in (10, 30, 50) if n <= len(variance)]
        cumulative = "，".join(T("前 {0} 个合计 {1:.1%}", n, sum(variance[:n])) for n in tens)
        note += ("\n" if note else "") + T("每个 PC 解释的方差（scanpy 存在 uns 里）：{0}；{1}。图下方是逐个 PC 的方差比例。", shown, cumulative)
        note += "\n" + T("想知道多少个 PC 超过随机水平，可以说「做 PCA 置换检验」。")
    elif is_pca:
        note += ("\n" if note else "") + T("这份文件没有存每个 PC 解释的方差（uns 里没有 {0}/variance_ratio）。可以说「做 PCA 置换检验」，会重新计算方差比例并和随机置换比较。", key[2:])
    if "X_umap_zmap" in keys and key != "X_umap_zmap":
        note += ("\n" if note else "") + T("这份文件还有 obsm.X_umap_zmap（映射到 ZMAP UMAP 上的坐标），可以说「画 X_umap_zmap」。")
    message = T("解读：{0}\n{1}来源 {2} · obsm.{3}", reading, note + ("\n" if note else ""), file["name"], key)
    from zmap_topics import embedding_plot

    return {"message": message, "chart": chart, "_topic": embedding_plot(key, file["name"], 0),
            "routing": {"method": "query", "op": "embedding", "query": {"obsm": key, "components": [a + 1, b + 1],
                                                                      "colour": chosen}},
            "dataset_context": {**file, "table": "obs", **({"gene": chosen} if genes else {})}}


def try_embedding(root, question, context, gene_hint=None):
    """Reply for an embedding plot of the selected upload, or None when the question is not one."""
    import h5py
    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    text = normalized(question)
    context = context if isinstance(context, dict) else {}
    if asks_why(text) and not PLOT_WORD.search(re.sub(r"draw|画", " ", text)):
        return None                       # 「为什么要画 UMAP」 is answered in words (the agent), not with a plot
    if wants_variance(text) and not wants_embedding(text):
        text = "x_pca " + NOT_A_PLOT.sub(" ", text)           # the PCA plot carries the variance per PC
    projection = wants_projection_plot(text)
    # 「cdx4 呢」「看 tbx6 的表达」 right after a UMAP: the same UMAP coloured by that gene
    followup = bool(context.get("embedding")) and not _reference(text) and bool(GENE_FOLLOWUP.search(text))
    if not projection and not followup and (not wants_embedding(text) or _reference(text)):
        return None
    if not context.get("upload_id"):
        return None
    try:
        path, file = current_upload(root, text, context)
    except (MetadataInput, OSError):
        return None
    if not file["name"].casefold().endswith(".h5ad"):
        return None
    with h5py.File(path, "r") as dataset:
        if projection and "X_umap_zmap" not in obsm_keys(dataset) and \
                (not wants_embedding(text) or _reference(text)):
            return None
        lexicon = lexicon_for(path, dataset)
        if followup and not wants_embedding(text):
            mentions, _ = lexicon.link(text)
            if not any(m.kind == "gene" for m in mentions) or context["embedding"] not in obsm_keys(dataset):
                return None
            text = f"{context['embedding'].casefold()} {text}"
            gene_hint = None
        try:
            from zmap_provenance import mark_from_routing

            reply = mark_from_routing(embedding_plot(dataset, file, lexicon, text, gene_hint), dataset)
            return with_gene_panels(dataset, file, lexicon, reply)
        except NotEmbedding as exc:
            return {"message": str(exc), "routing": {"method": "query", "op": "embedding_declined"}, "dataset_context": file}


# ───────────────────────────── computing PCA / UMAP (on C4) ─────────────────────────────

COMPUTE = re.compile(r"(?:算|计算|生成|重新|重算|重跑|跑|做|求|得到)\s*(?:一下|一遍|下)?\s*.{0,12}?(?:pca|umap|降维|主成分)|"
                     r"(?<![a-z])(?:compute|calculate|run|generate|recompute|redo|rerun|make|create)\b.{0,30}?"
                     r"\b(?:x_)?(?:pca|umap)\b")
PLOT_WORD = re.compile(r"画|绘|图|(?<![a-z])(?:plot|show|draw|visuali[sz]e|figure)(?![a-z])")
YES = re.compile(r"^(?:是|是的|好|好的|要|需要|重新(?:生成|算)?|确认|可以|行|嗯|ok|okay|yes|y|sure|please|go\s*ahead|redo|regenerate)\b"
                 r"|^(?:要|需要)重新")
NO = re.compile(r"^(?:不|否|不用|不要|不需要|算了|别|no|nope|n|don'?t|skip|keep)")


NEW_PLOT = re.compile(r"(?:(?<!重)新的?|重新画|再画一个|另画)\s*.{0,8}(?:umap|pca|主成分|降维)|"
                      r"(?<![a-z])(?:new|fresh|another|re-?computed|regenerated)\s+(?:\w+\s+){0,2}(?:umap|pca)(?![a-z])")


def _permutation(lower):
    from zmap_pca_test import wants_permutation_test

    return wants_permutation_test(lower)


WHY = re.compile(r"为什么|为啥|有什么用|干什么用|用来干|原理|是什么意思|什么意思|是什么|"
                 r"(?<![a-z])(?:why|what\s+(?:is|are|does)\s+(?:a\s+|an\s+|the\s+)?(?:umap|pca)|purpose|explain|"
                 r"what\s+for)(?![a-z])")


def asks_why(text):
    """「为什么要画 UMAP」"why do we need a umap": a question about the method, not a plot request."""
    return bool(WHY.search(normalized(text)))


def wants_new_plot(text):
    """「画一个新的 UMAP」 / "draw a new umap": compute it again (then plot), not the stored one."""
    lower = normalized(text)
    return bool(NEW_PLOT.search(lower)) and not _reference(lower) and not _permutation(lower) and not asks_why(lower)


def wants_computation(text):
    lower = normalized(text)
    return bool(COMPUTE.search(lower)) and not PLOT_WORD.search(lower) and not _permutation(lower) and not asks_why(lower)


def targets_in(text):
    lower = normalized(text)
    targets = [name for name, pattern in (("pca", r"pca|主成分"), ("umap", r"umap")) if re.search(pattern, lower)]
    return targets or ["pca", "umap"]                   # 「降维」 means both


def answer_in(text):
    lower = normalized(text).strip()
    if NO.search(lower):
        return False
    if YES.search(lower):
        return True
    return None


def _free_key(keys, base):
    if base not in keys:
        return base
    for i in [""] + list(range(2, 100)):
        candidate = f"{base}_new{i}"
        if candidate not in keys:
            return candidate
    raise NotEmbedding(T("obsm 里已经有太多同名的键。"))


def computation_plan(dataset, text):
    """{targets, outputs {pca, umap}, pca_source, existing} for a 「计算 PCA/UMAP」 request on this file."""
    keys = obsm_keys(dataset)
    targets = targets_in(text)
    existing = [key for key, target in (("X_pca", "pca"), ("X_umap", "umap")) if target in targets and key in keys]
    pca_source = None
    if targets == ["umap"]:
        if "X_pca" in keys:
            pca_source = "X_pca"
        else:
            targets = ["pca", "umap"]
    outputs = {target: _free_key(keys, f"X_{target}") for target in targets}
    params = {name: [spec["default"]] for name, spec in PARAMS.items()}
    plan = {"targets": targets, "outputs": outputs, "pca_source": pca_source, "existing": existing,
            "params": params, "keys": sorted(keys)}
    update_params(plan, text)
    return plan


# ───────────────────────────── parameters (confirmed with the user before computing) ─────────────────────────────

PARAMS = {   # name → default, allowed range, kind, words that name it (both languages), short tag for obsm keys
    "n_neighbors": {"default": 15, "range": (2, 200), "kind": int, "tag": "nn", "step": "umap",
                    "words": r"knn|k\s*近邻|n_neighbors|neighbou?rs?|近邻数?|邻居数?"},
    "n_pcs": {"default": 30, "range": (2, 100), "kind": int, "tag": "pcs", "step": "umap",
              "words": r"n_pcs|pcs|用(?:前)?几个主成分|主成分数(?=.{0,4}(?:umap|近邻))"},
    "min_dist": {"default": 0.5, "range": (0.0, 1.0), "kind": float, "tag": "md", "step": "umap",
                 "words": r"min[_\s-]?dist|最小距离"},
    "n_top_genes": {"default": 2000, "range": (200, 20000), "kind": int, "tag": "hvg", "step": "pca",
                    "words": r"n_top_genes|hvgs?|高变基因数?"},
    "n_comps": {"default": 50, "range": (2, 100), "kind": int, "tag": "comps", "step": "pca",
                "words": r"n_comps|主成分个数|主成分数|(?:pca\s*)?components?"},
}
MAX_RUNS = 9
CONFIRM = re.compile(r"^(?:确认|开始|好|好的|可以|行|对|是|是的|没问题|就这样|跑吧|算吧|ok|okay|yes|y|go|run|start|confirm|sure)\b"
                     r"|^(?:用|按)(?:默认|这些)")
CANCEL = re.compile(r"^(?:取消|算了|不用|不要|不算了|cancel|stop|no|never\s*mind)")


def _numbers(text):
    return [float(v) for v in re.findall(r"(?<![a-z_\d.])\d+(?:\.\d+)?(?![\d.])", text)]


def update_params(plan, text):
    """Read 「knn 10,15,30」「min_dist 0.1 和 0.5」「n_pcs=20」 into plan["params"]. Returns the names changed."""
    lower = normalized(text)
    found = []
    for name, spec in PARAMS.items():
        for match in re.finditer(r"(?<![a-z0-9])(?:" + spec["words"] + r")(?![a-z])", lower):
            found.append((match.start(), match.end(), name))
    found.sort()
    changed = []
    for i, (_, end, name) in enumerate(found):
        stop = found[i + 1][0] if i + 1 < len(found) else len(lower)
        values = _numbers(lower[end:stop])
        if not values:
            continue
        low, high = PARAMS[name]["range"]
        bad = [v for v in values if not low <= v <= high]
        if bad:
            raise NotEmbedding(T("{0} 的取值要在 {1}–{2} 之间（收到 {3}）。", name, low, high, "、".join(f"{v:g}" for v in bad)))
        cast = PARAMS[name]["kind"]
        plan["params"][name] = list(dict.fromkeys(cast(v) for v in values))
        changed.append(name)
    return changed


def _relevant(plan):
    steps = {"umap"} if "umap" in plan["targets"] else set()
    if not plan["pca_source"]:
        steps.add("pca")
    return [name for name, spec in PARAMS.items() if spec["step"] in steps]


def build_grid(plan):
    """One entry per parameter combination, with the obsm keys it will be saved as."""
    from itertools import product

    names = _relevant(plan)
    varying = [name for name in names if len(plan["params"][name]) > 1]
    combos = list(product(*(plan["params"][name] for name in names)))
    if len(combos) > MAX_RUNS:
        raise NotEmbedding(T("一共 {0} 组参数，超过上限 {1} 组。请减少一些取值。", len(combos), MAX_RUNS))
    keys = set(plan["keys"])
    grid, pca_keys = [], {}
    for combo in combos:
        entry = {name: PARAMS[name]["default"] for name in PARAMS}
        entry.update(dict(zip(names, combo)))
        suffix = lambda step: "".join(f"_{PARAMS[n]['tag']}{str(entry[n]).replace('.', 'p')}"
                                      for n in varying if PARAMS[n]["step"] in step)
        if "pca" in plan["targets"]:
            identity = (entry["n_top_genes"], entry["n_comps"])
            if identity not in pca_keys:
                base = plan["outputs"]["pca"]
                pca_keys[identity] = base if not suffix({"pca"}) else _free_key(keys, "X_pca" + suffix({"pca"}))
                keys.add(pca_keys[identity])
            entry["pca_key"] = pca_keys[identity]
        if plan.get("harmony"):                       # zmap_harmony: the corrected components, and the UMAP from them
            from zmap_harmony import METHODS, key_tag, method_of

            # The parameters are in the names, so rounds with different settings sit side by side in one file
            # (X_pca_harmony_theta2_lambda1, X_pca_harmony_theta4_lambda1, X_scVI_latent30_layers2, …);
            # the same settings again replace.
            names_of = METHODS[method_of(plan["harmony"])]
            tag = key_tag(plan["harmony"], entry["n_top_genes"])
            entry["harmony_key"] = names_of["key"] + tag
            umap_tag = "".join(f"_{PARAMS[n]['tag']}{_tag_value(entry[n])}" for n in names
                               if PARAMS[n]["step"] == "umap" and entry[n] != PARAMS[n]["default"])
        if "umap" in plan["targets"] and plan.get("harmony"):
            name = names_of["umap"] + tag + umap_tag
            keys.add(name)
            entry["umap_key"] = name
        elif "umap" in plan["targets"]:
            name = plan["outputs"]["umap"] if len(combos) == 1 else _free_key(keys, "X_umap" + suffix({"pca", "umap"}))
            keys.add(name)
            entry["umap_key"] = name
        grid.append(entry)
    return grid


def _tag_value(value):
    """2.0 → 2, 0.5 → 0p5 (obsm key friendly)."""
    return f"{value:g}".replace(".", "p") if isinstance(value, float) else str(value)


def params_question(plan):
    """The parameters about to be used, and how to change them (several values = several runs side by side)."""
    lines = []
    labels = {"n_neighbors": T("近邻数 knn（n_neighbors）"), "n_pcs": T("UMAP 用的主成分数（n_pcs）"),
              "min_dist": T("UMAP 最小距离（min_dist）"), "n_top_genes": T("高变基因数（n_top_genes）"),
              "n_comps": T("PCA 主成分个数（n_comps）")}
    for name in _relevant(plan):
        values = "、".join(f"{v:g}" for v in plan["params"][name])
        lines.append(f"· {labels[name]}：{values}")
    grid = build_grid(plan)
    keys = "、".join(dict.fromkeys(k for e in grid for k in (e.get("pca_key"), e.get("umap_key")) if k))
    source = T("（UMAP 用现有的 {0}）", plan["pca_source"]) if plan["pca_source"] else ""
    runs = T("共 {0} 组参数，结果存为 {1}。", len(grid), keys) if len(grid) > 1 else T("结果存为 {0}。", keys)
    return T("计算前请确认参数{0}：\n{1}\n{2}\n回复「确认」开始；要改的话直接写，例如「knn 10,15,30」或「min_dist 0.1 0.5」，写多个值会分别计算并并排显示（最多 {3} 组）；回复「取消」放弃。",
             source, "\n".join(lines), runs, MAX_RUNS)


def params_answer(plan, text):
    """("confirm" | "cancel" | "changed" | None, plan)."""
    lower = normalized(text).strip()
    if CANCEL.search(lower):
        return "cancel", plan
    changed = update_params(plan, lower)
    if changed:
        return ("confirm" if CONFIRM.search(re.sub(r".*?(?:然后|并且|and then|then)\s*", "", lower)) and
                re.search(r"然后|并且|and then|then", lower) else "changed"), plan
    if CONFIRM.search(lower):
        return "confirm", plan
    return None, plan


EXPLICIT_KEY = re.compile(r"(?<![a-z0-9])x_[a-z0-9_]+")
EXISTING = re.compile(r"现有|已有|原来|原有|旧的|文件里的|(?<![\d.])1(?![\d.])|第一|(?<![a-z])(?:existing|current|old|stored|original)(?![a-z])")
NEW = re.compile(r"重新|新的|再算|重算|生成|(?<![\d.])2(?![\d.])|第二|(?<![a-z])(?:new|recompute|regenerate|redo|again)(?![a-z])")


def wants_existing_check(text):
    """A plot request that names no obsm key in full: ask whether to plot what is there or compute it again."""
    lower = normalized(text)
    return wants_embedding(lower) and not wants_computation(lower) and not wants_new_plot(lower) and not _permutation(lower) \
        and not wants_variance(lower) and not asks_why(lower) \
        and not EXPLICIT_KEY.search(lower) and not _reference(lower)


def plot_choice_in(text):
    lower = normalized(text)
    if EXISTING.search(lower):
        return "existing"
    if NEW.search(lower):
        return "new"
    return None


def choice_question(plan):
    old = T(" 和 ").join(plan["existing"])
    new = T(" 和 ").join(plan["outputs"][t] for t in plan["targets"] if f"X_{t}" in plan["existing"])
    return T("这份文件里已经有 {0}。\n1　直接画现有的 {0}\n2　重新生成后再画（另存为 {1}，原来的保留）\n回复 1 或 2。选 1 之后，这份文件在本次对话里再画就不再问。", old, new)


def confirm_question(plan):
    old = T(" 和 ").join(plan["existing"])
    new = T(" 和 ").join(plan["outputs"][t] for t in plan["targets"] if f"X_{t}" in plan["existing"])
    return T("这份文件里已经有 {0}。需要重新生成吗？重新生成的结果会另存为 {1}，原来的保留不变。回复「是」或「不用」。", old, new)


def write_embedding(root, source, arrays, record, pending=False):
    """Copy the upload and add the new obsm keys (and uns/<pca key> with the variance ratio).
    ``pending``: kept under uploads/.unsaved until the user says 「保存」 (zmap_uploads.keep_pending)."""
    import json
    import secrets
    import shutil
    from datetime import datetime
    from tempfile import TemporaryDirectory

    import h5py
    from zmap_h5ad import child, frame_info, frame_values
    from zmap_metadata import visible_value

    stem = re.sub(r"\.h5ad$", "", source.name, flags=re.I)
    # One suffix, however many times a file has been through here (not __embedding__embedding__embedding).
    stem = re.sub(r"(?:__(?:embedding|harmony))+$", "", stem)
    kind = "harmony" if any(e.get("harmony") for e in (record.get("embedding_params") or {}).get("grid") or []) else "embedding"
    filename = f"{stem}__{kind}.h5ad"
    added = []
    with TemporaryDirectory(prefix=".embedding-", dir=root) as temporary:
        staging = Path(temporary)
        target = staging / filename
        shutil.copyfile(source, target)
        with h5py.File(target, "r+") as dataset:
            obs = child(dataset, "obs")
            n_cells, index, _ = frame_info(obs)
            names = [visible_value(v) for v in frame_values(obs, index, slice(0, n_cells))]
            order = {str(v): i for i, v in enumerate(arrays["cell_ids"])}
            if any(name not in order for name in names):
                raise NotEmbedding(T("C4 返回的坐标和文件里的细胞对不上，没有保存。"))
            rows = np.asarray([order[name] for name in names])
            obsm = dataset.require_group("obsm")
            if "encoding-type" not in obsm.attrs:
                obsm.attrs["encoding-type"], obsm.attrs["encoding-version"] = "dict", "0.1.0"
            uns = dataset.require_group("uns")
            if "encoding-type" not in uns.attrs:
                uns.attrs["encoding-type"], uns.attrs["encoding-version"] = "dict", "0.1.0"
            for name, values in arrays.items():
                if not name.startswith("obsm__"):
                    continue
                key = name[len("obsm__"):]
                if key in obsm:
                    del obsm[key]
                node = obsm.create_dataset(key, data=np.asarray(values, dtype=np.float32)[rows])
                node.attrs["encoding-type"], node.attrs["encoding-version"] = "array", "0.2.0"
                added.append(key)
                if f"varratio__{key}" in arrays:
                    group_name = key[2:] if key.startswith("X_") else key
                    if group_name in uns:
                        del uns[group_name]
                    group = uns.create_group(group_name)
                    group.attrs["encoding-type"], group.attrs["encoding-version"] = "dict", "0.1.0"
                    for field, source_name in (("variance_ratio", "varratio"), ("variance", "variance")):
                        part = group.create_dataset(field, data=np.asarray(arrays[f"{source_name}__{key}"], dtype=np.float32))
                        part.attrs["encoding-type"], part.attrs["encoding-version"] = "array", "0.2.0"
            history = json.dumps({"time": datetime.now().isoformat(timespec="seconds"), "source": source.name,
                                  "run_id": record.get("run_id"), "params": record.get("embedding_params"),
                                  "keys": added}, ensure_ascii=False)
            entries = [history]
            if "zmap_embedding_history" in uns:
                entries = [v.decode() if isinstance(v, bytes) else str(v) for v in uns["zmap_embedding_history"][...]] + entries
                del uns["zmap_embedding_history"]
            node = uns.create_dataset("zmap_embedding_history", data=np.asarray(entries, dtype=object),
                                      dtype=h5py.string_dtype())
            node.attrs["encoding-type"], node.attrs["encoding-version"] = "string-array", "0.2.0"
        upload_id = secrets.token_hex(16)
        if pending:
            from zmap_uploads import PENDING

            (root / PENDING).mkdir(exist_ok=True, mode=0o700)
            staging.rename(root / PENDING / upload_id)
        else:
            staging.rename(root / upload_id)
    return upload_id, filename, added
