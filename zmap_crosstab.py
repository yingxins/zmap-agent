"""「ZMAP 的细胞类型和我原来的 celltype 对比」: a cross-tabulation of the file's own cell-type labels against the
ZMAP-predicted ones, as a table (each own type → its main ZMAP types) and a heatmap (rows = own types, columns =
ZMAP types, colour = share of the row), with two agreement scores (ARI, NMI).

Rows and columns are ordered so that matching types run along the diagonal. The predicted column defaults to the
thresholded ZMAP_CellType_predicted (unassigned cells are a column of their own, which the page can hide); asking
for the best guess without a threshold uses ZMAP_CellType_predicted_best.
"""

import re
from collections import Counter

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

PREDICTED = "ZMAP_CellType_predicted"
BEST = "ZMAP_CellType_predicted_best"
MAX_COLUMNS = 45
CUE = re.compile(
    r"(?:zmap|预测).{0,20}(?:细胞类型|celltype|cell\s*type|注释).{0,24}(?:对比|比较|对照|一致|对应|交叉|vs|heatmap|热图)|"
    r"(?:原来|原有|已有|现有|现在的|自己的|原始).{0,12}(?:细胞类型|celltype|cell\s*type|注释).{0,24}(?:zmap|预测)|"
    r"(?:对比|比较|对照|比对).{0,10}(?:zmap|预测).{0,20}(?:细胞类型|celltype|cell\s*type|注释)|"
    r"(?:zmap|预测).{0,20}(?:细胞类型|celltype|cell\s*type).{0,30}(?:原来|原有|已有|现有|自己的|原始)|"
    r"交叉表|混淆矩阵|热图.{0,12}(?:细胞类型|celltype)|(?:细胞类型|celltype).{0,12}热图|"
    r"(?<![a-z])(?:crosstab|cross-?tab(?:ulation)?|confusion\s+matrix|contingency)(?![a-z])|"
    r"(?:compare|comparison|match|agreement|heatmap).{0,40}(?:zmap|predicted).{0,30}(?:cell\s*types?|celltype|labels?|annotation)|"
    r"(?:my|existing|original|current)\s+(?:cell\s*types?|celltypes?|labels?|annotations?).{0,40}(?:zmap|predicted)")


class NotCrosstab(Exception):
    pass


# 「PSM 在 ZMAP 里被注释成了什么」 "what is PSM called in ZMAP": one existing label looked up in the cross-table
AS = re.compile(r"(?:被|给)?(?:注释|预测|分|标注|归|叫)(?:成|为|到)|对应(?:成|到|的是)?|"
                r"(?<![a-z])(?:annotated|labell?ed|classified|predicted|mapped)\s+(?:as|to)|called\s+in")


def wants_crosstab(text):
    lower = normalized(text)
    return bool(CUE.search(lower)) or (bool(AS.search(lower)) and bool(re.search(r"(?<![a-z0-9_])zmap(?![a-z0-9_])", lower)))


def _own_column(lexicon, text, predicted):
    """The file's own cell-type column: one named in the question, else the cell-type (or cluster) role —
    never a column this tool predicted."""
    mentions, _ = lexicon.link(normalized(text))
    named = [m.column for m in mentions if m.kind == "column" and m.table == "obs" and m.column
             and m.column not in predicted and lexicon.column("obs", m.column).kind == "category"]
    if named:
        return named[0]
    # Which columns this tool predicted is known only from their provenance (zmap_provenance); a column that came
    # with the file under a ZMAP_ name (MERFISH's ZMAP_CellType) is the file's own annotation, tried after the rest.
    for role in ("celltype", "cluster"):
        for zmap_named in (False, True):
            for column in lexicon.resolve_role(role):
                if column.kind == "category" and column.name not in predicted \
                        and column.name.startswith("ZMAP_") == zmap_named and 2 <= len(column.labels) <= 300:
                    return column.name
    return None


def _agreement(own, zmap):
    """Adjusted Rand index and normalised mutual information of two labelings (same length)."""
    _, a = np.unique(own, return_inverse=True)
    _, b = np.unique(zmap, return_inverse=True)
    table = np.zeros((a.max() + 1, b.max() + 1))
    np.add.at(table, (a, b), 1)
    n = table.sum()
    comb = lambda x: x * (x - 1) / 2
    rows, cols = table.sum(axis=1), table.sum(axis=0)
    index = comb(table).sum()
    expected = comb(rows).sum() * comb(cols).sum() / comb(n)
    maximum = (comb(rows).sum() + comb(cols).sum()) / 2
    ari = float((index - expected) / (maximum - expected)) if maximum != expected else 1.0
    p = table / n
    pr, pc = p.sum(axis=1), p.sum(axis=0)
    nz = p > 0
    mi = float((p[nz] * np.log(p[nz] / np.outer(pr, pc)[nz])).sum())
    h = lambda q: float(-(q[q > 0] * np.log(q[q > 0])).sum())
    denominator = (h(pr) + h(pc)) / 2
    nmi = mi / denominator if denominator > 0 else 1.0
    return ari, nmi


def crosstab(dataset, file, lexicon, text):
    from base64 import b64encode

    from zmap_analysis import _cell_labels
    from zmap_h5ad import child
    from zmap_provenance import provenance

    lower = normalized(text)
    best = bool(re.search(r"不加阈值|不用阈值|最可能|best|without\s+(?:the\s+)?threshold|unthresholded", lower))
    zmap_column = BEST if best and lexicon.column("obs", BEST) else PREDICTED
    if lexicon.column("obs", zmap_column) is None:
        raise NotCrosstab(T("这份文件还没有 ZMAP 预测的细胞类型（obs.{0}）。先说「用 ZMAP 注释这份数据」，再在新文件上对比。", PREDICTED))
    own_column = _own_column(lexicon, text, set(provenance(dataset)))
    if own_column is None:
        raise NotCrosstab(T("这份文件里找不到原有的细胞类型列（类别型的 celltype / cluster 列）。可以直接说列名，例如「harmony_annot 和 ZMAP 预测的细胞类型对比」。"))
    obs = child(dataset, "obs")
    n = lexicon.rows["obs"]
    own = np.asarray([str(v) for v in _cell_labels(obs, n, own_column)], dtype=object)
    zmap = np.asarray([str(v) for v in _cell_labels(obs, n, zmap_column)], dtype=object)
    keep = np.asarray([v not in ("None", "nan", "") for v in own])
    own, zmap = own[keep], zmap[keep]

    pairs = Counter(zip(own, zmap))
    own_totals = Counter(own)
    zmap_totals = Counter(zmap)
    rows = [label for label, _ in own_totals.most_common()]
    columns = [label for label, _ in zmap_totals.most_common()]
    assigned = [c for c in columns if c != "unassigned"]
    if len(assigned) > MAX_COLUMNS:          # the long tail of tiny ZMAP types goes into one column
        shown = set(assigned[:MAX_COLUMNS])
        zmap = np.asarray([z if z in shown or z == "unassigned" else T("其他") for z in zmap], dtype=object)
        pairs, zmap_totals = Counter(zip(own, zmap)), Counter(zmap)
        columns = [label for label, _ in zmap_totals.most_common()]
    matrix = np.asarray([[pairs.get((r, c), 0) for c in columns] for r in rows], dtype=np.int64)

    # Diagonal order: each own type sorted by the ZMAP column it mostly maps to; columns in order of first use.
    assigned_idx = [j for j, c in enumerate(columns) if c not in ("unassigned", T("其他"))]
    main = [max(assigned_idx, key=lambda j: matrix[i, j]) if assigned_idx and matrix[i, assigned_idx].sum() else len(columns)
            for i in range(len(rows))]
    order_rows = sorted(range(len(rows)), key=lambda i: (main[i], -matrix[i].sum()))
    seen = []
    for i in order_rows:
        if main[i] < len(columns) and main[i] not in seen:
            seen.append(main[i])
    rest = [j for j in range(len(columns)) if j not in seen and columns[j] not in ("unassigned", T("其他"))]
    tail = [j for j in range(len(columns)) if columns[j] in (T("其他"), "unassigned")]
    order_cols = seen + rest + tail
    matrix = matrix[np.ix_(order_rows, order_cols)]
    rows = [rows[i] for i in order_rows]
    columns = [columns[j] for j in order_cols]

    ari, nmi = _agreement(own[zmap != "unassigned"], zmap[zmap != "unassigned"]) if (zmap != "unassigned").sum() > 1 else (float("nan"),) * 2
    unassigned = int((zmap == "unassigned").sum())
    table_rows = []
    for i, label in enumerate(rows):
        total = int(matrix[i].sum())
        ranked = sorted(((matrix[i, j], columns[j]) for j in range(len(columns)) if columns[j] != "unassigned"), reverse=True)
        first = ranked[0] if ranked and ranked[0][0] else (0, "—")
        second = ranked[1] if len(ranked) > 1 and ranked[1][0] else (0, "—")
        lost = int(matrix[i, columns.index("unassigned")]) if "unassigned" in columns else 0
        table_rows.append([label, f"{total:,}", first[1], f"{first[0] / total:.0%}" if total else "—",
                           second[1], f"{second[0] / total:.0%}" if second[0] else "—", f"{lost / total:.0%}" if total else "—"])
    headings = [T("原有 {0}", own_column), T("细胞数"), T("最多的 ZMAP 类型"), T("占比"), T("第二多"), T("占比"), "unassigned"]

    clean = sum(1 for r in table_rows if r[3] != "—" and int(r[3].rstrip("%")) >= 70)
    mentions, _ = lexicon.link(lower)
    asked = [m.value for m in mentions if m.kind == "value" and m.column == own_column and m.value in rows]
    reading = T("行是 obs.{0}（{1} 种），列是 obs.{2}（{3} 种）；格子的颜色是这一行里分到该 ZMAP 类型的细胞比例。",
                own_column, len(rows), zmap_column, len(columns))
    lines = [T("解读：{0}", reading)]
    for label in asked[:3]:                       # the labels the question named, answered first
        row = table_rows[rows.index(label)]
        lines.append(T("{0}（{1} 个细胞）在 ZMAP 中最多被注释为 {2}（{3}），其次是 {4}（{5}）；{6} 为 unassigned。",
                       label, row[1], row[2], row[3], row[4], row[5], row[6]))
    lines += [
             T("{0} 种原有类型里，有 {1} 种的细胞 70% 以上落在同一个 ZMAP 类型。", len(rows), clean)]
    if not np.isnan(ari):
        level = T("高") if ari >= 0.6 else (T("中等") if ari >= 0.3 else T("低"))
        lines.append(T("一致性（只算有 ZMAP 类型的细胞）：ARI {0:.2f}，NMI {1:.2f}，整体一致性{2}。", ari, nmi, level))
    if unassigned:
        lines.append(T("{0:,} 个细胞（{1:.0%}）低于预测阈值，记为 unassigned；热图里可以隐藏这一列。", unassigned, unassigned / len(zmap)))
    if zmap_column == PREDICTED and lexicon.column("obs", BEST):
        lines.append(T("想看不加阈值的最可能类型，可以说「用 ZMAP 最可能的细胞类型对比」。"))
    lines.append(T("来源 {0} · obs.{1} × obs.{2}", file["name"], own_column, zmap_column))
    encode = lambda values: b64encode(np.ascontiguousarray(values, dtype=np.int32).tobytes()).decode("ascii")
    chart = {"kind": "heatmap", "title": T("{0}：原有细胞类型 × ZMAP 预测", file["name"]), "source": file["name"],
             "scope": T("{0:,} 个细胞", len(own)), "reading": reading, "rows": rows, "columns": columns,
             "counts": encode(matrix), "row_label": own_column, "column_label": zmap_column}
    table = {**file, "kind": "metadata_summary", "headings": headings, "rows": table_rows,
             "note": T("占比是这一原有类型里分到该 ZMAP 类型的细胞比例。")}
    return {"message": "\n".join(lines), "chart": chart, "table": table,
            "routing": {"method": "query", "op": "celltype_crosstab",
                        "query": {"column": own_column, "zmap_column": zmap_column, "ari": None if np.isnan(ari) else round(ari, 3)}},
            "dataset_context": {**file, "table": "obs", "column": own_column}}


def try_crosstab(root, question, context):
    import h5py

    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    if not wants_crosstab(question):
        return None
    context = context if isinstance(context, dict) else {}
    if not context.get("upload_id"):
        return None
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        try:
            from zmap_provenance import mark

            reply = crosstab(dataset, file, lexicon, question)
            query = reply["routing"]["query"]
            return mark(reply, dataset, [query["zmap_column"]])
        except NotCrosstab as exc:
            return {"message": str(exc), "routing": {"method": "query", "op": "celltype_crosstab_declined"},
                    "dataset_context": file}
