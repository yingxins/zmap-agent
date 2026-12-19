"""Filter the rows of an uploaded obs or var table and page their identifiers."""

from collections import deque
from decimal import Decimal, InvalidOperation
from numbers import Real
import operator
import re

from zmap_h5ad import PAGE_ROWS, child, frame_blocks, frame_info, missing_value, page_slice, text, view_link
from zmap_metadata import (DISPERSION_ALIASES, DOUBLET_QUERY, FIELD_ALIASES, GENE_SET_FLAGS, GROUP_ROLES, METADATA_TABLES,
                           NEGATED_FLAG, MetadataInput, MetadataRouteMissing, boolean_flag, gene_set_keys,
                           name_match, normalized, role_column, visible_value)
from zmap_i18n import T


OPERATORS = {"eq": "=", "ne": "≠", "gt": ">", "ge": "≥", "lt": "<", "le": "≤", "flag": "="}
NUMBER_OPERATORS = {"gt": operator.gt, "ge": operator.ge, "lt": operator.lt, "le": operator.le}
COMPARISONS = {
    ">=": "ge", "≥": "ge", "大于等于": "ge", "至少": "ge",
    "<=": "le", "≤": "le", "小于等于": "le", "最多": "le",
    "!=": "ne", "≠": "ne", "不等于": "ne", "不是": "ne", "is not": "ne",
    ">": "gt", "大于": "gt", "超过": "gt",
    "<": "lt", "小于": "lt", "低于": "lt",
    "==": "eq", "=": "eq", "等于": "eq", "为": "eq", "是": "eq", "is": "eq",
}
COMPARISON = re.compile(r"\s*(?:列\s*|的(?:值|数值)\s*)?("
                        + "|".join(rf"{term}\b" if term.startswith("is") else re.escape(term) for term in COMPARISONS)
                        + r")\s*(.+)$")
VALUE_END = re.compile(r"\s*(?:的(?:所有)?(?:细胞|基因|特征|行)|(?:是)?哪些|有哪些|有哪些(?:细胞|基因)|呢)(?:[？?。!！]*)$")
GROUP_LABEL = re.compile(r"(?:属于|来自|标注为|\b(?:belong(?:s)?\s+to|from|in)\b)\s*(.+)$")
GROUP_SUFFIX = re.compile(r"(?:\s*(?:处理)?组(?:里|中|内)?|\s+group)\s*$")
DOUBLET_FIELDS = ("predicted_doublets", "predicted_doublet", "is_doublet", "doublet", "doublets", "scDblFinder.class")
GENE_NAME_FIELDS = ("gene_symbol", "gene_symbols", "gene_name", "symbol", "feature_name")
GENE_ID_FIELDS = ("gene_id", "gene_ids", "ensembl_id", "feature_id")
PREVIEW_ROWS = 6


def literal_value(value):
    return VALUE_END.sub("", value.strip(" ?？。!！")).strip().strip("'\"“”‘’")


def group_filter(node, info, question):
    count, _, fields = info
    phrase = GROUP_LABEL.search(question)
    token = re.search(r"([a-z0-9_.-]+)\s*(?:组|group)\s*(?:的|细胞|cells|[?？。]|$)", question)
    label = literal_value(phrase[1]) if phrase else token[1] if token else ""
    label = GROUP_SUFFIX.sub("", label).strip()
    if not label:
        return None
    candidates = {column for pattern, aliases in GROUP_ROLES
                  if (column := role_column(fields, aliases))
                  and (pattern.search(question) or name_match(question, column))}
    if not candidates:
        candidates = {column for _, aliases in GROUP_ROLES if (column := role_column(fields, aliases))}
    found = []
    for column in sorted(candidates):
        if any(normalized(text(value)) == label for (values,) in frame_blocks(node, (column,), count)
               for value in values if not missing_value(value)):
            found.append(column)
    if len(found) > 1:
        raise MetadataInput(T("obs 中有多列包含「{0}」。请指定字段（{1}）。", label, '、'.join(found)))
    if found:
        excluded = NEGATED_FLAG.search(question) or re.search(r"不在|以外|排除|\bexcluding\b", question)
        return found[0], "ne" if excluded else "eq", label
    return None


def resolve_filter(node, info, section, question):
    count, index, fields = info
    if count is None:
        raise MetadataInput(T("这份文件的 {0} 表暂时无法读取。", section))
    # Literal column names take precedence over a translation or alias.
    candidates = [(match, field) for field in [*fields, *([index] if index else [])]
                  if (match := name_match(question, field))]
    roles = FIELD_ALIASES if section == "obs" else [(pattern, aliases) for pattern, aliases, _ in DISPERSION_ALIASES]
    candidates.extend((match, column) for pattern, aliases in roles
                      if (match := pattern.search(question)) and (column := role_column(fields, aliases)))
    explicit = []
    for match, field in candidates:
        comparison = COMPARISON.match(question[match.end():])
        if comparison and (value := literal_value(comparison[2])):
            explicit.append((match.start(), match.end(), field, COMPARISONS[comparison[1]], value))
    if explicit:
        start, end, column, op, value = min(explicit, key=lambda item: (item[0], -item[1]))
        if any(position >= end for position, *_ in explicit):
            raise MetadataInput(T("这条问题含多个筛选条件。请先指定一个字段和取值。"))
        if op in ("eq", "ne") and value in ("true", "false"):
            value = str((value == "true") == (op == "eq"))
            op = "flag"
        return column, op, value

    if section == "var":
        keys = gene_set_keys(question)
        if len(keys) == 1:
            _, aliases, _ = GENE_SET_FLAGS[keys[0]]
            column = role_column(fields, aliases)
            if column:
                return column, "flag", str(not NEGATED_FLAG.search(question))
    else:
        named = {field for _, field in candidates if field in DOUBLET_FIELDS}
        if len(named) == 1:
            return next(iter(named)), "flag", str(not NEGATED_FLAG.search(question))
        if DOUBLET_QUERY.search(question):
            flags = [field for field in DOUBLET_FIELDS if field in fields and field != "scDblFinder.class"]
            if len(flags) == 1:
                return flags[0], "flag", str(not NEGATED_FLAG.search(question))
            if len(flags) > 1:
                fields_text = "、".join(f"obs.{field}" for field in flags)
                raise MetadataInput(T("这份文件有多列 doublet 标记（{0}）。请指定要按哪一列筛选，例如「哪些细胞的 obs.{1} = True」。", fields_text, flags[0]))
        if result := group_filter(node, info, question):
            return result

    raise MetadataRouteMissing(T("请给出筛选 {0} 的字段和条件，例如「{1}.{2} = 某个值」。", section, section, fields[0])
                               if fields else T("这份文件的 {0} 暂时没有可用的注释列。", section))


def finite_number(value):
    try:
        number = Decimal(text(value))
    except InvalidOperation:
        return None
    return number if number.is_finite() else None


def predicate(op, value):
    if op == "flag":
        target = boolean_flag(value)
        if target is None:
            raise ValueError("Invalid flag")

        def matches(actual):
            state = boolean_flag(actual)
            return state == target if state is not None else None

    elif op in NUMBER_OPERATORS:
        target = finite_number(value)
        if target is None:
            raise MetadataInput(T("数值筛选需要一个有限数值，例如「var.dispersions_norm > 1」。"))
        compare = NUMBER_OPERATORS[op]

        def matches(actual):
            number = finite_number(actual)
            return compare(number, target) if number is not None else None

    else:
        target = normalized(value)
        numeric_target = finite_number(value)
        compare = operator.eq if op == "eq" else operator.ne

        def matches(actual):
            if numeric_target is not None and isinstance(actual, Real):
                number = finite_number(actual)
                return compare(number, numeric_target) if number is not None else None
            return compare(normalized(text(actual)), target)

    return matches


def matching_rows(node, info, section, column, op, value, page=0):
    count, index, fields = info
    if (count is None or section not in METADATA_TABLES or (column not in fields and column != index)
            or op not in OPERATORS or not isinstance(value, str)):
        raise ValueError("Invalid row filter")
    compare = predicate(op, value)
    gene_name = role_column(fields, GENE_NAME_FIELDS) if section == "var" else None
    gene_id = role_column(fields, GENE_ID_FIELDS) if section == "var" else None
    names = tuple(dict.fromkeys([gene_name or index or gene_id, index, gene_id, column]))
    names = tuple(name for i, name in enumerate(names) if name is not None or i == 0)
    label = T("基因名") if gene_name else T("行号") if names[0] is None else T("细胞 ID") if section == "obs" else T("特征 ID")
    column_index = names.index(column)
    first = page * PAGE_ROWS
    results = []
    tail = deque(maxlen=PAGE_ROWS)
    total = unknown = 0
    for block in frame_blocks(node, names, count):
        for row in zip(*block):
            actual = row[column_index]
            result = None if missing_value(actual) else compare(actual)
            if result is None:
                unknown += 1
            elif result:
                tail.append(row)
                if first <= total < first + PAGE_ROWS:
                    results.append(row)
                total += 1
    selection = page_slice(total, page, PAGE_ROWS)
    if first != selection.start:
        results = list(tail)[-(selection.stop - selection.start):]
    headings = [label, *names[1:]]
    shown = [[visible_value(item) if not missing_value(item) else "—" for item in row] for row in results]
    if gene_name:
        for row, display in zip(results, shown):
            if missing_value(row[0]) or row[0] in ("", b""):
                display[0] = next((display[names.index(key)] for key in (index, gene_id)
                                   if key is not None and display[names.index(key)] != "—"), display[0])
    matched_value = shown[0][column_index] if shown and op == "eq" and column_index != 0 else value
    scope = f"{section}.{column} {OPERATORS[op]} {matched_value}"
    return {"kind": "dataset_table", "headings": headings, "rows": shown,
            "row_start": selection.start, "row_total": total, "row_page": selection.start // PAGE_ROWS,
            "column_start": 0, "column_total": len(headings) - 1, "column_page": 0,
            "scope": scope, "unknown": unknown, "note": T("{0} · 按原表顺序 · 缺失或无法比较 {1:,} 行", scope, unknown)}


def row_matches_reply(node, info, file, section, column, op, value):
    table = matching_rows(node, info, section, column, op, value)
    unit = T("细胞") if section == "obs" else T("特征")
    total = table["row_total"]
    preview = table["rows"][:PREVIEW_ROWS]
    message = T("符合 {0} 的{1}有 {2:,} 个。", table['scope'], unit, total)
    if table["unknown"]:
        message += T("有 {0:,} 行缺失或无法比较。", table['unknown'])
    if preview:
        message += "\n" + (T("名称或 ID ") if total <= len(preview) else T("前 {0} 个名称或 ID ", len(preview))) + "、".join(row[0] for row in preview)
    context = {**file, "table": section, "column": column}
    if section == "var" and op == "flag" and boolean_flag(value):
        scope = [key for key, (_, aliases, _) in GENE_SET_FLAGS.items() if role_column([column], aliases)]
        if scope:
            context["gene_set"] = scope
    reply = {"message": T("{0}\n来源 {1} · {2}", message, file['name'], section), "dataset_context": context}
    if preview:
        link = view_link(T("查看完整名单（{0:,} 个{1}）", total, unit), "matches", section, column, op, value)
        reply["table"] = {**context, "kind": "match_summary", "headings": table["headings"], "rows": preview,
                          "note_link": link, "row_total": total}
    return reply


def read_matches(path, view, page):
    import h5py

    if len(view) != 5 or not all(isinstance(part, str) for part in view) or view[1] not in METADATA_TABLES:
        raise ValueError("Invalid matching row view")
    _, section, column, op, value = view
    with h5py.File(path, "r") as dataset:
        node = child(dataset, section)
        return matching_rows(node, frame_info(node), section, column, op, value, page)
