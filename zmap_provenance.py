"""Which columns and embeddings of an upload were *predicted* by this agent's jobs, not read from the original data.

Jobs that write a new upload (ZMAP annotation / projection, doublet scoring, PCA/UMAP recomputation) leave a JSON
history in uns. This module turns that history into a per-name record, so that any later answer that uses such a
column says so — e.g. grouping by ZMAP_CellType_predicted must not read like grouping by an original annotation.
"""

import json

from zmap_i18n import T

HISTORIES = {   # uns key → kind of result
    "zmap_annotation_history": "prediction",
    "zmap_doublet_history": "prediction",
    "zmap_embedding_history": "computed",
}


def _entries(dataset, key):
    node = dataset.get(f"uns/{key}")
    if node is None:
        return []
    try:
        values = node[...]
    except Exception:
        return []
    out = []
    for value in (values.tolist() if hasattr(values, "tolist") else values):
        try:
            out.append(json.loads(value.decode() if isinstance(value, bytes) else str(value)))
        except (ValueError, TypeError):
            continue
    return out if isinstance(out, list) else []


def provenance(dataset):
    """{name: record} for obs columns ("ZMAP_CellType_predicted") and obsm keys ("obsm.X_umap_new" and "X_umap_new").

    The newest record wins when a name was written more than once."""
    records = {}
    for key, kind in HISTORIES.items():
        for entry in _entries(dataset, key):
            names = entry.get("columns") or [f"obsm.{k}" for k in entry.get("keys") or []]
            for name in names:
                record = {"kind": kind, "tool": entry.get("tool") or "scanpy (PCA / UMAP)", "time": entry.get("time"),
                          "run_id": entry.get("run_id"), "params": entry.get("params"),
                          "coverage": entry.get("coverage"), "obsm": name.startswith("obsm.")}
                records[name] = record
                if name.startswith("obsm."):
                    records[name[5:]] = record
    return records


def _threshold(record):
    coverage = record.get("coverage") or {}
    for value in (coverage.values() if isinstance(coverage, dict) else []):
        if isinstance(value, dict) and value.get("threshold") is not None:
            return value["threshold"]
    return None


def describe(name, record):
    when = (record.get("time") or "")[:10]
    run = record.get("run_id")
    detail = "，".join(part for part in (when, T("C4 作业 {0}", run) if run else "") if part)
    if record["kind"] == "computed":
        return T("{0} 是本工具在 C4 上重新计算的结果（{1}，{2}），不是文件原有的嵌入。", name, record["tool"], detail)
    if record.get("obsm"):
        return T("{0} 是映射到 ZMAP UMAP 上的坐标（{1}，{2}），由模型投影得到，不是文件原有的嵌入。", name, record["tool"], detail)
    threshold = _threshold(record)
    extra = T("；概率低于 {0} 的细胞记为 unassigned", threshold) if threshold is not None and name.endswith("_predicted") and "time" not in name else ""
    return T("{0} 是模型预测值（{1}，{2}{3}），不是原始注释或测量值。", name, record["tool"], detail, extra)


def notes(dataset, names):
    """One line per used name that this agent predicted or computed, or "" when none was."""
    names = [n for n in dict.fromkeys(names) if n]
    if not names:
        return ""
    records = provenance(dataset)
    lines = [describe(n, records[n]) for n in names if n in records]
    return "\n".join(T("注意：{0}", line) for line in lines)


def mark(reply, dataset, names):
    """Append provenance notes to a reply message (in place) and record them in its routing."""
    if not isinstance(reply, dict) or not reply.get("message"):
        return reply
    text = notes(dataset, names)
    if text:
        reply["message"] = reply["message"].rstrip("\n") + "\n" + text
        routing = reply.setdefault("routing", {})
        routing["predicted"] = [n for n in dict.fromkeys(names) if n and n in provenance(dataset)]
    return reply


def is_predicted(dataset, name):
    return name in provenance(dataset)


def mark_from_routing(reply, dataset):
    """mark() with the names a reply's routing.query says it used (column, group_by, obsm, colour, filters)."""
    query = ((reply or {}).get("routing") or {}).get("query") or {}
    if not isinstance(query, dict):
        return reply
    names = [query.get(k) for k in ("column", "group_by", "obsm", "colour")]
    filters = query.get("filters")
    if isinstance(filters, dict):
        names += list(filters)
    elif isinstance(filters, list):
        names += [f.get("column") for f in filters if isinstance(f, dict)]
    return mark(reply, dataset, [n for n in names if isinstance(n, str)])
