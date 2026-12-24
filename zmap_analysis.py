"""Analyses of an uploaded H5AD that need the expression matrix, run on this computer.

    differential expression   「RA 和 WT 的差异表达基因」「marker genes of each leiden cluster」
        Two-sided Wilcoxon rank-sum test per gene with tie correction (the test scanpy's rank_genes_groups
        uses), Benjamini–Hochberg FDR, log2 fold change of the normalised means. Results are saved as CSV.
    upload vs ZMAP            「把我上传的数据和 ZMAP 里 cdx4 的分布对比一下」
        One gene's mean expression per cell type in the upload, next to the ZMAP reference atlas.

Groups and columns come from the file's own labels (zmap_lexicon); numbers come only from the code here.
Only h5py and numpy are needed.
"""

from collections import Counter
import csv
import math
from pathlib import Path
import re

import numpy as np

from zmap_i18n import T
from zmap_lexicon import lexicon_for
from zmap_metadata import MetadataInput, current_upload, normalized, visible_value

EXPORTS = Path(__file__).resolve().parent / "exports"
DE_CUE = re.compile(r"差异(?:表达)?(?:基因|分析)?|(?:标记|特征|marker)\s*基因|上调|下调|"
                    r"(?<![a-z])(?:differential(?:ly)?\s+express(?:ed|ion)?|degs?|markers?(?:\s+genes?)?|"
                    r"up-?regulated|down-?regulated)(?![a-z])")
VERSUS = re.compile(r"(?<![a-z])(?:vs\.?|versus|compared\s+(?:to|with)|against)(?![a-z])|相对于?|对比|比较|和|与|跟")
COMPARE_CUE = re.compile(r"对比|比较|相比|对照|(?<![a-z])(?:compare[ds]?|comparison|versus|vs\.?|side[\s-]+by[\s-]+side)(?![a-z])")
REFERENCE_CUE = re.compile(r"参考图谱|官网|(?<![a-z0-9_])(?:zmap|reference|atlas)(?![a-z0-9_])")
STAGE = re.compile(r"(\d+(?:\.\d+)?)\s*(?:hpf|小时)")
LOCAL_LIMIT_NNZ = 60_000_000       # beyond this the matrix is too large to test comfortably on a laptop
LOCAL_LIMIT_CELLS = 300_000
MARKER_GROUPS = 40
SIGNIFICANT_FDR = 0.05
SIGNIFICANT_LOG2FC = 0.5
TABLE_ROWS = 50


class NotAnalysis(Exception):
    """Not a question for this module, or one it cannot answer exactly; the reason is shown to the user."""


# ───────────────────────────── expression matrix ─────────────────────────────

def _matrix_sources(dataset, n_cells, n_genes):
    """(path, node) candidates in order of preference; the unit is decided from the values."""
    from zmap_h5ad import child, matrix_shape

    layers = child(dataset, "layers")
    names = [f"layers/{name}" for name in ("counts", "raw_nolog", "raw_counts", "tpm_nolog")]
    found = []
    for path in names + ["X", "layers/tpm", "layers/raw"]:
        node = child(layers, path.split("/", 1)[1]) if path.startswith("layers/") else child(dataset, "X")
        if node is not None and matrix_shape(node) == (n_cells, n_genes):
            found.append((path, node))
    return found


def _sample_values(node):
    import h5py

    if isinstance(node, h5py.Dataset):
        rows = min(node.shape[0], 200)
        return np.asarray(node[:rows], dtype=np.float64).ravel()
    data = node["data"]
    return np.asarray(data[: min(len(data), 200_000)], dtype=np.float64)


def choose_matrix(dataset, n_cells, n_genes):
    """Pick the matrix to test on and how to normalise it: ("counts" | "tpm" | "log", path, node)."""
    fallback = None
    for path, node in _matrix_sources(dataset, n_cells, n_genes):
        values = _sample_values(node)
        values = values[values != 0]
        if not len(values) or (values < 0).any():
            continue
        if np.all(np.mod(values, 1) == 0):
            return "counts", path, node
        if path.endswith("tpm_nolog"):
            return "tpm", path, node
        if fallback is None and values.max() < 50:
            fallback = ("log", path, node)
    if fallback:
        return fallback
    raise NotAnalysis(T("这份文件里找不到非负的表达矩阵（计数、TPM 或对数归一化值），无法做差异分析。"))


def unit_text(kind):
    return {"counts": T("log1p(每万计数)"), "tpm": T("log1p(TPM/100)"), "log": T("文件中的对数表达值")}[kind]


def read_rows(node, rows, n_genes):
    """CSR (indptr, indices, data) of the given sorted cell rows, as float64."""
    import h5py
    from zmap_h5ad import SPARSE_FORMATS, encoding

    if isinstance(node, h5py.Dataset):
        dense = np.asarray(node[rows, :] if len(rows) < node.shape[0] else node[:], dtype=np.float64)
        mask = dense != 0
        indptr = np.concatenate([[0], np.cumsum(mask.sum(axis=1))])
        return indptr, np.nonzero(mask)[1], dense[mask]
    pointers = node["indptr"][:].astype(np.int64)
    nnz = int(pointers[-1])
    if nnz > LOCAL_LIMIT_NNZ:
        raise NotAnalysis(T("矩阵有 {0:,} 个非零值，超过本机分析的上限（{1:,}）。这么大的数据建议在 C4 上做。", nnz, LOCAL_LIMIT_NNZ))
    indices = node["indices"][:].astype(np.int64)
    data = node["data"][:].astype(np.float64)
    if SPARSE_FORMATS[encoding(node)] == "CSC":       # pointers run over genes: regroup by cell
        cells = np.repeat(np.arange(len(pointers) - 1), np.diff(pointers))
        order = np.argsort(indices, kind="stable")
        counts = np.bincount(indices, minlength=max(rows.max() + 1 if len(rows) else 0, int(indices.max(initial=-1)) + 1))
        pointers = np.concatenate([[0], np.cumsum(counts)])
        indices, data = cells[order], data[order]
    starts, stops = pointers[rows], pointers[rows + 1]
    lengths = stops - starts
    take = np.repeat(starts - np.concatenate([[0], np.cumsum(lengths)[:-1]]), lengths) + np.arange(lengths.sum())
    return np.concatenate([[0], np.cumsum(lengths)]), indices[take], data[take]


def normalise(kind, indptr, data):
    rows = np.repeat(np.arange(len(indptr) - 1), np.diff(indptr))
    if kind == "counts":
        totals = np.bincount(rows, weights=data, minlength=len(indptr) - 1)
        scale = np.divide(1e4, totals, out=np.zeros_like(totals), where=totals > 0)
        return np.log1p(data * scale[rows])
    if kind == "tpm":
        return np.log1p(data / 100.0)
    return data


# ───────────────────────────── statistics ─────────────────────────────

def _erfc(values):
    try:
        from scipy.special import erfc

        return erfc(values)
    except ImportError:
        return np.frompyfunc(math.erfc, 1, 1)(values).astype(np.float64)


def benjamini_hochberg(p):
    p = np.asarray(p, dtype=np.float64)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(p)
    out[order] = np.clip(ranked, 0, 1)
    return out


def wilcoxon(genes, values, in_a, n_genes, n_a, n_b):
    """Rank-sum test of group A against group B for every gene at once.

    genes / values / in_a describe the non-zero entries of the cells in A ∪ B (values > 0); every other
    entry is an implicit zero, and zeros form one tied group per gene. Returns (z, p, nnz_a, nnz_b,
    sum_a, sum_b) per gene; z > 0 means higher in A.
    """
    n = n_a + n_b
    order = np.lexsort((values, genes))
    g, v, a = genes[order], values[order], in_a[order]
    nnz = np.bincount(g, minlength=n_genes)
    nnz_a = np.bincount(g, weights=a, minlength=n_genes)
    zeros = n - nnz
    start = np.concatenate([[0], np.cumsum(nnz)[:-1]])
    position = np.arange(len(g)) - start[g]                       # 0-based rank among the gene's non-zeros
    new_tie = np.concatenate([[True], (g[1:] != g[:-1]) | (v[1:] != v[:-1])]) if len(g) else np.zeros(0, bool)
    tie_id = np.cumsum(new_tie) - 1
    first = np.flatnonzero(new_tie)
    tie_size = np.diff(np.concatenate([first, [len(g)]]))
    average = position[first] + (tie_size - 1) / 2.0
    ranks = average[tie_id] + 1 + zeros[g]                          # zeros occupy ranks 1 … zeros
    rank_a = np.bincount(g, weights=ranks * a, minlength=n_genes) + (n_a - nnz_a) * (zeros + 1) / 2.0
    ties = np.bincount(g[first], weights=tie_size.astype(np.float64) ** 3 - tie_size, minlength=n_genes)
    ties += zeros.astype(np.float64) ** 3 - zeros
    u = rank_a - n_a * (n_a + 1) / 2.0
    variance = n_a * n_b / 12.0 * ((n + 1) - ties / (n * (n - 1)))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(variance > 0, (u - n_a * n_b / 2.0) / np.sqrt(np.maximum(variance, 1e-300)), 0.0)
    p = _erfc(np.abs(z) / math.sqrt(2))
    sum_a = np.bincount(g, weights=np.expm1(v) * a, minlength=n_genes)
    sum_b = np.bincount(g, weights=np.expm1(v) * (1 - a), minlength=n_genes)
    return z, p, nnz_a, nnz - nnz_a, sum_a, sum_b


# ───────────────────────────── understanding the question ─────────────────────────────

def _labels_in_order(mentions):
    return [m for m in mentions if m.kind == "value" and m.table == "obs"]


def _has_label(lexicon, column, label):
    found = lexicon.column("obs", column)
    return found is not None and any(normalized(value) == normalized(label) for value in found.labels)


def parse_de(text, lexicon):
    """→ dict(column, a=[labels], b=[labels] or None for "the rest", filters, markers) or None."""
    if not DE_CUE.search(text):
        return None
    mentions, _ = lexicon.link(text)
    labels = _labels_in_order(mentions)
    named_columns = {m.column for m in mentions if m.kind == "column" and m.table == "obs"}
    by_column = {}
    for m in labels:
        owners = [m.column] + [name for table, name in m.candidates if table == "obs"]
        if len(owners) > 1:
            # A label found in several columns: the column named in the question, else the column that also
            # holds the other labels (「presomitic_meso 和 somites」 are both ZMAP_CellType labels).
            others = [o for o in labels if o is not m]
            fits = [c for c in owners if c in named_columns] or \
                [c for c in owners if others and all(_has_label(lexicon, c, o.value) for o in others)]
            if len(fits) != 1:
                raise NotAnalysis(T("标签「{0}」在多列中出现（{1}），请写明列名，例如「{2} 里 A 和 B 的差异表达」。",
                                    m.value, "、".join(owners), owners[0]))
            column = fits[0]
        else:
            column = m.column
        by_column.setdefault(column, [])
        if m.value not in by_column[column]:
            by_column[column].append(m.value)
    columns = [m for m in mentions if m.kind in ("column", "role") and m.table == "obs" and m.column]
    # The contrast column has two labels (A and B); a single label means "A against the rest".
    # Labels of other columns narrow the cells (「神经嵴里 RA 和 WT 的差异」).
    pairs = [c for c, values in by_column.items() if len(values) >= 2]
    singles = [c for c, values in by_column.items() if len(values) == 1]
    if len(pairs) > 1:
        raise NotAnalysis(T("问题里有两列各提到多个标签（{0}），请只保留要比较的那一列的两个标签。", "、".join(pairs)))
    if not pairs and len(singles) > 1:
        raise NotAnalysis(T("问题里的标签来自不同的列（{0}），不确定比较哪一列。请写成「A 和 B 的差异表达」。",
                            "、".join(f"{c}={by_column[c][0]}" for c in singles)))
    contrast = pairs[0] if pairs else (singles[0] if singles else None)
    filters = {c: values for c, values in by_column.items() if c != contrast}
    if contrast is not None:
        values = by_column[contrast]
        if len(values) > 2:
            raise NotAnalysis(T("一次只能比较两组，问题里提到了 {0} 组：{1}。", len(values), "、".join(values)))
        b = [values[1]] if len(values) == 2 else None
        column = lexicon.column("obs", contrast)
        if b is None and column is not None and len(column.labels) == 2:      # the other label, not "the rest"
            b = [next(label for label in column.labels if normalized(label) != normalized(values[0]))]
        return {"column": contrast, "a": [values[0]], "b": b, "filters": filters, "markers": False}
    named = [lexicon.column("obs", m.column) for m in columns if m.column not in filters]
    named = [c for c in named if c is not None and c.kind in ("category", "bool")]
    if len({c.name for c in named}) == 1:
        column = named[0]
        if len(column.labels) == 2:
            return {"column": column.name, "a": [column.labels[0]], "b": [column.labels[1]], "filters": filters,
                    "markers": False}
        if 2 < len(column.labels) <= MARKER_GROUPS:
            return {"column": column.name, "a": None, "b": None, "filters": filters, "markers": True}
        raise NotAnalysis(T("obs.{0} 有 {1:,} 个分组，太多了，请指定要比较的两组。", column.name, len(column.labels)))
    if len({c.name for c in named}) > 1:
        raise NotAnalysis(T("问题里提到了多列（{0}），请指明按哪一列分组。", "、".join(sorted({c.name for c in named}))))
    condition = lexicon.resolve_role("condition")
    hint = T("例如「{0} 里 A 和 B 的差异表达基因」", condition[0].name) if condition else T("例如「leiden 里 3 和 5 的差异表达基因」")
    raise NotAnalysis(T("要比较哪两组细胞？请说出分组列或两个标签，{0}。", hint))


# ───────────────────────────── differential expression ─────────────────────────────

def _cell_labels(obs, n_rows, column):
    from zmap_h5ad import frame_values, missing_value

    raw = frame_values(obs, column, slice(0, n_rows))
    return np.asarray([None if missing_value(v) else visible_value(v) for v in raw], dtype=object)


def _safe(text):
    return re.sub(r"[^\w.-]+", "_", str(text)).strip("_")[:40] or "group"


def differential_expression(dataset, file, lexicon, plan):
    from zmap_h5ad import child, frame_info, frame_values

    obs, var = child(dataset, "obs"), child(dataset, "var")
    n_cells, n_genes = lexicon.rows["obs"], lexicon.rows["var"]
    if n_cells > LOCAL_LIMIT_CELLS:
        raise NotAnalysis(T("这份文件有 {0:,} 个细胞，超过本机差异分析的上限（{1:,}）。这么大的数据建议在 C4 上做。", n_cells, LOCAL_LIMIT_CELLS))
    labels = _cell_labels(obs, n_cells, plan["column"])
    scope = np.ones(n_cells, dtype=bool)
    for column, values in plan["filters"].items():
        scope &= np.isin(_cell_labels(obs, n_cells, column), values)
    if plan.get("matrix_path"):                          # chosen in the confirmed plan (zmap_de)
        kind, path = plan["matrix_kind"], plan["matrix_path"]
        node = dataset[path]
    else:
        kind, path, node = choose_matrix(dataset, n_cells, n_genes)
    _, var_index, _ = frame_info(var)
    names = np.asarray([visible_value(v) for v in frame_values(var, var_index, slice(0, n_genes))], dtype=object) \
        if var_index else np.asarray([str(i) for i in range(n_genes)], dtype=object)
    fdr_cut, fc_cut = float(plan.get("fdr", SIGNIFICANT_FDR)), float(plan.get("log2fc", SIGNIFICANT_LOG2FC))
    table_rows = int(plan.get("top_n", TABLE_ROWS // 2)) * 2

    def contrast(mask_a, mask_b):
        rows = np.flatnonzero(mask_a | mask_b)
        indptr, genes, data = read_rows(node, rows, n_genes)
        values = normalise(kind, indptr, data)
        keep = values > 0
        cell_of = np.repeat(np.arange(len(rows)), np.diff(indptr))
        in_a = mask_a[rows][cell_of].astype(np.float64)
        n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
        z, p, nnz_a, nnz_b, sum_a, sum_b = wilcoxon(genes[keep], values[keep], in_a[keep], n_genes, n_a, n_b)
        mean_a, mean_b = sum_a / n_a, sum_b / n_b
        log2fc = np.log2((mean_a + 1e-9) / (mean_b + 1e-9))
        tested = (nnz_a + nnz_b) > 0
        fdr = np.ones(n_genes)
        fdr[tested] = benjamini_hochberg(p[tested])
        return {"z": z, "p": np.where(tested, p, 1.0), "fdr": fdr, "log2fc": log2fc, "tested": tested,
                "pct_a": nnz_a / n_a, "pct_b": nnz_b / n_b, "mean_a": mean_a, "mean_b": mean_b, "n_a": n_a, "n_b": n_b}

    scope_text = "".join(T("（只看 obs.{0} = {1}）", c, "、".join(v)) for c, v in plan["filters"].items())
    source = T("来源 {0} · {1} · Wilcoxon 秩和检验（本机）", file["name"], path)
    EXPORTS.mkdir(exist_ok=True)
    stem = _safe(Path(file["name"]).stem)

    if plan["markers"]:
        return _markers(file, plan, labels, scope, contrast, names, kind, path, scope_text, source, stem)

    a_label = plan["a"][0]
    mask_a = scope & (labels == a_label)
    if plan["b"]:
        b_label = plan["b"][0]
        mask_b = scope & (labels == b_label)
    else:
        b_label = T("其余细胞")
        mask_b = scope & (labels != a_label) & np.asarray([value is not None for value in labels])
    for label, mask in ((a_label, mask_a), (b_label, mask_b)):
        if mask.sum() < 3:
            raise NotAnalysis(T("「{0}」只有 {1:,} 个细胞，太少，无法做检验（每组至少 3 个）。", label, int(mask.sum())))
    result = contrast(mask_a, mask_b)
    tested = np.flatnonzero(result["tested"])
    significant = tested[(result["fdr"][tested] < fdr_cut) & (np.abs(result["log2fc"][tested]) >= fc_cut)]
    up = significant[result["log2fc"][significant] > 0]
    down = significant[result["log2fc"][significant] < 0]
    by_strength = lambda genes: genes[np.lexsort((-np.abs(result["z"][genes]), result["fdr"][genes]))]
    up, down = by_strength(up), by_strength(down)

    within = "".join(f"__in_{_safe('_'.join(values))}" for values in plan["filters"].values())
    csv_path = EXPORTS / f"{stem}__DE_{_safe(a_label)}_vs_{_safe(b_label)}{within}.csv"
    _write_csv(csv_path, names, result, tested, None)
    reading = T("在 obs.{0} 中比较 {1}（{2:,} 个细胞）和 {3}（{4:,} 个细胞）{5}，对 {6:,} 个有表达的基因做 Wilcoxon 秩和检验，表达值用 {7}。",
                plan["column"], a_label, result["n_a"], b_label, result["n_b"], scope_text, len(tested), unit_text(kind))
    lead = T("解读：{0}", reading)
    summary = T("FDR < {0} 且 |log2FC| ≥ {1} 的基因：{2} 中上调 {3:,} 个，下调 {4:,} 个。",
                fdr_cut, fc_cut, a_label, len(up), len(down)).strip()
    if len(up):
        summary += "\n· " + T("最显著的上调基因：{0}。", "、".join(names[up[:5]])).strip()
    if len(down):
        summary += "\n· " + T("最显著的下调基因：{0}。", "、".join(names[down[:5]])).strip()
    from zmap_pitfalls import block, de_result

    warnings = block(de_result(len(up), len(down), len(tested), float(result["p"][tested].min()) if len(tested) else None,
                               "wilcoxon", replicates=bool(plan.get("sample_key"))))
    if warnings:
        summary += "\n" + warnings
    saved = "\n" + T("完整结果（{0:,} 个基因）已保存到 {1}。", len(tested), _shown_path(csv_path)).strip()
    top = np.concatenate([up[:table_rows // 2], down[:table_rows // 2]])
    if not len(top):
        top = tested[np.argsort(result["p"][tested])[:table_rows]]
    rows = [[names[i], f"{result['log2fc'][i]:+.2f}", f"{result['pct_a'][i]:.0%}", f"{result['pct_b'][i]:.0%}",
             f"{result['p'][i]:.2g}", f"{result['fdr'][i]:.2g}"] for i in top]
    table = {**file, "kind": "metadata_summary",
             "headings": [T("基因"), "log2FC", T("{0} 检出", a_label), T("{0} 检出", b_label), "p", "FDR"], "rows": rows,
             "note": T("按 FDR 排序，上调和下调各列出前 {0} 个；正的 log2FC 表示在 {1} 中更高。", table_rows // 2, a_label)}
    chart = _volcano(file, names, result, tested, a_label, b_label, reading)
    chart.update(fdr_cutoff=fdr_cut, log2fc_cutoff=fc_cut)
    options = None
    if plan.get("plots"):
        from zmap_de import wilcoxon_charts

        options = wilcoxon_charts(dict(node=node, kind=kind, n_genes=n_genes, names=names, result=result, tested=tested,
                                       up=up, down=down, masks=(mask_a, mask_b), labels=(a_label, b_label),
                                       file=file, reading=reading, volcano=chart, fdr=fdr_cut, log2fc=fc_cut,
                                       top_n=table_rows // 2), plan["plots"])
        chart = options[0]["chart"] if options else chart
    hint = ""
    if plan["b"] and not plan["filters"]:
        from zmap_differential import replicates_hint

        hint = replicates_hint(dataset, plan["column"], (a_label, b_label))
    hint = f"\n{hint}" if hint else ""
    # several plots: the page shows them as buttons when there is no single "chart"
    shown = {"plot_options": options, "plot_start": 0} if options and len(options) > 1 else {"chart": chart}
    return {"message": f"{lead}\n{summary}{saved}{hint}\n{source}", "table": table, **shown,
            "routing": {"method": "query", "op": "differential_expression",
                        "query": {"column": plan["column"], "a": a_label, "b": b_label, "filters": plan["filters"],
                                  "matrix": path, "normalisation": kind}},
            "export": str(csv_path), "dataset_context": {**file, "table": "obs", "column": plan["column"]}}


def _markers(file, plan, labels, scope, contrast, names, kind, path, scope_text, source, stem):
    groups = [g for g, _ in Counter(labels[scope & np.asarray([v is not None for v in labels])]).most_common()]
    rows, per_group, top_genes = [], [], {}
    csv_path = EXPORTS / f"{stem}__markers_{_safe(plan['column'])}.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["group", "gene", "log2fc", "pct_in_group", "pct_rest", "mean_in_group", "mean_rest", "z", "pval", "fdr"])
        for group in groups:
            mask_a = scope & (labels == group)
            mask_b = scope & (labels != group) & np.asarray([v is not None for v in labels])
            if mask_a.sum() < 3 or mask_b.sum() < 3:
                continue
            result = contrast(mask_a, mask_b)
            tested = np.flatnonzero(result["tested"])
            hits = tested[(result["fdr"][tested] < SIGNIFICANT_FDR) & (result["log2fc"][tested] >= SIGNIFICANT_LOG2FC)]
            hits = hits[np.lexsort((-result["z"][hits], result["fdr"][hits]))]
            top_genes[group] = list(names[hits[:5]])
            per_group.append((group, int(mask_a.sum()), len(hits)))
            rows.append([group, f"{int(mask_a.sum()):,}", f"{len(hits):,}", "、".join(names[hits[:8]]) or "—"])
            for i in tested[np.argsort(result["p"][tested])]:
                writer.writerow([group, names[i], f"{result['log2fc'][i]:.4f}", f"{result['pct_a'][i]:.4f}",
                                 f"{result['pct_b'][i]:.4f}", f"{result['mean_a'][i]:.4g}", f"{result['mean_b'][i]:.4g}",
                                 f"{result['z'][i]:.4f}", f"{result['p'][i]:.3g}", f"{result['fdr'][i]:.3g}"])
    reading = T("对 obs.{0} 的 {1} 个分组{2}，逐组和其余细胞做 Wilcoxon 秩和检验（标记基因），表达值用 {3}。",
                plan["column"], len(per_group), scope_text, unit_text(kind))
    preview = "；".join(T("{0}：{1}", g, "、".join(top_genes[g][:3]) or "—") for g, _, _ in per_group[:4])
    message = T("解读：{0}\n标记基因指 FDR < {1} 且在该组中更高（log2FC ≥ {2}）的基因。{3}{4}完整结果已保存到 {5}。",
                reading, SIGNIFICANT_FDR, SIGNIFICANT_LOG2FC, preview, T("；其余见表格。") if len(per_group) > 4 else "。", _shown_path(csv_path))
    from zmap_pitfalls import block, markers as marker_pitfalls

    warnings = block(marker_pitfalls(plan["column"], per_group))
    if warnings:
        message += "\n" + warnings
    table = {**file, "kind": "metadata_summary",
             "headings": [plan["column"], T("细胞数"), T("标记基因数"), T("最显著的标记基因")], "rows": rows}
    return {"message": f"{message}\n{source}", "table": table,
            "routing": {"method": "query", "op": "marker_genes", "query": {"column": plan["column"], "filters": plan["filters"],
                                                                          "matrix": path, "normalisation": kind}},
            "export": str(csv_path), "dataset_context": {**file, "table": "obs", "column": plan["column"]}}


def _write_csv(path, names, result, tested, group):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["gene", "log2fc", "pct_a", "pct_b", "mean_a", "mean_b", "z", "pval", "fdr"])
        for i in tested[np.argsort(result["p"][tested])]:
            writer.writerow([names[i], f"{result['log2fc'][i]:.4f}", f"{result['pct_a'][i]:.4f}", f"{result['pct_b'][i]:.4f}",
                             f"{result['mean_a'][i]:.4g}", f"{result['mean_b'][i]:.4g}", f"{result['z'][i]:.4f}",
                             f"{result['p'][i]:.3g}", f"{result['fdr'][i]:.3g}"])


def _shown_path(path):
    try:
        return str(path.relative_to(Path(__file__).resolve().parent))
    except ValueError:
        return str(path)


def _volcano(file, names, result, tested, a_label, b_label, reading):
    from base64 import b64encode

    def encode(array):
        return b64encode(np.ascontiguousarray(array, dtype=np.float32).tobytes()).decode("ascii")

    fdr = np.maximum(result["fdr"][tested], 1e-300)
    return {"kind": "volcano", "title": T("{0} 相对 {1} 的差异表达", a_label, b_label), "source": file["name"],
            "scope": T("{0:,} 个基因", len(tested)), "reading": reading, "a": a_label, "b": b_label,
            "genes": list(names[tested]), "log2fc": encode(np.clip(result["log2fc"][tested], -12, 12)),
            "neglog10_fdr": encode(-np.log10(fdr)), "pct_a": encode(result["pct_a"][tested]),
            "pct_b": encode(result["pct_b"][tested]), "fdr_cutoff": SIGNIFICANT_FDR, "log2fc_cutoff": SIGNIFICANT_LOG2FC}


# ───────────────────────────── upload vs ZMAP ─────────────────────────────

def wants_reference_comparison(text):
    return bool(COMPARE_CUE.search(text) and REFERENCE_CUE.search(text))


def _key(label):
    return re.sub(r"[\s_.-]+", "_", normalized(label)).strip("_")


def match_cell_types(upload_labels, reference_labels):
    """{upload label: (reference label, "exact" | "approx")}: exact after normalising case and separators,
    otherwise one reference name whose words start with all words of the upload name (or the reverse)."""
    reference = {_key(label): label for label in reference_labels}
    matched = {}
    for label in upload_labels:
        key = _key(label)
        if key in reference:
            matched[label] = (reference[key], "exact")
            continue
        words = key.split("_")
        options = [ref for ref_key, ref in reference.items()
                   if ref_key.split("_")[:len(words)] == words or words[:len(ref_key.split("_"))] == ref_key.split("_")]
        if len(options) == 1:
            matched[label] = (options[0], "approx")
    return matched


def _cell_type_column(lexicon, mentions, reference_labels):
    named = [lexicon.column("obs", m.column) for m in mentions if m.kind == "column" and m.table == "obs"]
    named = [c for c in named if c is not None and c.kind == "category"]
    if named:
        return named[0]
    candidates = [c for c in lexicon.columns.get("obs", {}).values() if c.kind == "category" and 2 <= len(c.labels) <= 200]
    best = max(candidates, key=lambda c: (sum(1 for _, (_, how) in match_cell_types(c.labels, reference_labels).items()
                                              if how == "exact"), len(match_cell_types(c.labels, reference_labels))),
               default=None)
    if best is not None and match_cell_types(best.labels, reference_labels):
        return best
    role = lexicon.resolve_role("celltype")
    if role:
        return role[0]
    raise NotAnalysis(T("这份文件的 obs 里没有找到细胞类型列，无法按细胞类型和 ZMAP 对比。"))


def _stages(text, lexicon, dataset, file, reference_hours):
    """ZMAP stages to compare against: named in the question, else the file's stage column, else its name."""
    named = [float(h) for h in STAGE.findall(text)]
    if named:
        return named, T("问题里指定的阶段")
    if reference_hours is None:
        return [], T("全部阶段")
    hours = {float(h) for h in reference_hours}
    from zmap_h5ad import child, frame_info

    obs = child(dataset, "obs")
    n_rows, _, _ = frame_info(obs)
    for column in lexicon.resolve_role("stage"):
        values = set()
        for label in column.labels:
            match = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:hpf)?\s*", label)
            if not match:
                values = None
                break
            values.add(float(match[1]))
        if values and values <= hours:
            return sorted(values), T("文件 obs.{0} 中的阶段", column.name)
    named = [float(h) for h in STAGE.findall(normalized(file["name"]))]
    if named and set(named) <= hours:
        return named, T("文件名中的阶段")
    return [], T("全部阶段")


def compare_with_reference(dataset, file, lexicon, text, gene, portal):
    """portal(scope) → zmap_portal.query result (or {"state": "blocked", "message": …})."""
    if gene not in lexicon.genes:
        raise NotAnalysis(T("{0} 不在这份文件的 var 中，无法和 ZMAP 对比。", gene))
    mentions, _ = lexicon.link(text)
    try:
        from zmap_portal import reference

        hours = reference()[0]["timepoints"]
    except Exception:          # no local portal index: only stages named in the question can be used
        hours = None
    stages, stage_origin = _stages(text, lexicon, dataset, file, hours)
    stage_names = [f"{h:g}hpf" for h in stages]
    reference_result = portal({"gene": gene, "stages": stage_names, "cell_type": None})
    if reference_result.get("state") != "completed":
        raise NotAnalysis(reference_result.get("message") or T("ZMAP 参考图谱暂时无法读取。"))
    reference_rows = {row["cell_type"]: row for row in reference_result.get("expression_by_cell_type", [])}
    column = _cell_type_column(lexicon, mentions, list(reference_rows))

    n_cells, n_genes = lexicon.rows["obs"], lexicon.rows["var"]
    kind, path, node = choose_matrix(dataset, n_cells, n_genes)
    position = lexicon.genes[gene]
    if kind == "counts":
        indptr, _, data = read_rows(node, np.arange(n_cells), n_genes)
        totals = np.bincount(np.repeat(np.arange(n_cells), np.diff(indptr)), weights=data, minlength=n_cells)
        raw = _column_of(node, position, n_cells)
        values = np.log1p(np.divide(raw * 1e4, totals, out=np.zeros(n_cells), where=totals > 0))
    elif kind == "tpm":
        values = np.log1p(_column_of(node, position, n_cells) / 100.0)
    else:
        values = _column_of(node, position, n_cells)
    from zmap_h5ad import child

    labels = _cell_labels(child(dataset, "obs"), n_cells, column.name)
    matched = match_cell_types([l for l in column.labels], list(reference_rows))
    rows, pairs, unmatched = [], [], []
    for label, count in Counter(l for l in labels if l is not None).most_common():
        mask = labels == label
        mean, detected = float(values[mask].mean()), float((values[mask] > 0).mean())
        if label in matched:
            ref_label, how = matched[label]
            ref_row = reference_rows[ref_label]
            pairs.append((label, ref_label, how, mean, detected, int(mask.sum()), ref_row["mean_display_log_tpm"], ref_row["n_cells"]))
        else:
            unmatched.append(label)
    side = _side_by_side(dataset, lexicon, file, gene, values, unit_text(kind), stage_names, labels, column.name,
                         reference_rows)
    if len(pairs) < 2:
        text = T("obs.{0} 的细胞类型名称和 ZMAP 的细胞类型几乎对不上（只匹配到 {1} 个），无法逐类对比。可以选一列使用 ZMAP 命名的细胞类型，或者先单独查看两边。", column.name, len(pairs))
        if side is None:
            raise NotAnalysis(text)
        return {"message": text + "\n" + T("下面是两边 UMAP 上的表达并排图。") + "\n" + side["explanation"], "chart": side,
                "routing": {"method": "query", "op": "compare_reference", "query": {"gene": gene, "column": column.name,
                                                                               "stages": stage_names, "matrix": path}},
                "dataset_context": {**file, "table": "obs", "column": column.name, "gene": gene}}
    pairs.sort(key=lambda p: -p[6])
    upload_rank = _ranks([p[3] for p in pairs])
    reference_rank = _ranks([p[6] for p in pairs])
    rho = float(np.corrcoef(upload_rank, reference_rank)[0, 1]) if len(pairs) > 2 else float("nan")
    approx = [p for p in pairs if p[2] == "approx"]
    stage_text = "、".join(stage_names) if stage_names else T("全部阶段")
    reading = T("对比 {0}：上传文件按 obs.{1} 分组的平均表达（{2}），和 ZMAP 参考图谱在 {3}（{4}）各细胞类型的官网显示值（log(TPM)）。",
                gene, column.name, unit_text(kind), stage_text, stage_origin)
    top_upload = sorted(pairs, key=lambda p: -p[3])[:3]
    overlap = T("两边都有的细胞类型 {0} 个", len(pairs)) + (T("（其中 {0} 个按名称近似匹配）", len(approx)) if approx else "")
    overlap += T("；上传文件里另有 {0} 个没有对应。", len(unmatched)) if unmatched else "。"
    lines = [overlap, T("上传数据中最高：{0}；ZMAP 中最高：{1}。", "、".join(p[0] for p in top_upload), "、".join(p[1] for p in pairs[:3]))]
    if not math.isnan(rho):
        agreement = T("一致性较高") if rho >= 0.6 else (T("部分一致") if rho >= 0.3 else T("一致性较低"))
        lines.append(T("按细胞类型排序的 Spearman 相关为 {0:.2f}（{1}）。两边的数值单位和测量方式不同，比较的是相对高低，不是绝对值。", rho, agreement))
    table = {**file, "kind": "metadata_summary",
             "headings": [T("上传文件 {0}", column.name), T("ZMAP 细胞类型"), T("上传 平均"), T("上传 检出"), T("ZMAP 显示值")],
             "rows": [[p[0], p[1] + (" ≈" if p[2] == "approx" else ""), f"{p[3]:.3g}", f"{p[4]:.0%}", f"{p[6]:.2f}"] for p in pairs],
             "note": (T("≈ 表示按名称近似匹配。") if approx else "") + (T("没有对应的上传细胞类型：{0}。", "、".join(unmatched[:12]) + ("…" if len(unmatched) > 12 else "")) if unmatched else "")}
    chart = {"kind": "comparison", "title": T("{0}：上传数据和 ZMAP 参考图谱", gene), "source": file["name"],
             "scope": T("{0} 个细胞类型 · ZMAP {1}", len(pairs), stage_text), "reading": reading,
             "types": [p[0] if p[0] == p[1] else f"{p[0]} / {p[1]}" for p in pairs],
             "upload": [round(p[3], 4) for p in pairs], "detected": [round(p[4], 4) for p in pairs],
             "upload_cells": [p[5] for p in pairs], "reference": [round(p[6], 3) for p in pairs],
             "reference_cells": [p[7] for p in pairs], "upload_label": T("上传数据 · {0}", unit_text(kind)),
             "reference_label": T("ZMAP · 官网显示值 log(TPM)")}
    source = T("来源 {0} · {1} · obs.{2}；ZMAP 参考图谱（官网着色估算值）", file["name"], path, column.name)
    extra = {"chart": chart}
    if side is not None:
        side["explanation"] += "\n" + "".join(lines)
        extra = {"plot_options": [{"label": T("UMAP 并排：上传数据 | ZMAP"), "chart": side},
                                  {"label": T("按细胞类型对比"), "chart": chart}], "plot_start": 0}
    return {"message": T("解读：{0}\n{1}\n{2}", reading, "".join(lines), source), "table": table, **extra,
            "routing": {"method": "query", "op": "compare_reference",
                        "query": {"gene": gene, "column": column.name, "stages": stage_names, "matrix": path}},
            "dataset_context": {**file, "table": "obs", "column": column.name, "gene": gene}}


def _side_by_side(dataset, lexicon, file, gene, values, unit, stage_names, labels, column, reference_rows):
    """Left: the gene on the upload's own UMAP; right: the ZMAP UMAP (loaded by the page); and words for both."""
    from base64 import b64encode

    from zmap_embedding import _read_columns, obsm_keys
    from zmap_h5ad import child

    keys = obsm_keys(dataset)
    key = "X_umap" if "X_umap" in keys else next((k for k in keys if "umap" in k.casefold() and k != "X_umap_zmap"), None) \
        or ("X_umap_zmap" if "X_umap_zmap" in keys else None)
    if key is None:
        return None
    n = len(values)
    x, y = _read_columns(child(dataset, "obsm")[key], [0, 1], np.arange(n))
    encode = lambda v: b64encode(np.ascontiguousarray(v, dtype=np.float32).tobytes()).decode("ascii")
    detected = int((values > 0).sum())
    groups = {}
    for label in set(l for l in labels if l is not None):
        mask = labels == label
        groups[label] = float(values[mask].mean())
    top = sorted(groups, key=lambda g: -groups[g])[:3]
    stage_text = "、".join(stage_names) if stage_names else T("全部阶段")
    ref_top = sorted(reference_rows, key=lambda r: -reference_rows[r]["mean_display_log_tpm"])[:3]
    explanation = T("左：{0} 的 obsm.{1}，颜色是 {2} 的 {3}；{4:,}/{5:,} 个细胞检出（{6:.0%}），按 obs.{7} 平均最高的是 {8}。",
                    file["name"], key, gene, unit, detected, n, detected / max(n, 1), column, "、".join(top) or T("无"))
    explanation += "\n" + T("右：ZMAP 参考图谱 {0} 的官网 UMAP，颜色是官网显示的表达量 log(TPM)；ZMAP 中最高的细胞类型是 {1}。",
                             stage_text, "、".join(ref_top) or T("无"))
    return {"kind": "gene_compare", "title": T("{0}：上传数据 UMAP | ZMAP UMAP", gene), "source": file["name"],
            "scope": T("{0:,} 个细胞 · ZMAP {1}", n, stage_text), "gene": gene, "key": key,
            "x": encode(x), "y": encode(y), "values": encode(values), "unit": unit,
            "left_title": T("上传数据 · obsm.{0}", key), "right_title": T("ZMAP · {0}", stage_text),
            "zmap_request": {"gene": gene, "stages": stage_names, "cell_type": None}, "explanation": explanation,
            "reading": T("左右两边单位不同（左边是归一化计数，右边是官网的 log(TPM)），比较的是表达落在哪些细胞群，不是绝对值。")}


def _column_of(node, position, n_cells):
    import h5py
    from zmap_h5ad import SPARSE_FORMATS, encoding

    if isinstance(node, h5py.Dataset):
        return np.asarray(node[:, position], dtype=np.float64)
    pointers = node["indptr"][:]
    if SPARSE_FORMATS[encoding(node)] == "CSC":
        out = np.zeros(n_cells)
        start, stop = int(pointers[position]), int(pointers[position + 1])
        out[node["indices"][start:stop]] = node["data"][start:stop]
        return out
    indices = node["indices"][:]
    hits = np.flatnonzero(indices == position)
    out = np.zeros(n_cells)
    out[np.searchsorted(pointers, hits, side="right") - 1] = node["data"][:][hits]
    return out


def _ranks(values):
    order = np.argsort(values)
    ranks = np.empty(len(values))
    ranks[order] = np.arange(len(values))
    return ranks


# ───────────────────────────── entry point ─────────────────────────────

def try_analysis(root, question, context, portal=None, reference_gene=None):
    """Answer a differential-expression or upload-vs-ZMAP question about the selected upload.

    Returns a reply, or None when the question is not one of these. A question that is one of these but
    cannot be answered exactly gets a reply that says why (never a guess)."""
    import h5py

    text = normalized(question)
    de = bool(DE_CUE.search(text))
    compare = wants_reference_comparison(text) and portal is not None
    if not (de or compare):
        return None
    context = context if isinstance(context, dict) else {}
    try:
        path, file = current_upload(root, text, context)
    except (MetadataInput, OSError):
        return None
    # Only for a file the page has selected or the question names, never a guessed one.
    if not file["name"].casefold().endswith(".h5ad") or not (
            context.get("upload_id") == file["upload_id"] or normalized(file["name"]) in text):
        return None
    text = text.replace(normalized(file["name"]), " ")
    from zmap_provenance import mark_from_routing

    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        try:
            if compare:
                mentions, _ = lexicon.link(text)
                genes = [m.value for m in mentions if m.kind == "gene"] or ([normalized(reference_gene)] if reference_gene else [])
                if not genes:
                    if not de:
                        raise NotAnalysis(T("要对比哪个基因？例如「把上传数据和 ZMAP 里 cdx4 的表达对比一下」。"))
                else:
                    return mark_from_routing(compare_with_reference(dataset, file, lexicon, text, genes[0], portal), dataset)
            plan = parse_de(text, lexicon)
            if plan is None:
                return None
            return mark_from_routing(differential_expression(dataset, file, lexicon, plan), dataset)
        except NotAnalysis as exc:
            return {"message": str(exc), "routing": {"method": "query", "op": "analysis_declined"},
                    "dataset_context": {**file}}
        except (OSError, KeyError, ValueError, TypeError, IndexError, MemoryError) as exc:
            return {"message": T("本机分析没有完成（{0}）。原文件没有改动。", type(exc).__name__),
                    "routing": {"method": "query", "op": "analysis_failed"}, "dataset_context": {**file}}
