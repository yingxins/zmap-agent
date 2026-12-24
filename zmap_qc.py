"""Remove low-quality cells and genes the scanpy way (sc.pp.filter_cells / sc.pp.filter_genes), with the thresholds
chosen by looking at the distributions first (「去掉低质量的细胞和基因」).

Four metrics are computed locally from the raw-count matrix (zmap_preprocess.inspect finds it):

    cells   n_genes_by_counts  genes with a count > 0   → filter_cells(min_genes)
            total_counts       sum of counts            → filter_cells(min_counts)
    genes   n_cells_by_counts  cells with a count > 0   → filter_genes(min_cells)
            total_counts       sum of counts            → filter_genes(min_counts)

The page draws each as a histogram (log axis) with a draggable threshold (as the ZMAP prediction threshold view does) and greys
the removed cells on the UMAP. Saving writes a new upload; the original file is never changed. As when scanpy's
filter_cells is run before filter_genes, the gene metrics are counted again on the cells that are kept.
"""

from base64 import b64encode
from datetime import datetime
from pathlib import Path
import re
import secrets
import shutil
from tempfile import TemporaryDirectory

import numpy as np

from zmap_i18n import T

WANTS = re.compile(
    r"低质量|质量差|质控|(?<![a-z])qc(?![a-z])|quality\s+control|low[\s-]*quality|filter[_\s]cells|filter[_\s]genes|"
    r"min[_\s]?genes|min[_\s]?cells|min[_\s]?counts?|"
    r"(?:去掉|去除|过滤|筛掉|删掉|filter|remove|drop)[^。.?？\n]{0,24}(?:低|少|很少|low|few|fewer|less|under|below)[^。.?？\n]{0,16}"
    r"(?:细胞|基因|cells?|genes?)", re.I)
DEFAULTS = {"min_genes": 200, "min_counts": 0, "min_cells": 3, "min_gene_counts": 0}   # scanpy's tutorial values
BLOCK = 4096


class QCError(Exception):
    pass


def wants_qc(text):
    return bool(WANTS.search(text))


def thresholds_in(text):
    """min_genes=200, 「每个细胞至少 300 个基因」, min_cells 3 …: the thresholds the message names."""
    found = {}
    patterns = {
        "min_genes": r"min[_\s]?genes\s*[=:：]?\s*(\d+)|(?:每个)?细胞(?:里)?至少\s*(\d+)\s*个基因|at\s+least\s+(\d+)\s+genes|"
                     r"cells?\s+(?:with|having)\s+(?:fewer|less)\s+than\s+(\d+)\s+genes|"
                     r"基因(?:数)?(?:少于|低于|不到|小于)\s*(\d+)\s*(?:个)?的?细胞",
        "min_counts": r"(?<!gene_)min[_\s]?counts\s*[=:：]?\s*(\d+)|(?:每个)?细胞(?:里)?至少\s*(\d+)\s*(?:个)?(?:counts?|reads|UMI)",
        "min_cells": r"min[_\s]?cells\s*[=:：]?\s*(\d+)|(?:每个)?基因(?:在)?至少\s*(\d+)\s*个细胞|in\s+at\s+least\s+(\d+)\s+cells|"
                     r"genes?\s+(?:detected|expressed|found|present)\s+in\s+(?:fewer|less)\s+than\s+(\d+)\s+cells|"
                     r"(?:在)?(?:少于|低于|不到|小于)\s*(\d+)\s*个细胞(?:里|中)?(?:检出|表达)?的基因",
        "min_gene_counts": r"gene[_\s]min[_\s]?counts\s*[=:：]?\s*(\d+)|min[_\s]?gene[_\s]?counts\s*[=:：]?\s*(\d+)",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, text, re.I)
        if match:
            found[key] = int(next(group for group in match.groups() if group))
    return found


# ───────────────────────────── the metrics ─────────────────────────────

def _encoding(node):
    value = node.attrs.get("encoding-type", "")
    return value.decode() if isinstance(value, bytes) else str(value)


def metrics(node, n_cells, n_genes, keep_cells=None):
    """(cell_counts, cell_genes, gene_counts, gene_cells) from a dense, CSR or CSC matrix, read in blocks. With
    ``keep_cells`` the gene metrics count only those cells (the cell metrics are still for every cell)."""
    import h5py

    cell_counts = np.zeros(n_cells, dtype=np.float64)
    cell_genes = np.zeros(n_cells, dtype=np.int64)
    gene_counts = np.zeros(n_genes, dtype=np.float64)
    gene_cells = np.zeros(n_genes, dtype=np.int64)
    if isinstance(node, h5py.Dataset):
        for start in range(0, n_cells, BLOCK):
            stop = min(start + BLOCK, n_cells)
            block = np.asarray(node[start:stop], dtype=np.float64)
            positive = block > 0
            cell_counts[start:stop] = block.sum(axis=1)
            cell_genes[start:stop] = positive.sum(axis=1)
            if keep_cells is not None:
                block, positive = block[keep_cells[start:stop]], positive[keep_cells[start:stop]]
            gene_counts += block.sum(axis=0)
            gene_cells += positive.sum(axis=0)
        return cell_counts, cell_genes, gene_counts, gene_cells
    encoding = _encoding(node)
    if encoding not in ("csr_matrix", "csc_matrix"):
        raise QCError(T("不认识这个矩阵的存储格式（{0}）。", encoding or "?"))
    by_cell = encoding == "csr_matrix"
    indptr = np.asarray(node["indptr"][:], dtype=np.int64)
    data, indices = node["data"], node["indices"]
    major = n_cells if by_cell else n_genes
    minor = n_genes if by_cell else n_cells
    for start in range(0, major, BLOCK):
        stop = min(start + BLOCK, major)
        a, b = indptr[start], indptr[stop]
        values = np.asarray(data[a:b], dtype=np.float64)
        minor_index = np.asarray(indices[a:b], dtype=np.int64)
        major_index = np.repeat(np.arange(start, stop), np.diff(indptr[start:stop + 1])) - start
        positive = (values > 0).astype(np.float64)
        if by_cell:                                     # rows are cells, columns genes
            cell_counts[start:stop] = np.bincount(major_index, weights=values, minlength=stop - start)
            cell_genes[start:stop] = np.bincount(major_index, weights=positive, minlength=stop - start).astype(np.int64)
            if keep_cells is not None:
                kept = keep_cells[start + major_index]
                values, positive, minor_index = values[kept], positive[kept], minor_index[kept]
            gene_counts += np.bincount(minor_index, weights=values, minlength=minor)
            gene_cells += np.bincount(minor_index, weights=positive, minlength=minor).astype(np.int64)
        else:                                           # columns stored: each block is a set of genes
            cell_counts += np.bincount(minor_index, weights=values, minlength=minor)
            cell_genes += np.bincount(minor_index, weights=positive, minlength=minor).astype(np.int64)
            if keep_cells is not None:
                kept = keep_cells[minor_index]
                values, positive, major_index = values[kept], positive[kept], major_index[kept]
            gene_counts[start:stop] = np.bincount(major_index, weights=values, minlength=stop - start)
            gene_cells[start:stop] = np.bincount(major_index, weights=positive, minlength=stop - start).astype(np.int64)
    return cell_counts, cell_genes, gene_counts, gene_cells


def count_matrix(dataset):
    """(path, node, n_cells, n_genes) of the raw counts; QCError when the file has none."""
    from zmap_h5ad import child
    from zmap_preprocess import inspect

    state = inspect(dataset)
    if not state["counts"]:
        raise QCError(T("这份文件里找不到原始 counts（X 和 layers 里都不是整数计数），所以没法按 counts 去掉低质量的细胞和基因。"))
    path = state["counts"]
    node = dataset["X"] if path == "X" else child(child(dataset, "layers"), path.split("/", 1)[1])
    if node is None:
        raise QCError(T("读不到 {0}。", path))
    return path, node, state["n_cells"], state["n_genes"]


def _b64(values, dtype=np.float32):
    return b64encode(np.ascontiguousarray(values, dtype=dtype).tobytes()).decode("ascii")


def _umap(dataset, n_cells):
    from zmap_h5ad import child

    obsm = child(dataset, "obsm")
    for key in ("X_umap", "X_umap_zmap"):
        if obsm is not None and key in obsm:
            try:
                xy = np.asarray(obsm[key][:, :2], dtype=np.float32)
            except (TypeError, ValueError, KeyError):
                continue
            if xy.shape[0] == n_cells:
                return key, xy
    return None, None


def chart(dataset, upload_id, file_name, text=""):
    """The QC view: four histograms with draggable thresholds, and the UMAP greying the removed cells."""
    path, node, n_cells, n_genes = count_matrix(dataset)
    cell_counts, cell_genes, gene_counts, gene_cells = metrics(node, n_cells, n_genes)
    start = dict(DEFAULTS, **thresholds_in(text))

    def panel(key, axis, label, values, threshold):
        return {"key": key, "axis": axis, "label": label, "threshold": int(threshold), "all_values": _b64(values),
                "median": float(np.median(values)) if len(values) else 0.0}

    result = {"kind": "qc_filter", "upload_id": upload_id, "file": file_name, "matrix": path,
              "title": T("{0} · 去掉低质量的细胞和基因", file_name), "source": T("本机计算（{0}）", path),
              "scope": T("{0:,} 个细胞 · {1:,} 个基因", n_cells, n_genes), "n_cells": n_cells, "n_genes": n_genes,
              "panels": [
                  panel("min_genes", "cells", T("每个细胞检出的基因数（n_genes_by_counts）"), cell_genes, start["min_genes"]),
                  panel("min_counts", "cells", T("每个细胞的总 counts（total_counts）"), cell_counts, start["min_counts"]),
                  panel("min_cells", "genes", T("每个基因在多少个细胞里检出（n_cells_by_counts）"), gene_cells, start["min_cells"]),
                  panel("min_gene_counts", "genes", T("每个基因的总 counts（total_counts）"), gene_counts, start["min_gene_counts"]),
              ],
              "reading": T("拖动红线或输入数字设定下限，低于下限的会去掉（横轴是 log 刻度）。基因的计数先按全部细胞算；"
                           "保存时和 scanpy 先 filter_cells 再 filter_genes 一样，会在保留的细胞上重新算。")}
    key, xy = _umap(dataset, n_cells)
    if xy is not None:
        result["linked"] = {"key": key, "x": _b64(xy[:, 0]), "y": _b64(xy[:, 1]),
                            "title": T("{0}：灰色是会去掉的细胞", key)}
    summary = {"cells_median_genes": float(np.median(cell_genes)) if n_cells else 0,
               "cells_median_counts": float(np.median(cell_counts)) if n_cells else 0,
               "genes_zero": int((gene_cells == 0).sum()), "n_cells": n_cells, "n_genes": n_genes, "matrix": path}
    return result, summary


def message(file_name, summary, start):
    return "\n".join([
        T("{0} 的质控指标（用 {1} 里的原始 counts 算的）：", file_name, summary["matrix"]),
        T("· 每个细胞检出的基因数中位数 {0:,.0f}，总 counts 中位数 {1:,.0f}", summary["cells_median_genes"], summary["cells_median_counts"]),
        T("· {0:,} 个基因在所有细胞里都没有检出", summary["genes_zero"]),
        T("下面的图里拖动红线设定下限（起始值是 scanpy 教程常用的 min_genes={0}、min_cells={1}），看会去掉多少，"
          "满意后点「另存为新的 h5ad」。原文件不会改动。", start["min_genes"], start["min_cells"]),
    ])


# ───────────────────────────── saving ─────────────────────────────

def apply(root, upload_id, thresholds):
    """Write the filtered copy as a new upload; the summary for the reply."""
    import h5py
    from zmap_filter import FilterError, _verify, subset_h5ad
    from zmap_uploads import saved_dataset

    values = {}
    for key in DEFAULTS:
        value = thresholds.get(key, 0)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or value < 0 or value != value:
            raise QCError(T("阈值必须是不小于 0 的数字。"))
        values[key] = float(value)
    source = saved_dataset(root, upload_id)
    if not source.name.casefold().endswith(".h5ad"):
        raise QCError(T("只有 H5AD 文件可以这样过滤。"))
    with h5py.File(source, "r") as dataset:
        path, node, n_cells, n_genes = count_matrix(dataset)
        cell_counts, cell_genes, _, _ = metrics(node, n_cells, n_genes)
        keep_cells = (cell_genes >= values["min_genes"]) & (cell_counts >= values["min_counts"])
        if not keep_cells.any():
            raise QCError(T("这些阈值会去掉全部 {0:,} 个细胞，没有保存。", n_cells))
        _, _, gene_counts, gene_cells = metrics(node, n_cells, n_genes, keep_cells=keep_cells)
    keep_genes = (gene_cells >= values["min_cells"]) & (gene_counts >= values["min_gene_counts"])
    if not keep_genes.any():
        raise QCError(T("这些阈值会去掉全部 {0:,} 个基因，没有保存。", n_genes))
    removed_cells, removed_genes = int((~keep_cells).sum()), int((~keep_genes).sum())
    if not removed_cells and not removed_genes:
        raise QCError(T("这些阈值不会去掉任何细胞或基因，没有保存新文件。"))
    rule = ", ".join(f"{key}={int(v) if v == int(v) else v}" for key, v in values.items())
    stem = re.sub(r"\.h5ad$", "", source.name, flags=re.I)
    filename = f"{stem}__qc.h5ad"
    entry = {"time": datetime.now().isoformat(timespec="seconds"), "source": source.name, "kind": "qc",
             "matrix": path, "thresholds": {k: v for k, v in values.items()},
             "keep": T("scanpy filter_cells / filter_genes：{0}", rule)}
    try:                                       # zmap_pitfalls: a whole cell type gone, or most cells
        from zmap_differential import obs_columns
        from zmap_pitfalls import qc_saved

        with h5py.File(source, "r") as dataset:
            pitfalls = qc_saved(obs_columns(dataset)[0], keep_cells)
    except Exception:  # noqa: BLE001 — the warnings are a help, never a reason not to save
        pitfalls = []
    if root.is_dir() and shutil.disk_usage(root).free < source.stat().st_size * 2.2:
        raise QCError(T("本机剩余空间不足，无法保存过滤后的文件。"))
    with TemporaryDirectory(prefix=".qc-", dir=root) as temporary:
        staging = Path(temporary)
        step = source
        try:
            if removed_cells:
                cells_file = staging / "cells.h5ad"
                subset_h5ad(step, cells_file, "obs", keep_cells,
                            dict(entry, table="obs", kept=int(keep_cells.sum()), removed=removed_cells))
                _verify(cells_file, "obs", int(keep_cells.sum()))
                step = cells_file
            final = staging / "out" / filename
            final.parent.mkdir()
            if removed_genes:
                subset_h5ad(step, final, "var", keep_genes,
                            dict(entry, table="var", kept=int(keep_genes.sum()), removed=removed_genes))
                _verify(final, "var", int(keep_genes.sum()))
            else:
                shutil.copyfile(step, final)
        except FilterError as exc:
            raise QCError(str(exc)) from exc
        upload_id_new = secrets.token_hex(16)
        (staging / "out").rename(root / upload_id_new)
    return {"upload_id": upload_id_new, "name": filename, "source": source.name, "rule": rule,
            "cells_kept": int(keep_cells.sum()), "cells_total": n_cells, "genes_kept": int(keep_genes.sum()),
            "genes_total": n_genes, "pitfalls": pitfalls}


def describe(result):
    return "\n".join([
        T("已另存为 {0}（原文件 {1} 没有改动）。", result["name"], result["source"]),
        T("· 细胞：保留 {0:,} / {1:,}，去掉 {2:,}", result["cells_kept"], result["cells_total"],
          result["cells_total"] - result["cells_kept"]),
        T("· 基因：保留 {0:,} / {1:,}，去掉 {2:,}", result["genes_kept"], result["genes_total"],
          result["genes_total"] - result["genes_kept"]),
        T("· 阈值：{0}", result["rule"]),
        T("新文件已经选中，可以接着做预处理（「预处理一下这个数据」）。"),
    ] + ([__import__("zmap_pitfalls").block(result["pitfalls"])] if result.get("pitfalls") else []))
