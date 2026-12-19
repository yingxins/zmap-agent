"""Keep cells or genes by a threshold and save the result as a new upload (the original is never changed).

Works on the AnnData on-disk format with h5py and numpy only, so it does not need anndata installed:
    X, layers                      matrices (dense, CSR, CSC) cut along the filtered axis
    obs / var                      dataframes (plain, categorical, nullable, string columns)
    obsm / varm                    cut along their first axis when it is the filtered one
    obsp / varp                    cut along both axes when they are the filtered one
    raw                            rows follow obs; raw.var is never filtered (as in anndata)
    uns                            copied, plus a zmap_filter_history entry describing every filter
Anything aligned to the filtered axis that this module does not understand stops the write with an error
instead of producing an inconsistent file.
"""

from datetime import datetime
import json
import math
from pathlib import Path
import re
import secrets
import shutil
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from zmap_uploads import UploadError, saved_dataset
from zmap_i18n import T

OPERATORS = {"ge": (np.greater_equal, "≥"), "gt": (np.greater, ">"), "le": (np.less_equal, "≤"), "lt": (np.less, "<")}
SPARSE = {"csr_matrix": "csr", "csc_matrix": "csc"}
ROW_BLOCK = 4096


class FilterError(Exception):
    pass


# ───────────────────────────── element writers ─────────────────────────────

def _copy_attrs(source, target):
    for key, value in source.attrs.items():
        target.attrs[key] = value


def _dataset_options(source):
    options = {}
    if source.compression:
        options["compression"] = source.compression
        if source.compression_opts is not None:
            options["compression_opts"] = source.compression_opts
    if source.shuffle:
        options["shuffle"] = True
    return options


def _write_dataset(parent, name, source, rows=None, cols=None):
    """Copy a dataset, keeping only `rows` (first axis) and/or `cols` (second axis), given as index arrays."""
    if source.ndim == 0 or (rows is None and cols is None):
        parent.copy(source, name)
        return
    shape = list(source.shape)
    if rows is not None:
        shape[0] = len(rows)
    if cols is not None:
        shape[1] = len(cols)
    target = parent.create_dataset(name, shape=tuple(shape), dtype=source.dtype, **_dataset_options(source))
    _copy_attrs(source, target)
    if source.ndim == 1:
        target[...] = source[...][rows]
        return
    selected = rows if rows is not None else np.arange(source.shape[0])
    for start in range(0, len(selected), ROW_BLOCK):
        chunk = selected[start:start + ROW_BLOCK]
        if not len(chunk):
            continue
        first, last = int(chunk[0]), int(chunk[-1]) + 1
        # Read a contiguous slab when the kept rows are dense enough, otherwise let h5py pick rows.
        block = source[first:last][chunk - first] if last - first <= 4 * len(chunk) else source[chunk]
        if cols is not None:
            block = block[:, cols]
        target[start:start + len(chunk)] = block


def _sparse_subset(fmt, data, indices, indptr, shape, keep_rows, keep_cols):
    """Subset a CSR/CSC matrix with boolean masks for rows and columns (None = keep all)."""
    major_keep, minor_keep = (keep_rows, keep_cols) if fmt == "csr" else (keep_cols, keep_rows)
    n_major = len(indptr) - 1
    lengths = np.diff(indptr)
    major_of = np.repeat(np.arange(n_major), lengths)
    keep = np.ones(len(data), dtype=bool)
    if major_keep is not None:
        keep &= major_keep[major_of]
    if minor_keep is not None:
        keep &= minor_keep[indices]
    new_indices = indices[keep]
    if minor_keep is not None:
        new_indices = (np.cumsum(minor_keep) - 1)[new_indices]
    counts = np.bincount(major_of[keep], minlength=n_major)
    if major_keep is not None:
        counts = counts[major_keep]
    new_indptr = np.concatenate([[0], np.cumsum(counts)]).astype(indptr.dtype, copy=False)
    rows = int(keep_rows.sum()) if keep_rows is not None else shape[0]
    cols = int(keep_cols.sum()) if keep_cols is not None else shape[1]
    return data[keep], new_indices.astype(indices.dtype, copy=False), new_indptr, (rows, cols)


def _write_matrix(parent, name, source, keep_rows=None, keep_cols=None):
    if isinstance(source, h5py.Dataset):
        rows = np.flatnonzero(keep_rows) if keep_rows is not None else None
        cols = np.flatnonzero(keep_cols) if keep_cols is not None else None
        _write_dataset(parent, name, source, rows, cols)
        return
    fmt = SPARSE.get(_encoding(source))
    if fmt is None:
        raise FilterError(T("不认识 {0} 的矩阵格式（{1}），为避免写出不一致的文件，已停止。", source.name, _encoding(source) or T('未标注')))
    data, indices, indptr = source["data"][...], source["indices"][...], source["indptr"][...]
    shape = tuple(int(x) for x in source.attrs["shape"])
    data, indices, indptr, shape = _sparse_subset(fmt, data, indices, indptr, shape, keep_rows, keep_cols)
    target = parent.create_group(name)
    _copy_attrs(source, target)
    target.attrs["shape"] = np.asarray(shape, dtype=np.asarray(source.attrs["shape"]).dtype)
    for key, values in (("data", data), ("indices", indices), ("indptr", indptr)):
        target.create_dataset(key, data=values, dtype=source[key].dtype, **_dataset_options(source[key]))


def _write_dataframe(parent, name, source, keep, pruned=None):
    """Copy a dataframe keeping `keep` rows. Categories no longer used are dropped, as anndata does when it
    subsets; `pruned` collects {column: kept category positions} so matching uns colours can follow."""
    rows = np.flatnonzero(keep) if keep is not None else None
    target = parent.create_group(name)
    _copy_attrs(source, target)
    for key, item in source.items():
        if isinstance(item, h5py.Dataset):
            _write_dataset(target, key, item, rows)
            continue
        encoding = _encoding(item)
        group = target.create_group(key)
        _copy_attrs(item, group)
        if encoding == "categorical":
            codes = item["codes"][...]
            if rows is not None:
                codes = codes[rows]
            categories = item["categories"]
            used = np.unique(codes[codes >= 0])
            if pruned is not None and len(used) < len(categories):
                lookup = np.full(len(categories), -1, dtype=codes.dtype)
                lookup[used] = np.arange(len(used), dtype=codes.dtype)
                codes = np.where(codes >= 0, lookup[np.maximum(codes, 0)], codes).astype(codes.dtype)
                _write_dataset(group, "categories", categories, used)
                pruned[key] = (len(categories), used)
            else:
                group.copy(categories, "categories")
            options = _dataset_options(item["codes"])
            written = group.create_dataset("codes", data=codes, dtype=item["codes"].dtype, **options)
            _copy_attrs(item["codes"], written)
        elif encoding.startswith("nullable"):
            for part in item:
                _write_dataset(group, part, item[part], rows)
        else:
            raise FilterError(T("不认识表格列 {0} 的格式（{1}），已停止。", item.name, encoding or T('未标注')))


def _write_aligned(parent, name, source, keep_first, keep_second=None):
    """An element of obsm/varm (first axis aligned) or obsp/varp (both axes aligned)."""
    if isinstance(source, h5py.Group) and _encoding(source) == "dataframe":
        _write_dataframe(parent, name, source, keep_first)
    else:
        _write_matrix(parent, name, source, keep_first, keep_second)


def _encoding(node):
    value = node.attrs.get("encoding-type", "")
    return value.decode() if isinstance(value, bytes) else str(value)


def subset_h5ad(source_path, target_path, axis, keep, history_entry):
    """Write a copy of an H5AD keeping only the obs (axis='obs') or var (axis='var') rows where keep is True."""
    keep = np.asarray(keep, dtype=bool)
    obs_keep, var_keep = (keep, None) if axis == "obs" else (None, keep)
    pruned = {}
    with h5py.File(source_path, "r") as source, h5py.File(target_path, "w") as target:
        _copy_attrs(source, target)
        for key, item in source.items():
            if key in ("X",):
                _write_matrix(target, key, item, obs_keep, var_keep)
            elif key == "layers":
                group = target.create_group(key)
                _copy_attrs(item, group)
                for name, layer in item.items():
                    _write_matrix(group, name, layer, obs_keep, var_keep)
            elif key in ("obs", "var"):
                _write_dataframe(target, key, item, keep if key == axis else None, pruned)
            elif key in ("obsm", "varm", "obsp", "varp"):
                aligned = key[:3] == axis
                group = target.create_group(key)
                _copy_attrs(item, group)
                for name, element in item.items():
                    if not aligned:
                        group.copy(element, name)
                    elif key.endswith("p"):
                        _write_aligned(group, name, element, keep, keep)
                    else:
                        _write_aligned(group, name, element, keep)
            elif key == "raw":
                group = target.create_group(key)
                _copy_attrs(item, group)
                for name, element in item.items():
                    if name == "X" and axis == "obs":
                        _write_matrix(group, name, element, obs_keep, None)
                    else:
                        group.copy(element, name)     # raw.var keeps every gene, as anndata does
            elif key == "uns":
                target.copy(item, key)
            else:
                shape = getattr(item, "shape", None)
                if shape and len(shape) and shape[0] == len(keep):
                    raise FilterError(T("不认识与 {0} 对齐的元素 {1}，为避免写出不一致的文件，已停止。", axis, key))
                target.copy(item, key)
        _prune_colours(target, pruned)
        _append_history(target, history_entry)


def _prune_colours(target, pruned):
    """Keep uns['<column>_colors'] in step with categories that were dropped (scanpy matches them by position)."""
    uns = target.get("uns")
    if uns is None:
        return
    for column, (count, used) in pruned.items():
        key = f"{column}_colors"
        colours = uns.get(key)
        if isinstance(colours, h5py.Dataset) and colours.ndim == 1 and len(colours) == count:
            values, attrs, dtype = colours[...][used], dict(colours.attrs), colours.dtype
            del uns[key]
            written = uns.create_dataset(key, data=values, dtype=dtype)
            for name, value in attrs.items():
                written.attrs[name] = value


def _append_history(target, entry):
    uns = target.require_group("uns")
    if "encoding-type" not in uns.attrs:
        uns.attrs["encoding-type"], uns.attrs["encoding-version"] = "dict", "0.1.0"
    previous = []
    if "zmap_filter_history" in uns:
        previous = [v.decode() if isinstance(v, bytes) else str(v) for v in uns["zmap_filter_history"][...]]
        del uns["zmap_filter_history"]
    values = previous + [json.dumps(entry, ensure_ascii=False)]
    dataset = uns.create_dataset("zmap_filter_history", data=np.array(values, dtype=object), dtype=h5py.string_dtype())
    dataset.attrs["encoding-type"], dataset.attrs["encoding-version"] = "string-array", "0.2.0"


# ───────────────────────────── threshold → new upload ─────────────────────────────

def column_values(path, table, column):
    from zmap_h5ad import child, frame_info, frame_values

    with h5py.File(path, "r") as dataset:
        node = child(dataset, table)
        n_rows, _, fields = frame_info(node)
        if n_rows is None or column not in fields:
            raise FilterError(T("{0} 中没有 {1} 这一列。", table, column))
        raw = frame_values(node, column, slice(0, n_rows))
    try:
        values = np.asarray(raw, dtype=np.float64)
    except (TypeError, ValueError):
        raise FilterError(T("{0}.{1} 不是数值列，不能按阈值过滤。", table, column)) from None
    if values.dtype.kind not in "fiu" or values.ndim != 1:
        raise FilterError(T("{0}.{1} 不是数值列，不能按阈值过滤。", table, column))
    return values


def threshold_mask(values, op, threshold):
    compare, _ = OPERATORS[op]
    with np.errstate(invalid="ignore"):
        return compare(values, threshold) & np.isfinite(values)


def _number(value):
    return f"{value:g}" if isinstance(value, float) else str(value)


def apply_threshold(root, upload_id, table, column, op, threshold, name=None):
    """Save a filtered copy as a new upload. Returns a summary dict for the reply."""
    if table not in ("obs", "var"):
        raise FilterError(T("只能按 obs（细胞）或 var（基因）过滤。"))
    if op not in OPERATORS:
        raise FilterError(T("保留条件只能是 ≥、>、≤ 或 <。"))
    if not isinstance(threshold, (int, float)) or isinstance(threshold, bool) or not math.isfinite(threshold):
        raise FilterError(T("阈值必须是一个有限的数字。"))
    source = saved_dataset(root, upload_id)
    if not source.name.casefold().endswith(".h5ad"):
        raise FilterError(T("只有 H5AD 文件可以按阈值过滤。"))
    values = column_values(source, table, column)
    keep = threshold_mask(values, op, float(threshold))
    kept, total = int(keep.sum()), len(keep)
    missing = int((~np.isfinite(values)).sum())
    unit = T("细胞") if table == "obs" else T("基因")
    symbol = OPERATORS[op][1]
    if kept == 0:
        raise FilterError(T("按 {0}.{1} {2} {3} 会去掉全部 {4:,} 个{5}，没有保存。", table, column, symbol, _number(threshold), total, unit))
    if kept == total:
        raise FilterError(T("按 {0}.{1} {2} {3} 不会去掉任何{4}，没有保存新文件。", table, column, symbol, _number(threshold), unit))

    stem = re.sub(r"\.h5ad$", "", source.name, flags=re.I)
    tag = re.sub(r"[^\w.-]+", "_", f"{column}_{op}_{_number(threshold)}")
    filename = name or f"{stem}__{tag}.h5ad"
    if "/" in filename or "\\" in filename or not filename.casefold().endswith(".h5ad"):
        raise FilterError(T("文件名无效。"))
    entry = {"time": datetime.now().isoformat(timespec="seconds"), "source": source.name, "table": table,
             "column": column, "keep": f"{column} {symbol} {_number(threshold)}", "op": op, "threshold": threshold,
             "kept": kept, "removed": total - kept, "missing_removed": missing}
    if root.is_dir():
        free = shutil.disk_usage(root).free
        if free < source.stat().st_size * 1.2:
            raise FilterError(T("本机剩余空间不足，无法保存过滤后的文件。"))
    with TemporaryDirectory(prefix=".filter-", dir=root) as temporary:
        staging = Path(temporary)
        subset_h5ad(source, staging / filename, table, keep, entry)
        _verify(staging / filename, table, kept)
        upload_id_new = secrets.token_hex(16)
        staging.rename(root / upload_id_new)
    return {"upload_id": upload_id_new, "name": filename, "kept": kept, "total": total, "removed": total - kept,
            "missing": missing, "unit": unit, "rule": f"{table}.{column} {symbol} {_number(threshold)}",
            "source": source.name}


def _verify(path, axis, expected):
    """Re-open the written file and check that every axis-aligned element agrees on the new size."""
    from zmap_h5ad import child, frame_info, matrix_shape

    with h5py.File(path, "r") as dataset:
        n_obs = frame_info(child(dataset, "obs"))[0]
        n_var = frame_info(child(dataset, "var"))[0]
        if (n_obs if axis == "obs" else n_var) != expected:
            raise FilterError(T("写出的文件行数与预期不符，已放弃保存。"))
        for name in ["X", *(f"layers/{key}" for key in child(dataset, "layers") or [])]:
            node = dataset.get(name)
            if node is not None and matrix_shape(node) not in (None, (n_obs, n_var)):
                raise FilterError(T("写出的 {0} 形状与 obs/var 不一致，已放弃保存。", name))


def describe_result(result):
    return (T("已按 {0} 另存为新文件 {1}：保留 {2:,} / {3:,} 个{4}，去掉 {5:,} 个", result['rule'], result['name'], result['kept'], result['total'], result['unit'], result['removed'])
            + (T("（其中 {0:,} 个是缺失值）", result['missing']) if result["missing"] else "")
            + T("。原文件 {0} 没有改动；新文件已选中，过滤记录保存在 uns['zmap_filter_history']。", result['source']))


__all__ = ["FilterError", "UploadError", "apply_threshold", "describe_result", "subset_h5ad", "threshold_mask"]
