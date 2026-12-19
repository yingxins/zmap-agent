"""Read H5AD summaries and bounded pages directly from local HDF5 data."""

from collections import Counter

import h5py
import numpy as np
from zmap_i18n import T


PAGE_ROWS = 25
PAGE_COLUMNS = 16
SPARSE_FORMATS = {"csr_matrix": "CSR", "csc_matrix": "CSC", "csr": "CSR", "csc": "CSC"}


def text(value):
    return value.decode("utf-8", errors="replace") if isinstance(value, bytes) else str(value)


def child(group, name):
    if not isinstance(group, h5py.Group) or not name or "/" in name or name == ".":
        return None
    if isinstance(group.get(name, getlink=True), h5py.HardLink):
        return group[name]
    return None


def local_array(node, dimensions):
    return (isinstance(node, h5py.Dataset) and node.ndim == dimensions
            and not node.is_virtual and not node.external)


def encoding(node):
    return text(node.attrs.get("encoding-type", node.attrs.get("h5sparse_format", "")))


def column_array(node):
    if isinstance(node, h5py.Group):
        if encoding(node) == "categorical" and local_array(child(node, "categories"), 1):
            node = child(node, "codes")
        elif local_array(child(node, "mask"), 1):
            node = child(node, "values")
    return node if local_array(node, 1) else None


def frame_info(node):
    if local_array(node, 1) and node.dtype.names:
        fields = list(node.dtype.names)
        index = next((name for name in ("_index", "index") if name in fields), None)
        return len(node), index, [name for name in fields if name != index]
    if isinstance(node, h5py.Group):
        index = text(node.attrs.get("_index", "_index"))
        values = column_array(child(node, index))
        if values is not None:
            names = map(text, node.attrs.get("column-order", list(node)))
            return len(values), index, [name for name in names if name != index]
    return None, None, []


def matrix_shape(node):
    if local_array(node, 2) and node.dtype.kind in "biuf":
        return node.shape
    if isinstance(node, h5py.Group) and encoding(node) in SPARSE_FORMATS:
        shape = tuple(node.attrs.get("shape", node.attrs.get("h5sparse_shape", ())))
        if len(shape) == 2 and all(local_array(child(node, key), 1) for key in ("data", "indices", "indptr")):
            dimensions = tuple(map(int, shape))
            if min(dimensions) >= 0:
                return dimensions
    return None


def view_link(label, *view):
    return {"label": label, "view": view}


def describe_h5ad(path):
    with h5py.File(path, "r") as dataset:
        x = child(dataset, "X")
        shape = matrix_shape(x)
        obs = frame_info(child(dataset, "obs"))
        var = frame_info(child(dataset, "var"))
        rows = []
        for axis, (count, _, _), label in zip(range(2), (obs, var), (T("细胞数"), T("特征数"))):
            if count is not None or shape is not None:
                rows.append([label, f"{(count if count is not None else shape[axis]):,}"])

        if shape and isinstance(x, h5py.Dataset):
            storage = T("稠密矩阵 · {0}", x.dtype)
        elif shape:
            storage = T("{0} 稀疏矩阵 · {1}", SPARSE_FORMATS[encoding(x)], child(x, 'data').dtype)
        else:
            storage = T("未设置") if x is None else T("HDF5 数据")
        rows.append([view_link("X", "X") if shape else "X", storage])

        for name, (count, _, fields) in (("obs", obs), ("var", var)):
            label = view_link(name, name) if count is not None else name
            summary = "、".join(fields[:8]) or T("0 项")
            if len(fields) > 8:
                summary += T("（共 {0} 项）", len(fields))
            rows.append([label, summary])

        for name in ("layers", "obsm"):
            group = child(dataset, name)
            entries = []
            if isinstance(group, h5py.Group):
                for key in group:
                    node = child(group, key)
                    can_view = matrix_shape(node) is not None or (name == "obsm" and frame_info(node)[0] is not None)
                    entries.append(view_link(key, name, key) if can_view else key)
            rows.append([name, entries or T("0 项")])
        return rows


def values_from_column(node, selection):
    values = column_array(node)
    if values is None:
        return [None] * (selection.stop - selection.start)
    part = values[selection]
    if isinstance(node, h5py.Group):
        if encoding(node) == "categorical":
            codes = np.unique(part[part >= 0])
            categories = child(node, "categories")[codes] if len(codes) else []
            labels = dict(zip(codes, categories))
            return [labels.get(code) for code in part]
        mask = child(node, "mask")[selection]
        return [None if missing else value for value, missing in zip(part, mask)]
    return part


def frame_values(node, name, selection):
    if name is None:
        return range(selection.start + 1, selection.stop + 1)
    if isinstance(node, h5py.Dataset):
        return node.fields(name)[selection]
    return values_from_column(child(node, name), selection)


def matrix_values(node, rows, columns):
    if isinstance(node, h5py.Dataset):
        return node[rows, columns]

    transposed = SPARSE_FORMATS[encoding(node)] == "CSC"
    outer, inner = (columns, rows) if transposed else (rows, columns)
    pointers = child(node, "indptr")[outer.start:outer.stop + 1]
    span = slice(int(pointers[0]), int(pointers[-1]))
    indices = child(node, "indices")[span]
    data = child(node, "data")[span]
    values = np.zeros((outer.stop - outer.start, inner.stop - inner.start), dtype=data.dtype)
    for index, (start, end) in enumerate(zip(pointers, pointers[1:])):
        segment = slice(int(start) - span.start, int(end) - span.start)
        positions = indices[segment]
        visible = (positions >= inner.start) & (positions < inner.stop)
        np.add.at(values[index], (positions[visible] - inner.start).astype(np.intp), data[segment][visible])
    return values.T if transposed else values


def page_slice(length, page, size):
    start = min(page, max(0, length - 1) // size) * size
    return slice(start, min(start + size, length))


def missing_value(value):
    return value is None or (isinstance(value, (float, np.floating)) and np.isnan(value))


def display_value(value):
    return "—" if missing_value(value) else text(value)


def frame_blocks(node, fields, row_count):
    if isinstance(node, h5py.Group):
        for field in fields:
            values = column_array(child(node, field))
            if values is None or len(values) != row_count:
                raise ValueError("Unsupported metadata column")
    for start in range(0, row_count, 16_384):
        stop = min(start + 16_384, row_count)
        columns = [frame_values(node, field, slice(start, stop)) for field in fields]
        if any(len(values) != stop - start for values in columns):
            raise ValueError("Metadata column length does not match its table")
        yield columns


def count_frame_values(node, field, row_count):
    counts = Counter()
    for (values,) in frame_blocks(node, (field,), row_count):
        for value in values:
            if not missing_value(value):
                if not isinstance(value, (str, bytes, int, float, np.integer, np.floating, np.bool_)):
                    raise ValueError("Metadata column does not contain scalar values")
                counts[value] += 1
    return counts, row_count - sum(counts.values())


def expression_totals(node, gene, require_nonnegative):
    nrows, ncols = matrix_shape(node)
    totals = np.zeros(ncols, dtype=np.float64)
    positive_cells = 0

    def check(values):
        if not np.isfinite(values).all() or (require_nonnegative and (values < 0).any()):
            raise ValueError("Invalid values for expression comparison")

    if isinstance(node, h5py.Dataset):
        block_size = max(1, 1_000_000 // max(1, ncols))
        for start in range(0, nrows, block_size):
            values = node[start:start + block_size, :]
            check(values)
            totals += values.sum(axis=0, dtype=np.float64)
            positive_cells += int(np.count_nonzero(values[:, gene] > 0))
        return totals, positive_cells

    transposed = SPARSE_FORMATS[encoding(node)] == "CSC"
    outer_size = ncols if transposed else nrows
    pointers, indices, data = (child(node, name) for name in ("indptr", "indices", "data"))
    for start in range(0, outer_size, 256):
        stop = min(start + 256, outer_size)
        offsets = pointers[start:stop + 1]
        span = slice(int(offsets[0]), int(offsets[-1]))
        positions = indices[span].astype(np.intp, copy=False)
        values = data[span]
        check(values)
        if transposed:
            bins = np.repeat(np.arange(stop - start), np.diff(offsets).astype(np.intp, copy=False))
            totals[start:stop] = np.bincount(bins, weights=values, minlength=stop - start)
            if start <= gene < stop:
                lo, hi = offsets[gene - start:gene - start + 2] - span.start
                positive_cells = int(np.unique(positions[lo:hi][values[lo:hi] > 0]).size)
        else:
            totals += np.bincount(positions, weights=values, minlength=ncols)
            hits = np.flatnonzero((positions == gene) & (values > 0)) + span.start
            positive_cells += int(np.unique(np.searchsorted(offsets[1:], hits, side="right")).size)
    return totals, positive_cells


def read_h5ad_table(path, view, page, column_page):
    if not isinstance(view, list) or not all(isinstance(part, str) for part in view):
        raise ValueError("Invalid H5AD table")
    with h5py.File(path, "r") as dataset:
        if len(view) == 1 and view[0] in ("obs", "var", "X"):
            node = child(dataset, view[0])
        elif len(view) == 2 and view[0] in ("layers", "obsm"):
            node = child(child(dataset, view[0]), view[1])
        else:
            raise ValueError("Invalid H5AD table")

        section = view[0]
        shape = matrix_shape(node)
        index_label = T("特征 ID") if section == "var" else T("细胞 ID")
        if shape:
            nrows, ncols = shape
            row_slice = page_slice(nrows, page, PAGE_ROWS)
            col_slice = page_slice(ncols, column_page, PAGE_COLUMNS)
            obs = child(dataset, "obs")
            var = child(dataset, "var")
            obs_count, obs_index, _ = frame_info(obs)
            var_count, var_index, _ = frame_info(var)
            index = obs_index if obs_count == nrows else None
            row_ids = frame_values(obs, index, row_slice)
            if section == "obsm":
                headings = [T("维度 {0}", column + 1) for column in range(col_slice.start, col_slice.stop)]
            else:
                headings = [display_value(value) for value in frame_values(var, var_index if var_count == ncols else None, col_slice)]
            values = matrix_values(node, row_slice, col_slice)
            rows = [[display_value(key), *map(display_value, row)] for key, row in zip(row_ids, values)]
        else:
            nrows, index, fields = frame_info(node)
            if nrows is None:
                raise ValueError("Unsupported H5AD table")
            ncols = len(fields)
            row_slice = page_slice(nrows, page, PAGE_ROWS)
            col_slice = page_slice(ncols, column_page, PAGE_COLUMNS)
            headings = fields[col_slice]
            columns = [frame_values(node, name, row_slice) for name in (index, *headings)]
            rows = [[display_value(value) for value in row] for row in zip(*columns)]

    return {"headings": [index_label if index is not None else T("行号"), *headings], "rows": rows, "kind": "dataset_table",
            "row_start": row_slice.start, "row_total": nrows, "row_page": row_slice.start // PAGE_ROWS,
            "column_start": col_slice.start, "column_total": ncols, "column_page": col_slice.start // PAGE_COLUMNS}
