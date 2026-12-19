"""「用 ZMAP 注释这份数据」: label transfer of the selected upload with zmap-tools on C4.

    plan     hash the file, ask C4 for the run record (nothing is sent or started yet)
    submit   send the H5AD to C4 once (skipped when C4 already has the same bytes), sbatch the worker
    result   fetch the per-cell predictions and write them into a NEW upload; the original file is never changed

C4 is reached only through the callables passed in (zmap_dialog wires ssh), so tests and the eval can stub it.
"""

from collections import Counter
import base64
from datetime import datetime
import gzip
from hashlib import sha256
import io
import csv
import json
from pathlib import Path
import re
import secrets
import shutil
from tempfile import TemporaryDirectory

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

PROGRAM = Path(__file__).resolve().parent / "zmap_annotate_c4.py"
RUN_ID = re.compile(r"annot-[0-9a-f]{24}")
CUE = re.compile(r"(?:用|拿|通过|基于)\s*zmap\s*(?:来|去)?\s*(?:注释|标注|预测|鉴定|annotate)|"
                 r"(?:注释|标注|预测)\s*(?:一下)?\s*(?:这份|当前|我的|上传的?)?\s*(?:数据|文件|细胞)?\s*(?:的)?\s*(?:细胞类型)?\s*(?:用|按|based on|with)?\s*zmap|"
                 r"zmap\s*(?:注释|标注|label\s*transfer)|label\s*transfer|"
                 r"(?<![a-z])annotate\b.{0,40}\bzmap\b|\bzmap\b.{0,20}\bannotat|"
                 r"(?<![a-z])predict\s+(?:the\s+)?(?:zmap\s+)?cell\s*types?|预测(?:这份数据的|每个细胞的)?细胞类型")
COLUMNS = {   # TSV column → (obs column, kind)
    "celltype_thr": ("ZMAP_CellType_predicted", "category"),
    "celltype_prob": ("ZMAP_CellType_predicted_prob", "float"),
    "celltype": ("ZMAP_CellType_predicted_best", "category"),
    "tissue_thr": ("ZMAP_Tissue_predicted", "category"),
    "tissue_prob": ("ZMAP_Tissue_predicted_prob", "float"),
    "time": ("ZMAP_time_predicted", "auto"),
    "time_prob": ("ZMAP_time_predicted_prob", "float"),
    "stage": ("ZMAP_stage_predicted", "category"),
    "stage_prob": ("ZMAP_stage_predicted_prob", "float"),
}


class AnnotationError(Exception):
    pass


def wants_annotation(text):
    return bool(CUE.search(normalized(text)))


def file_sha256(path, cache={}):
    key = (str(path), path.stat().st_mtime_ns, path.stat().st_size)
    if key not in cache:
        digest = sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1 << 20), b""):
                digest.update(block)
        cache[key] = digest.hexdigest()
    return cache[key]


def count_layer(path):
    """The raw-count matrix zmap-tools should read: a layer name, "" for X, or None when there are no counts."""
    import h5py
    from zmap_analysis import choose_matrix
    from zmap_h5ad import child, frame_info

    with h5py.File(path, "r") as dataset:
        n_cells, _, _ = frame_info(child(dataset, "obs"))
        n_genes, _, _ = frame_info(child(dataset, "var"))
        try:
            kind, matrix, _ = choose_matrix(dataset, n_cells, n_genes)
        except Exception:
            return None, n_cells
    if kind != "counts":
        return None, n_cells
    return (matrix.split("/", 1)[1] if matrix.startswith("layers/") else ""), n_cells


def program_input(extra=b""):
    code = PROGRAM.read_bytes()
    return str(len(code)).encode() + b"\n" + code + extra


LOADER = ('import sys; b=sys.stdin.buffer; n=int(b.readline()); src=b.read(n); '
          'exec(compile(src, "zmap_annotate_c4.py", "exec"), '
          '{"__name__": "__main__", "SCRIPT_SOURCE": src, "INPUT_STREAM": b})')


def plan_arguments(path, file, layer, tools_python, partition, projection=False):
    return ["--sha256", file_sha256(path), "--size", str(path.stat().st_size), "--name", file["name"],
            "--count-layer", layer, "--tools-python", tools_python, "--partition", partition or ""] \
        + (["--projection"] if projection else [])


# ───────────────────────────── predictions → new upload ─────────────────────────────

def read_predictions(encoded):
    text = gzip.decompress(base64.b64decode(encoded)).decode("utf-8")
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    if not rows or "cell_id" not in rows[0]:
        raise AnnotationError(T("C4 返回的预测结果为空或格式不对。"))
    return rows


def _write_string_array(group, name, values):
    import h5py

    dataset = group.create_dataset(name, data=np.asarray(values, dtype=object), dtype=h5py.string_dtype())
    dataset.attrs["encoding-type"], dataset.attrs["encoding-version"] = "string-array", "0.2.0"


def _write_column(obs, name, values, kind):
    if name in obs:
        del obs[name]
    if kind == "auto":
        try:
            numbers = np.asarray([float(v) for v in values])
            kind, values = "float", numbers
        except ValueError:
            kind = "category"
    if kind == "float":
        numbers = np.asarray([float(v) if v not in ("", None) else np.nan for v in values], dtype=np.float32)
        dataset = obs.create_dataset(name, data=numbers)
        dataset.attrs["encoding-type"], dataset.attrs["encoding-version"] = "array", "0.2.0"
        return
    categories = sorted({str(v) for v in values})
    lookup = {label: i for i, label in enumerate(categories)}
    group = obs.create_group(name)
    group.attrs["encoding-type"], group.attrs["encoding-version"], group.attrs["ordered"] = "categorical", "0.2.0", False
    codes = np.asarray([lookup[str(v)] for v in values], dtype=np.int16 if len(categories) > 120 else np.int8)
    code_set = group.create_dataset("codes", data=codes)
    code_set.attrs["encoding-type"], code_set.attrs["encoding-version"] = "array", "0.2.0"
    _write_string_array(group, "categories", categories)


def write_annotated(root, source, rows, record, *, columns=None, suffix="__ZMAP_annotated",
                    history_key="zmap_annotation_history", tool="zmap-tools baseline2 / baseline_tissue"):
    """Copy the upload and add the prediction columns to obs. Returns (upload_id, file name, columns)."""
    import h5py
    from zmap_h5ad import child, frame_info, frame_values
    from zmap_metadata import visible_value

    stem = re.sub(r"\.h5ad$", "", source.name, flags=re.I)
    filename = f"{stem}{suffix}.h5ad"
    columns = COLUMNS if columns is None else columns
    if shutil.disk_usage(root).free < source.stat().st_size * 1.2:
        raise AnnotationError(T("本机剩余空间不足，无法保存注释后的文件。"))
    with TemporaryDirectory(prefix=".annotate-", dir=root) as temporary:
        staging = Path(temporary)
        target = staging / filename
        shutil.copyfile(source, target)
        with h5py.File(target, "r+") as dataset:
            obs = child(dataset, "obs")
            if not isinstance(obs, h5py.Group):
                raise AnnotationError(T("这份文件的 obs 是旧格式，无法添加注释列。"))
            n_cells, index, _ = frame_info(obs)
            names = [visible_value(v) for v in frame_values(obs, index, slice(0, n_cells))]
            by_id = {row["cell_id"]: row for row in rows}
            missing = [name for name in names if name not in by_id]
            if missing:
                raise AnnotationError(T("C4 的预测里缺少 {0:,} 个细胞（例如 {1}），没有保存。", len(missing), missing[0]))
            ordered = [by_id[name] for name in names]
            added = []
            for key, (column, kind) in columns.items():
                if key not in ordered[0]:
                    continue
                _write_column(obs, column, [row[key] for row in ordered], kind)
                added.append(column)
            if "umap_x" in ordered[0] and ordered[0]["umap_x"] != "":
                obsm = dataset.require_group("obsm")
                if "encoding-type" not in obsm.attrs:
                    obsm.attrs["encoding-type"], obsm.attrs["encoding-version"] = "dict", "0.1.0"
                if "X_umap_zmap" in obsm:
                    del obsm["X_umap_zmap"]
                coords = obsm.create_dataset("X_umap_zmap", data=np.asarray(
                    [[float(row["umap_x"]), float(row["umap_y"])] for row in ordered], dtype=np.float32))
                coords.attrs["encoding-type"], coords.attrs["encoding-version"] = "array", "0.2.0"
                added.append("obsm.X_umap_zmap")
            order = [str(v.decode() if isinstance(v, bytes) else v) for v in obs.attrs.get("column-order", [])]
            new_obs = [c for c in added if not c.startswith("obsm.")]
            obs.attrs.create("column-order", np.asarray([c for c in order if c not in new_obs] + new_obs, dtype=object),
                             dtype=h5py.string_dtype())
            uns = dataset.require_group("uns")
            if "encoding-type" not in uns.attrs:
                uns.attrs["encoding-type"], uns.attrs["encoding-version"] = "dict", "0.1.0"
            history = [json.dumps({"time": datetime.now().isoformat(timespec="seconds"), "source": source.name,
                                   "run_id": record.get("run_id"), "tool": tool,
                                   "coverage": record.get("coverage"), "columns": added}, ensure_ascii=False)]
            if history_key in uns:
                history = [v.decode() if isinstance(v, bytes) else str(v) for v in uns[history_key][...]] + history
                del uns[history_key]
            _write_string_array(uns, history_key, history)
        upload_id = secrets.token_hex(16)
        staging.rename(root / upload_id)
    return upload_id, filename, added


def find_annotated(root, run_id, suffix="__ZMAP_annotated", history_key="zmap_annotation_history"):
    """(upload_id, name, rows, columns) of an annotated upload already saved for this run, else None."""
    import h5py
    from zmap_uploads import list_saved_datasets, saved_dataset

    for file in list_saved_datasets(root):
        if not file["name"].endswith(f"{suffix}.h5ad"):
            continue
        try:
            with h5py.File(saved_dataset(root, file["upload_id"]), "r") as dataset:
                history = dataset.get(f"uns/{history_key}")
                entries = [json.loads(v.decode() if isinstance(v, bytes) else v) for v in history[...]] if history is not None else []
        except (OSError, ValueError):
            continue
        for entry in entries:
            if entry.get("run_id") == run_id:
                return file["upload_id"], file["name"], [], entry.get("columns", [])
    return None


def summarise(rows, source_labels=None, source_column=None):
    """Message pieces and a table from the per-cell predictions (and, if given, an existing label column)."""
    n = len(rows)
    assigned = [row for row in rows if row.get("celltype_thr") not in ("", "unassigned")]
    types = Counter(row["celltype_thr"] for row in rows)
    stages = Counter(row.get("stage", "") for row in rows if row.get("stage"))
    times = [float(row["time"]) for row in rows if re.fullmatch(r"-?\d+(?:\.\d+)?", str(row.get("time", "")))]
    top = [label for label, _ in types.most_common() if label != "unassigned"][:5]
    lines = [T("{0:,} 个细胞中 {1:,} 个（{2:.0%}）达到置信阈值并得到 ZMAP 细胞类型，共 {3} 种。", n, len(assigned), len(assigned) / n if n else 0,
               len([t for t in types if t != "unassigned"]))]
    if top:
        lines.append(T("最多的是：{0}。", "、".join(f"{label}（{types[label]:,}）" for label in top)))
    if stages:
        stage, count = stages.most_common(1)[0]
        lines.append(T("预测阶段以 {0} 为主（{1:.0%}）", stage, count / n) + (T("，预测时间中位数 {0:g} hpf。", float(np.median(times))) if times else "。"))
    table_rows = [[label, f"{count:,}", f"{count / n:.0%}"] for label, count in types.most_common(60)]
    table = {"headings": [T("ZMAP 细胞类型"), T("细胞数"), T("占比")], "rows": table_rows}
    if source_labels is not None:
        pairs = Counter(zip(source_labels, (row["celltype_thr"] for row in rows)))
        totals = Counter(source_labels)
        mapping = []
        for label, total in totals.most_common(40):
            best, count = max(((pred, c) for (src, pred), c in pairs.items() if src == label), key=lambda item: item[1])
            mapping.append([label, f"{total:,}", best, f"{count / total:.0%}"])
        table = {"headings": [source_column, T("细胞数"), T("最多的 ZMAP 细胞类型"), T("占比")], "rows": mapping,
                 "note": T("按 obs.{0} 分组，列出每组里最多的 ZMAP 预测细胞类型。", source_column)}
    return lines, table
