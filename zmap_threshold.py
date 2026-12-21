"""「ZMAP 预测的阈值」: look at the ZMAP cell-type probabilities of an annotated upload with a movable threshold.

The chart is the distribution plot (a draggable line, live counts, "save as a new h5ad") with a linked UMAP: the
cells below the line turn grey and the rest keep their predicted cell type, so moving the line shows which cells
the threshold would keep. Saving keeps the cells whose probability passes the line (zmap_filter, a new upload).
The reply states the threshold the job used and how many of the model's genes the file covered.
"""

import re
from pathlib import Path

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

PROB = "ZMAP_CellType_predicted_prob"
BEST = "ZMAP_CellType_predicted_best"
THRESHOLDED = "ZMAP_CellType_predicted"
CUE = re.compile(r"(?:预测|注释|zmap|置信|概率).{0,12}(?:阈值|门槛|置信度|概率分布|threshold)|(?:预测|注释)的?概率|"
                 r"(?:阈值|threshold).{0,16}(?:预测|注释|zmap|置信|概率|celltype|cell type)|"
                 r"(?<![a-z])(?:prediction|annotation|celltype|cell type)\s+(?:probabilit(?:y|ies)|confidence|threshold)|"
                 r"zmap_celltype_predicted_prob")


def wants_threshold_view(text):
    """A request to look at / move the threshold. A count with its own cut-off (「prob ≥ 0.9 的细胞有多少」) is a
    question for the query layer, not a request for the chart."""
    from zmap_query import COUNT

    lower = normalized(text)
    if COUNT.search(lower) and not (re.search(r"阈值|threshold|cut-?off", lower)
                                    and re.search(r"看|图|调|改|拖|设|(?<![a-z])(?:show|plot|chart|adjust|move|set|change)(?![a-z])", lower)):
        return False
    return bool(CUE.search(lower))


def threshold_in(text):
    """「阈值改成 0.9」: a probability named in the question starts the line there."""
    match = re.search(r"(?<![\d.])(0?\.\d+|1(?:\.0+)?)(?![\d.])", normalized(text))
    return float(match.group(1)) if match else None


REFERENCE_KEY = "ZMAP_reference_umap"           # uns: the ZMAP reference cells drawn behind a projection
CACHE = Path(__file__).resolve().parent / "cache" / "zmap_reference"
FETCH = None        # set by zmap_dialog: run_id → background npz bytes from C4, for files projected earlier


def store_background(path, npz_bytes, run_id):
    """Keep the reference sample of a projection with the annotated file (uns) and in the local cache."""
    import io

    import h5py

    with np.load(io.BytesIO(npz_bytes), allow_pickle=False) as arrays:
        x, y, codes, names = arrays["x"], arrays["y"], arrays["codes"], [str(v) for v in arrays["names"]]
    CACHE.mkdir(parents=True, exist_ok=True)
    if run_id:
        (CACHE / f"{run_id}.npz").write_bytes(npz_bytes)
    with h5py.File(path, "r+") as dataset:
        uns = dataset.require_group("uns")
        if "encoding-type" not in uns.attrs:
            uns.attrs["encoding-type"], uns.attrs["encoding-version"] = "dict", "0.1.0"
        if REFERENCE_KEY in uns:
            del uns[REFERENCE_KEY]
        group = uns.create_group(REFERENCE_KEY)
        group.attrs["encoding-type"], group.attrs["encoding-version"] = "dict", "0.1.0"
        for name, values, dtype in (("x", x, np.float32), ("y", y, np.float32), ("codes", codes, np.int16)):
            node = group.create_dataset(name, data=np.asarray(values, dtype=dtype))
            node.attrs["encoding-type"], node.attrs["encoding-version"] = "array", "0.2.0"
        node = group.create_dataset("names", data=np.asarray(names, dtype=object), dtype=h5py.string_dtype())
        node.attrs["encoding-type"], node.attrs["encoding-version"] = "string-array", "0.2.0"


def reference_background(dataset):
    """(x, y, codes, names) of the ZMAP reference sample for a projected file: from uns, else the local cache by the
    projection's run id, else fetched once from C4 (FETCH). None when there is none."""
    import io
    import json

    uns = dataset.get("uns")
    if uns is not None and REFERENCE_KEY in uns:
        group = uns[REFERENCE_KEY]
        names = [v.decode() if isinstance(v, bytes) else str(v) for v in group["names"][...]]
        return group["x"][...], group["y"][...], group["codes"][...], names
    runs = []
    if uns is not None and "zmap_annotation_history" in uns:
        for entry in uns["zmap_annotation_history"][...]:
            try:
                runs.append(json.loads(entry.decode() if isinstance(entry, bytes) else str(entry)).get("run_id"))
            except ValueError:
                continue
    for run_id in reversed([r for r in runs if r]):
        cached = CACHE / f"{run_id}.npz"
        content = cached.read_bytes() if cached.is_file() else None
        if content is None and FETCH is not None:
            try:
                content = FETCH(run_id)
            except Exception:  # noqa: BLE001 — the plot works without the background
                content = None
            if content:
                CACHE.mkdir(parents=True, exist_ok=True)
                cached.write_bytes(content)
        if content:
            with np.load(io.BytesIO(content), allow_pickle=False) as arrays:
                return arrays["x"], arrays["y"], arrays["codes"], [str(v) for v in arrays["names"]]
    return None


def _record(dataset):
    from zmap_provenance import provenance

    return provenance(dataset).get(THRESHOLDED) or {}


def coverage_text(record):
    coverage = (record.get("coverage") or {}).get("celltype") or {}
    parts = []
    if coverage.get("threshold") is not None:
        parts.append(T("作业用的概率阈值是 {0}：最可能的细胞类型概率低于它的细胞记为 unassigned。", coverage["threshold"]))
    if coverage.get("hvg_total"):
        share = coverage["hvg_present"] / coverage["hvg_total"]
        parts.append(T("模型用到的 {0:,} 个高变基因中，你的文件有 {1:,} 个（覆盖 {2:.1%}）。", coverage["hvg_total"],
                       coverage["hvg_present"], share))
        if share < 0.7:
            parts.append(T("覆盖不到 70%，预测可能偏保守或不准，阈值不宜定得太低。"))
    return "".join(parts)


def threshold_chart(dataset, file, lexicon):
    """Chart payload, or raise ValueError when the file has no ZMAP cell-type probabilities."""
    from base64 import b64encode

    from zmap_analysis import _cell_labels
    from zmap_embedding import obsm_keys, _read_columns
    from zmap_h5ad import child, frame_values

    if lexicon.column("obs", PROB) is None:
        raise ValueError(T("这份文件没有 {0}，先说「用 ZMAP 注释这份数据」。", PROB))
    obs = child(dataset, "obs")
    n = lexicon.rows["obs"]
    probs = np.asarray([float(v) if v is not None else np.nan for v in frame_values(obs, PROB, slice(0, n))], dtype=np.float32)
    best_column = BEST if lexicon.column("obs", BEST) is not None else THRESHOLDED
    best = _cell_labels(obs, n, best_column)
    labels = sorted({str(v) for v in best})
    lookup = {label: i for i, label in enumerate(labels)}
    record = _record(dataset)
    threshold = ((record.get("coverage") or {}).get("celltype") or {}).get("threshold")
    threshold = float(threshold) if threshold is not None else 0.5
    keys = obsm_keys(dataset)
    key = "X_umap_zmap" if "X_umap_zmap" in keys else next((k for k in keys if "umap" in k.casefold()), None)
    encode = lambda values, dtype: b64encode(np.ascontiguousarray(values, dtype=dtype).tobytes()).decode("ascii")
    chart = {"kind": "distribution", "title": T("{0}：ZMAP 细胞类型预测概率", file["name"]), "source": file["name"],
             "scope": T("{0:,} 个细胞", n), "column": PROB, "table": "obs", "upload_id": file["upload_id"],
             "values": encode(probs, np.float32), "plot": "violin", "keep": "ge", "threshold": threshold,
             "integer": False, "unit": "细胞", "sampled": False, "filtered": False,
             "reading": T("横轴是每个细胞最可能的 ZMAP 细胞类型的概率。拖动红线：右侧的细胞保留，左侧的在下面的 UMAP 上变灰。"),
             "note": coverage_text(record)}
    if key:
        x, y = _read_columns(child(dataset, "obsm")[key], [0, 1], np.arange(n))
        chart["linked"] = {"key": key, "x": encode(x, np.float32), "y": encode(y, np.float32),
                           "codes": encode([lookup[str(v)] for v in best], np.int16), "labels": labels,
                           "title": T("obsm.{0}，按 {1} 着色", key, best_column)}
        background = reference_background(dataset) if key == "X_umap_zmap" else None
        if background is not None:            # the same picture as 「投影到 ZMAP UMAP」: the reference in grey behind
            bx, by, codes, names = background
            chart["linked"]["background"] = {"x": encode(bx, np.float32), "y": encode(by, np.float32),
                                             "codes": encode(codes, np.int16), "names": names}
            chart["linked"]["title"] = T("投影到 ZMAP UMAP：灰色是 ZMAP 参考细胞（抽样 {0:,} 个），彩色是你的细胞，按 {1} 着色",
                                         len(bx), best_column)
    return chart, threshold, probs, record


def threshold_view(dataset, file, lexicon, text=""):
    chart, threshold, probs, record = threshold_chart(dataset, file, lexicon)
    asked = threshold_in(text)
    if asked is not None and 0 < asked <= 1:
        threshold = chart["threshold"] = asked
    finite = probs[np.isfinite(probs)]
    passing = int((finite >= threshold).sum())
    lines = [T("解读：看 {0} 的 ZMAP 细胞类型预测概率，阈值可以拖动。", file["name"]),
             T("阈值 {0}：{1:,}/{2:,} 个细胞（{3:.1%}）达到阈值；概率中位数 {4:.2f}。", threshold, passing, len(probs),
               passing / max(len(probs), 1), float(np.median(finite)) if len(finite) else float("nan"))]
    note = chart.get("note")
    if note:
        lines.append(note)
    lines.append(T("拖动红线时，下面的 UMAP 会同步把低于阈值的细胞变灰；「按阈值另存为新的 h5ad」会只保留达到阈值的细胞，原文件不变。"))
    lines.append(T("来源 {0} · obs.{1}", file["name"], PROB))
    return {"message": "\n".join(lines), "chart": chart,
            "routing": {"method": "query", "op": "annotation_threshold", "query": {"column": PROB, "threshold": threshold}},
            "dataset_context": {**file, "table": "obs", "column": PROB}}


def try_threshold_view(root, question, context):
    import h5py

    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    if not wants_threshold_view(question):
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
            return threshold_view(dataset, file, lexicon, question)
        except ValueError as exc:
            return {"message": str(exc), "routing": {"method": "query", "op": "annotation_threshold_declined"},
                    "dataset_context": file}
