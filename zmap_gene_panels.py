"""Gene expression panels on an upload's UMAP: every gene drawn on a UMAP is kept, so the panels can be looked at
again side by side, deleted one by one, or compared with ZMAP.

The list lives in cache/gene_panels.json ({upload id: [{"gene", "key", "time"}]}), next to the uploads and never
inside the h5ad: drawing an expression panel must not change the user's file.
"""

import json
import re
import time
from pathlib import Path
from threading import Lock

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

STORE = Path(__file__).resolve().parent / "cache" / "gene_panels.json"
MAX_PANELS = 24
LOCK = Lock()
CUE = re.compile(r"(?:画过|保存|之前|所有|全部).{0,8}(?:基因|表达).{0,6}(?:图|面板|panel)?|基因面板|表达面板|"
                 r"(?<![a-z])(?:saved|previous|all)\s+(?:gene\s+)?(?:expression\s+)?(?:panels?|plots?)|gene\s+panels?")


def _load():
    try:
        data = json.loads(STORE.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def _save(data):
    STORE.parent.mkdir(parents=True, exist_ok=True)
    staged = STORE.with_suffix(".tmp")
    staged.write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")
    staged.replace(STORE)


def panels(upload_id):
    with LOCK:
        return list(_load().get(upload_id, []))


def add(upload_id, gene, key):
    """Keep a drawn gene (most recent first, no duplicates). Returns the list."""
    with LOCK:
        data = _load()
        entries = [e for e in data.get(upload_id, []) if e.get("gene") != gene]
        entries.insert(0, {"gene": gene, "key": key, "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
        data[upload_id] = entries[:MAX_PANELS]
        _save(data)
        return list(data[upload_id])


def remove(upload_id, gene):
    with LOCK:
        data = _load()
        entries = [e for e in data.get(upload_id, []) if e.get("gene") != gene]
        if entries:
            data[upload_id] = entries
        else:
            data.pop(upload_id, None)
        _save(data)
        return entries


def wants_gallery(text):
    return bool(CUE.search(normalized(text)))


def gallery_chart(dataset, file, lexicon, key=None):
    """All kept genes of this upload on one shared embedding, or None when nothing was kept."""
    from zmap_embedding import _encode, _read_columns, obsm_keys
    from zmap_h5ad import child
    from zmap_query import gene_vector

    entries = [e for e in panels(file["upload_id"]) if e.get("gene") in lexicon.genes]
    keys = obsm_keys(dataset)
    if not entries or not keys:
        return None
    key = key if key in keys else next((e["key"] for e in entries if e.get("key") in keys), None) or \
        next((k for k in keys if "umap" in k.casefold()), next(iter(keys)))
    n = lexicon.rows["obs"]
    x, y = _read_columns(child(dataset, "obsm")[key], [0, 1], np.arange(n))
    items = []
    for entry in entries:
        values, layer, unit = gene_vector(dataset, lexicon.genes[entry["gene"]], lexicon.rows["var"], n)
        if values is None:
            continue
        if unit is not None:
            values = np.log1p(values)
        detected = int((values > 0).sum())
        items.append({"gene": entry["gene"], "values": _encode(values, np.float32),
                      "unit": f"log1p({unit})" if unit else layer, "detected": detected})
    if not items:
        return None
    return {"kind": "gene_panels", "title": T("{0}：已画过的基因表达（{1} 个）", file["name"], len(items)),
            "source": file["name"], "scope": T("obsm.{0} · {1:,} 个细胞", key, n), "upload_id": file["upload_id"],
            "key": key, "x": _encode(x, np.float32), "y": _encode(y, np.float32), "panels": items, "n_cells": n,
            "reading": T("每个小图是一个画过的基因。点「和 ZMAP 对比」并排看 ZMAP 参考里的表达；点 × 删掉这个面板。")}


def gallery_reply(dataset, file, lexicon):
    chart = gallery_chart(dataset, file, lexicon)
    if chart is None:
        return {"message": T("{0} 还没有画过基因表达。可以说「在 UMAP 上画 cdx4 的表达」。", file["name"]),
                "routing": {"method": "query", "op": "gene_panels"}, "dataset_context": file}
    genes = "、".join(p["gene"] for p in chart["panels"])
    return {"message": T("{0} 已画过 {1} 个基因：{2}。\n可以在图里删掉不要的面板，或点「和 ZMAP 对比」。", file["name"], len(chart["panels"]), genes),
            "chart": chart, "routing": {"method": "query", "op": "gene_panels"}, "dataset_context": {**file, "table": "obs"}}


def try_gallery(root, question, context):
    import h5py

    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    if not wants_gallery(question):
        return None
    context = context if isinstance(context, dict) else {}
    if not context.get("upload_id"):
        return None
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    with h5py.File(path, "r") as dataset:
        return gallery_reply(dataset, file, lexicon_for(path, dataset))
