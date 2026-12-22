"""Read the public ZMAP 2D portal's Arrow color tracks and reference coordinates."""
import argparse
from base64 import b64encode
from functools import lru_cache
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
from tempfile import NamedTemporaryFile
from urllib.parse import quote

import numpy as np
import pyarrow as pa
from matplotlib import colormaps
from zmap_i18n import T

PORTAL = "https://zmap.pages.dev/"
REFERENCE_SOURCE = "ZMAP 参考图谱（官网 2D Portal）"
ORIGIN = "https://pub-dbadc2c623224cb58d93cfa3b950fef5.r2.dev/"
CACHE = Path(__file__).resolve().parent / "cache" / "portal"
POINTS = [f"html/datamapplot_point_data_{index}.zip" for index in range(2)]
ANNOTATIONS = [f"html/datamapplot_meta_data_{index}.zip" for index in range(2)]
CATALOG = "tracks/json/all_tracks.json"


class PortalError(Exception):
    pass


def atomic_write(path, data):
    with NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        handle.write(data)
    Path(handle.name).replace(path)


def prepare_reference(directory):
    """Build a compact local index from the files published by the 2D viewer."""
    coordinates, types, tissues, times = [], [], [], []
    inputs = POINTS + ANNOTATIONS + [CATALOG]
    assets = {
        relative: sha256((directory / Path(relative).name).read_bytes()).hexdigest()
        for relative in inputs
    }
    for point, annotation in zip(POINTS, ANNOTATIONS):
        with gzip.open(directory / Path(point).name, "rb") as stream:
            table = pa.ipc.open_file(pa.py_buffer(stream.read())).read_all()
        with gzip.open(directory / Path(annotation).name, "rt", encoding="utf-8") as stream:
            obs = json.load(stream)
        declared = json.loads(table.schema.metadata[b"pandas"])["index_columns"][0]
        offset = len(types)
        if (declared["start"], declared["stop"], declared["step"]) != (offset, offset + len(table), 1):
            raise PortalError(T("网站的二维坐标分片顺序需要复核。"))
        if not len(table) == len(obs["CellType"]) == len(obs["Tissue"]) == len(obs["Timepoint"]):
            raise PortalError(T("网站的二维坐标和注释行数不一致。"))
        coordinates.append(np.column_stack([table["x"].to_numpy(), table["y"].to_numpy()]))
        types.extend("未注释" if value in (None, "", "nan") else value for value in obs["CellType"])
        tissues.extend("未注释" if value in (None, "", "nan") else value for value in obs["Tissue"])
        times.extend(obs["Timepoint"])

    xy = np.concatenate(coordinates).astype(np.float32)
    labels, type_ids = np.unique(types, return_inverse=True)
    tissue_labels, tissue_ids = np.unique(tissues, return_inverse=True)
    hours, time_ids = np.unique(np.asarray(times, dtype=float), return_inverse=True)
    if not np.isfinite(xy).all() or not np.isfinite(hours).all():
        raise PortalError(T("网站的 UMAP 坐标或 Timepoint 含未校验的缺失值。"))
    if max(len(labels), len(tissue_labels), len(hours)) > 256:
        raise PortalError(T("官网注释类别数超出当前二维索引容量。"))
    descriptor = {"portal_url": PORTAL, "n_cells": len(xy), "timepoints": hours.tolist(),
                  "cell_types": labels.tolist(), "tissues": tissue_labels.tolist(), "assets": assets}
    snapshot = sha256(json.dumps(assets, sort_keys=True).encode()).hexdigest()[:16]
    descriptor["snapshot"] = snapshot
    CACHE.mkdir(parents=True, exist_ok=True)
    packed = io.BytesIO()
    np.savez_compressed(packed, xy=xy, type_ids=type_ids.astype(np.uint8),
                        tissue_ids=tissue_ids.astype(np.uint8), time_ids=time_ids.astype(np.uint8))
    atomic_write(CACHE / f"reference-{snapshot}.npz", packed.getvalue())
    atomic_write(CACHE / "tracks.json", (directory / Path(CATALOG).name).read_bytes())
    atomic_write(CACHE / "reference.json", json.dumps(descriptor, ensure_ascii=False).encode())
    return descriptor


@lru_cache(maxsize=1)
def reference():
    try:
        descriptor = json.loads((CACHE / "reference.json").read_text(encoding="utf-8"))
        with np.load(CACHE / f"reference-{descriptor['snapshot']}.npz", allow_pickle=False) as arrays:
            return descriptor, arrays["xy"], arrays["type_ids"], arrays["time_ids"], arrays.get("tissue_ids")
    except FileNotFoundError as exc:
        raise PortalError(T("本机缺少 ZMAP 网站二维图谱索引。")) from exc


@lru_cache(maxsize=1)
def gene_catalog():
    records = json.loads((CACHE / "tracks.json").read_text(encoding="utf-8"))
    return {gene.casefold(): (gene, path) for gene, path in records.items()
            if re.fullmatch(r"genes/[\w.:-]+\.zip", path, flags=re.ASCII)}


def load_track(gene, track_url, snapshot, n_cells):
    cache = CACHE / "tracks" / snapshot
    cache.mkdir(parents=True, exist_ok=True)
    file = cache / (sha256(track_url.encode()).hexdigest()[:24] + ".arrow.gz")
    try:
        wire_data = file.read_bytes()
    except FileNotFoundError:
        try:
            wire_data = subprocess.run(
                ["/usr/bin/curl", "--fail", "--silent", "--show-error", "--proto", "=https",
                 "--max-time", "18", "--max-filesize", "8000000", track_url],
                capture_output=True, check=True, timeout=20,
            ).stdout
        except (OSError, subprocess.SubprocessError) as exc:
            raise PortalError(T("暂时无法读取 ZMAP 网站的基因轨道。")) from exc
    if len(wire_data) > 8_000_000:
        raise PortalError(T("网站基因轨道的文件大小需要复核。"))
    try:
        with gzip.GzipFile(fileobj=io.BytesIO(wire_data)) as stream:
            raw = stream.read(25_000_001)
        if len(raw) > 25_000_000:
            raise PortalError(T("网站基因轨道的解压大小需要复核。"))
        table = pa.ipc.open_file(pa.py_buffer(raw)).read_all()
        if len(table) != n_cells:
            raise PortalError(T("网站基因轨道与当前二维图谱的细胞数不同。"))
        fields = [table[f"{gene}_{channel}"] for channel in "rgb"]
        if any(field.type != pa.uint8() or field.null_count for field in fields):
            raise PortalError(T("网站基因轨道的颜色格式需要复核。"))
        metadata = table.schema.metadata
        palette = colormaps[metadata[b"cmap"].decode()](np.linspace(0, 1, 256), bytes=True)[:, :3]
        low, high = float(metadata[b"min_val"]), float(metadata[b"max_val"])
        codes = np.column_stack([field.to_numpy() for field in fields]).astype(np.int32)
    except (OSError, KeyError, pa.ArrowException, ValueError, TypeError) as exc:
        raise PortalError(T("网站基因轨道的格式发生变化。")) from exc

    rgb = (codes[:, 0] << 16) | (codes[:, 1] << 8) | codes[:, 2]
    palette_codes = (palette[:, 0].astype(np.int32) << 16) | (palette[:, 1].astype(np.int32) << 8) | palette[:, 2]
    order = np.argsort(palette_codes, kind="stable")
    sorted_colors = palette_codes[order]
    positions = np.searchsorted(sorted_colors, rgb)
    if np.any(positions == len(sorted_colors)) or not np.array_equal(sorted_colors[positions], rgb):
        raise PortalError(T("基因轨道的颜色与官网图例不一致。"))
    levels = order[positions]
    levels[rgb == palette_codes[0]] = 0
    if not file.exists():
        atomic_write(file, wire_data)
    return levels, palette, (low, high), sha256(wire_data).hexdigest()


def cell_type_distribution(type_ids, labels, levels, bounds):
    """Per cell type, what the website's dot plot shows: the mean display value (colour) and the share of cells with
    any expression (dot size), plus the mean among the expressing cells."""
    sizes = np.bincount(type_ids, minlength=len(labels))
    sums = np.bincount(type_ids, weights=levels, minlength=len(labels))
    positive = np.bincount(type_ids, weights=(levels > 0).astype(np.float64), minlength=len(labels))
    low, high = bounds
    rows = [{"cell_type": labels[group], "n_cells": int(sizes[group]),
             "mean_display_log_tpm": float(low + (high - low) * sums[group] / (255 * sizes[group])),
             "fraction_expressing": float(positive[group] / sizes[group]),
             "mean_in_expressing": float(low + (high - low) * sums[group] / (255 * positive[group])) if positive[group] else 0.0}
            for group in np.flatnonzero(sizes) if labels[group] != "未注释"]
    return sorted(rows, key=lambda row: (-row["mean_display_log_tpm"], -row["n_cells"], row["cell_type"]))


STRONG, MODERATE, WEAK = 0.6, 0.3, 0.1     # share of cells expressing: the dot plot's large, middle and small dots


def dotplot_groups(distribution, min_cells=20):
    """{"strong": […], "moderate": […], "weak": […]} of cell types by the share of their cells that express the gene,
    as the dot plot's dot sizes read; each list ordered by mean expression. Rows without the share count by colour."""
    groups = {"strong": [], "moderate": [], "weak": []}
    top = max((row["mean_display_log_tpm"] for row in distribution), default=0) or 1
    for row in distribution:
        if row.get("n_cells", 0) < min_cells:
            continue
        share = row.get("fraction_expressing")
        if share is None:
            share = row["mean_display_log_tpm"] / top * 0.8
        if share >= STRONG:
            groups["strong"].append(row)
        elif share >= MODERATE:
            groups["moderate"].append(row)
        elif share >= WEAK:
            groups["weak"].append(row)
    return groups


def query(gene, stages=(), cell_type=None, include_umap=False, include_distribution=True):
    ref, xy, type_ids, time_ids, tissue_ids = reference()
    match = gene_catalog().get(gene.casefold())
    if not match:
        raise PortalError(T("ZMAP 网站的基因轨道目录中没有 {0}。", gene))
    symbol, relative = match
    url = ORIGIN + "tracks/" + quote(relative, safe="/")
    labels, hours = ref["cell_types"], ref["timepoints"]
    selected = np.ones(len(xy), dtype=bool)
    if stages:
        selected &= np.isin(time_ids, [i for i, hour in enumerate(hours) if f"{hour:g}hpf" in stages])
    if cell_type:
        selected &= np.isin(type_ids, [i for i, label in enumerate(labels) if label.casefold() == cell_type.casefold()])
    if not selected.any():
        raise PortalError(T("ZMAP 网站未覆盖所选的阶段和细胞类型。"))
    covered_timepoints = [hours[i] for i in np.unique(time_ids[selected])]
    result = {"state": "completed", "analysis": "portal_expression", "gene": {"gene_symbol": symbol},
              "dataset_id": "zmap_2d_portal", "source": T(REFERENCE_SOURCE), "portal_reference": ref,
              "n_cells": int(selected.sum()),
              "covered_timepoints": covered_timepoints,
              "gene_track": {"url": url},
              "official_dotplot": ORIGIN + "plots-combined-dotplot/" + quote(symbol, safe="") + "_combined.png",
              "umap_request": {"gene": symbol, "stages": list(stages), "cell_type": cell_type}}
    if include_umap or include_distribution:
        level, palette, bounds, track_hash = load_track(symbol, url, ref["snapshot"], len(xy))
        result["gene_track"].update(sha256=track_hash, display_range_log_tpm=bounds)
        if include_distribution:
            result["expression_by_cell_type"] = cell_type_distribution(type_ids[selected], labels, level[selected], bounds)
            result["distribution_value"] = ("Mean approximate log(TPM) display value from the portal color track, "
                                            "within selected stage and cell type annotations.")
    if include_umap:
        scope = T("{0:,} 个细胞", result['n_cells']) + (f" · {cell_type}" if cell_type else "")
        if stages:
            scope += " · " + "、".join(stages)
        fields = {"x": xy[selected, 0].astype("<f4"), "y": xy[selected, 1].astype("<f4"),
                  "time": time_ids[selected], "type": type_ids[selected], "color": level[selected].astype(np.uint8)}
        if tissue_ids is not None:
            fields["tissue"] = tissue_ids[selected]
        columns = {name: b64encode(values.tobytes()).decode("ascii") for name, values in fields.items()}
        background = None
        if not selected.all():                      # the rest of ZMAP in grey under the selected cells
            rest = np.flatnonzero(~selected)
            rest = rest[:: max(1, len(rest) // 150_000)]
            background = {"x": b64encode(xy[rest, 0].astype("<f4").tobytes()).decode("ascii"),
                          "y": b64encode(xy[rest, 1].astype("<f4").tobytes()).decode("ascii")}
        result["umap"] = {"kind": "umap", "title": T("{0} · ZMAP 参考图谱表达 UMAP", symbol), "source": T(REFERENCE_SOURCE),
                          "source_url": PORTAL, "scope": scope, "columns": columns,
                          "reading": T("每个点代表一个细胞。颜色显示官网的 RNA 表达量，单位为 log(TPM)。"),
                          "timepoints": hours, "cell_types": labels, "tissues": ref.get("tissues", []),
                          "bounds": list(bounds),
                          "palette": [f"#{r:02x}{g:02x}{b:02x}" for r, g, b in palette],
                          "extent": [xy.min(axis=0).tolist(), xy.max(axis=0).tolist()]}
        if background:
            result["umap"]["background"] = background
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", type=Path, required=True, help="Directory of the public 2D portal files")
    print(json.dumps(prepare_reference(parser.parse_args().prepare), ensure_ascii=False))
