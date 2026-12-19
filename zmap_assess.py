"""Quick evidence on a batch correction, computed here in a few seconds (no C4): how well the batches mix, and
whether the cell types stay apart, before and after.

For every cell (at most MAX_CELLS, sampled), its K nearest neighbours in the first DIMS components:

* batch mixing  – the share of neighbours from another batch, divided by the share expected if batches were mixed
                  at random (1 − that cell's batch share overall). 1 = as mixed as random, 0 = only its own batch.
* type purity   – the share of neighbours with the cell's own type label (needs a cell-type column). Correction
                  that also merges types lowers it.

These are simple kNN statistics, in the spirit of iLISI and of a kNN cell-type accuracy; the scIB evaluation on C4
is the full, published version.
"""

import numpy as np

K = 30
DIMS = 30
MAX_CELLS = 20_000


def _neighbours(points, k):
    """Indices of each point's k nearest neighbours (itself excluded), in chunks to keep memory small."""
    points = np.asarray(points, dtype=np.float32)
    squared = (points ** 2).sum(1)
    out = np.empty((len(points), k), dtype=np.int64)
    for start in range(0, len(points), 1024):
        block = points[start:start + 1024]
        distance = squared[start:start + 1024, None] - 2 * block @ points.T + squared[None, :]
        for row in range(len(block)):
            distance[row, start + row] = np.inf
        part = np.argpartition(distance, k, axis=1)[:, :k]
        out[start:start + 1024] = part
    return out


def _mixing(neighbours, batches):
    codes, inverse = np.unique(batches, return_inverse=True)
    share = np.bincount(inverse) / len(inverse)
    other = (inverse[neighbours] != inverse[:, None]).mean(1)
    expected = 1 - share[inverse]
    return float(np.mean(np.where(expected > 0, other / np.maximum(expected, 1e-9), 1.0)))


def _purity(neighbours, labels):
    _, inverse = np.unique(labels, return_inverse=True)
    return float((inverse[neighbours] == inverse[:, None]).mean())


def assess(path, before, after, batch_key, label_key=None, seed=0):
    """{'cells', 'batches', 'mixing': (before, after), 'purity': (before, after) or None, ...} from an h5ad."""
    import h5py

    from zmap_analysis import _cell_labels
    from zmap_h5ad import child, frame_info

    with h5py.File(path, "r") as dataset:
        n_cells, _, _ = frame_info(child(dataset, "obs"))
        batches = np.asarray(_cell_labels(dataset["obs"], n_cells, batch_key), dtype=object).astype(str)
        labels = (np.asarray(_cell_labels(dataset["obs"], n_cells, label_key), dtype=object).astype(str)
                  if label_key else None)
        pick = np.arange(n_cells)
        if n_cells > MAX_CELLS:
            pick = np.sort(np.random.default_rng(seed).choice(n_cells, MAX_CELLS, replace=False))
        spaces = {name: np.asarray(dataset["obsm"][name][...], dtype=np.float32)[pick, :DIMS] for name in (before, after)}
    batches = batches[pick]
    keep = np.array([b not in ("", "nan", "None") for b in batches])
    if labels is not None:
        labels = labels[pick]
        good = np.array([v not in ("", "nan", "None", "unassigned") for v in labels])
        labels_ok = keep & good
    result = {"cells": int(keep.sum()), "batches": int(len(set(batches[keep]))), "k": K, "dims": DIMS,
              "before": before, "after": after, "batch_key": batch_key, "label_key": label_key}
    mixing, purity = [], []
    for name in (before, after):
        neighbours = _neighbours(spaces[name][keep], K)
        mixing.append(_mixing(neighbours, batches[keep]))
        if labels is not None and labels_ok.sum() > K:
            inner = _neighbours(spaces[name][labels_ok], K)
            purity.append(_purity(inner, labels[labels_ok]))
    result["mixing"] = tuple(round(v, 3) for v in mixing)
    result["purity"] = tuple(round(v, 3) for v in purity) if len(purity) == 2 else None
    return result


def confounders(path, batch_key, limit=3):
    """Other obs columns the batch almost determines (Cramér's V ≥ 0.8): a batch that is also a stage or a
    condition, where part of the 'batch effect' is biology."""
    import h5py

    from zmap_analysis import _cell_labels
    from zmap_h5ad import child, frame_info
    from zmap_lexicon import lexicon_for

    found = []
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        n_cells, _, _ = frame_info(child(dataset, "obs"))
        batches = np.asarray(_cell_labels(dataset["obs"], n_cells, batch_key), dtype=object).astype(str)
        _, b = np.unique(batches, return_inverse=True)
        for name, column in lexicon.columns.get("obs", {}).items():
            if name == batch_key or column.kind != "category" or not 2 <= len(column.labels) <= 50:
                continue
            values = np.asarray(_cell_labels(dataset["obs"], n_cells, name), dtype=object).astype(str)
            _, v = np.unique(values, return_inverse=True)
            table = np.zeros((b.max() + 1, v.max() + 1))
            np.add.at(table, (b, v), 1)
            expected = table.sum(1, keepdims=True) * table.sum(0, keepdims=True) / table.sum()
            chi2 = np.nansum((table - expected) ** 2 / np.where(expected > 0, expected, np.nan))
            cramer = float(np.sqrt(chi2 / (table.sum() * max(1, min(table.shape) - 1))))
            if cramer >= 0.8:
                found.append((name, round(cramer, 2)))
    return sorted(found, key=lambda item: -item[1])[:limit]


def evidence_lines(result):
    """The numbers, as plain lines the reply shows and the local model reasons from."""
    from zmap_i18n import T

    before, after = result["mixing"]
    lines = [T("批次混合度（{0} 个近邻里来自其他批次的比例 ÷ 随机混合时的期望，1 = 完全混匀）：校正前 {1:.2f}，校正后 {2:.2f}。",
               result["k"], before, after)]
    if result.get("purity"):
        p_before, p_after = result["purity"]
        lines.append(T("细胞类型纯度（近邻里和自己同类型的比例，obs.{0}）：校正前 {1:.2f}，校正后 {2:.2f}。",
                       result["label_key"], p_before, p_after))
    lines.append(T("基于 {0:,} 个细胞、{1} 个批次（obs.{2}），用 {3} 和 {4} 的前 {5} 个成分计算。",
                   result["cells"], result["batches"], result["batch_key"], result["before"], result["after"], result["dims"]))
    for name, cramer in result.get("confounders") or []:
        if TECHNICAL.search(name):
            lines.append(T("批次和 obs.{0} 几乎一一对应（Cramér's V = {1:.2f}）：批次之间是 {0} 的不同，属于技术差异，正是该校正的。", name, cramer))
        elif BIOLOGICAL.search(name):
            lines.append(T("批次和 obs.{0} 几乎一一对应（Cramér's V = {1:.2f}）：批次之间的差异里有 {0} 的真实生物差异，校正过度会把它抹掉。", name, cramer))
        else:
            lines.append(T("批次和 obs.{0} 几乎一一对应（Cramér's V = {1:.2f}）。", name, cramer))
    return lines


TECHNICAL = __import__("re").compile(r"platform|technolog|chemistry|study|library|lib_|lane|run|sequenc|plate|kit|protocol|lab|batch",
                                     __import__("re").I)
BIOLOGICAL = __import__("re").compile(r"stage|time|hpf|age|condition|treat|genotype|tissue|sex|perturb|dose", __import__("re").I)


def verdict(result, h=None):
    """A rule-based reading of the numbers (used when the local model is not available)."""
    from zmap_i18n import T

    before, after = result["mixing"]
    purity = result.get("purity")
    lines = []
    if before >= 0.8:
        lines.append(T("校正前批次就已经混得比较匀（{0:.2f}），批次效应本来不强，校正的必要性不大。", before))
    elif after - before >= 0.15 and after >= 0.7:
        lines.append(T("批次混合度明显提高（{0:.2f} → {1:.2f}），批次效应被有效减弱。", before, after))
    elif after - before >= 0.15:
        lines.append(T("批次混合度明显提高（{0:.2f} → {1:.2f}），但离混匀（1）还远：各批次仍然大体分开。", before, after))
    elif after - before > 0.03:
        lines.append(T("批次混合度有所提高（{0:.2f} → {1:.2f}），但不多；批次仍有一定分离。", before, after))
    else:
        lines.append(T("批次混合度几乎没变（{0:.2f} → {1:.2f}），这次校正效果有限。", before, after))
    technical = [name for name, _ in result.get("confounders") or [] if TECHNICAL.search(name)]
    if technical and after < 0.5:
        from zmap_harmony import change_text, stronger

        lines.append(T("批次对应的是不同的 {0}（技术差异），校正后仍分得很开：可以校正强一点（{1}）再做一次，"
                       "并注意细胞类型纯度不要明显下降。", "/".join(technical[:2]), change_text(stronger(h or {})[:2])))
    if purity:
        p_before, p_after = purity
        if p_before - p_after > 0.05:
            lines.append(T("细胞类型纯度下降了（{0:.2f} → {1:.2f}）：不同类型可能被混到一起，有过度校正的迹象。", p_before, p_after))
        else:
            lines.append(T("细胞类型纯度基本保持（{0:.2f} → {1:.2f}），没有明显的过度校正。", p_before, p_after))
    return lines
