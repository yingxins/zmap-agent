"""「算一下双细胞分数」: Scrublet and/or scDblFinder on C4 for the selected upload, chosen by the user.

The C4 side is zmap_annotate_c4.py --analysis doublets; this module understands the request, writes the scores into
a NEW upload, and builds the reply: one distribution per method (with the draggable threshold) and, when both ran,
the two scores of every cell against each other.
"""

from collections import Counter
import math
import re

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

ACTION = r"(?:算|计算|检测|鉴定|识别|跑|做|评估|打分)"
CUE = re.compile(ACTION + r"\s*(?:一下|下|一遍)?\s*.{0,16}(?:双细胞|doublet)|(?:双细胞|doublet)\S{0,6}\s*(?:检测|鉴定|识别|分析|打分)|"
                 r"(?<![a-z])(?:run|calculate|compute|detect|identify|score|estimate|call)\b.{0,40}\bdoublets?\b|"
                 r"\bdoublet\s+(?:detection|calling|analysis)\b|scrublet|scdblfinder")
SCRUBLET = re.compile(r"scrublet|(?<![\d.])1(?![\d.])|第一")
SCDBL = re.compile(r"scdbl\s*finder|scdblfinder|(?<![\d.])2(?![\d.])|第二")
BOTH = re.compile(r"都要|两种|两个都|都用|都算|全部|(?<![a-z])(?:both|all)(?![a-z])|(?<![\d.])3(?![\d.])|第三|一起")
MIN_GENES = 1000          # targeted panels (e.g. MERFISH) are not what these methods are built for


def wants_doublets(text):
    return bool(CUE.search(normalized(text)))


def methods_in(text):
    """Methods named in the text: ["scrublet"], ["scdblfinder"], both, or [] when none is named."""
    lower = normalized(text)
    if BOTH.search(lower):
        return ["scrublet", "scdblfinder"]
    found = [name for name, pattern in (("scrublet", r"scrublet"), ("scdblfinder", r"scdbl\s*finder")) if re.search(pattern, lower)]
    return found


def choice_in(text):
    """An answer to the method question: also accepts 1 / 2 / 3."""
    lower = normalized(text)
    if BOTH.search(lower) or (SCRUBLET.search(lower) and SCDBL.search(lower)):
        return ["scrublet", "scdblfinder"]
    if SCRUBLET.search(lower):
        return ["scrublet"]
    if SCDBL.search(lower):
        return ["scdblfinder"]
    return None


def question(name):
    return T("用哪种方法算 {0} 的双细胞分数？\n1　Scrublet（scanpy 自带，快）\n2　scDblFinder（R/Bioconductor，基准比较中通常更准）\n3　两种都要：分别给出分布图，并对照同一细胞在两种方法中的得分\n回复 1、2、3 或方法名即可。", name)


def plan_arguments(base, methods, sample_key, rscript):
    return base + ["--analysis", "doublets", "--methods", ",".join(methods), "--sample-key", sample_key or "",
                   "--rscript", rscript if "scdblfinder" in methods else ""]


def file_facts(path):
    """(count layer or None, n cells, n genes, sample column or None)."""
    import h5py
    from zmap_annotate import count_layer
    from zmap_lexicon import lexicon_for

    layer, n_cells = count_layer(path)
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        samples = [c for c in lexicon.resolve_role("sample") if c.kind == "category" and len(c.labels) >= 1]
        return layer, n_cells, lexicon.rows["var"], (samples[0].name if samples else None)


# ───────────────────────────── results ─────────────────────────────

COLUMNS = {   # TSV column → (obs column, kind)
    "scrublet_score": ("doublet_score_scrublet", "float"),
    "scrublet_call": ("doublet_scrublet", "category"),
    "scdblfinder_score": ("doublet_score_scdblfinder", "float"),
    "scdblfinder_class": ("doublet_class_scdblfinder", "category"),
}


def write_doublets(root, source, rows, record):
    """New upload with the score columns added to obs (same writer as the ZMAP annotation)."""
    from zmap_annotate import write_annotated

    return write_annotated(root, source, rows, record, columns=COLUMNS, suffix="__doublets",
                           history_key="zmap_doublet_history", tool="scrublet / scDblFinder")


def _spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1]) if len(a) > 2 else float("nan")


def summarise(rows, sample_labels=None):
    """(message lines, table, agreement chart or None)."""
    n = len(rows)
    lines, per_method = [], {}
    if "scrublet_call" in rows[0]:
        calls = np.asarray([row["scrublet_call"] == "True" for row in rows])
        per_method["Scrublet"] = calls
    if "scdblfinder_class" in rows[0]:
        calls = np.asarray([row["scdblfinder_class"] == "doublet" for row in rows])
        per_method["scDblFinder"] = calls
    for name, calls in per_method.items():
        lines.append(T("{0}：{1:,} 个细胞判为双细胞（{2:.1%}）。", name, int(calls.sum()), calls.mean() if n else 0))
    table = None
    smallest = min(Counter(sample_labels).values()) if sample_labels else n
    if smallest < 500:
        lines.append(T("注意：{0}只有 {1:,} 个细胞，两种方法在这么少的细胞上估计都不太稳定，结果宜作参考。",
                       T("最小的样本") if sample_labels else T("整份数据"), smallest))
    if sample_labels is not None:
        groups = sorted(set(sample_labels))
        headings = [T("样本"), T("细胞数")] + [T("{0} 双细胞", name) for name in per_method]
        table_rows = []
        for group in groups:
            mask = np.asarray([label == group for label in sample_labels])
            table_rows.append([group, f"{int(mask.sum()):,}"] + [f"{int(calls[mask].sum()):,}（{calls[mask].mean():.1%}）"
                                                                 for calls in per_method.values()])
        table = {"headings": headings, "rows": table_rows, "note": T("每个样本分开计算。")}
    chart = None
    if len(per_method) == 2:
        a, b = (np.asarray([float(row[key]) for row in rows]) for key in ("scrublet_score", "scdblfinder_score"))
        ca, cb = per_method["Scrublet"], per_method["scDblFinder"]
        both, only_a, only_b = int((ca & cb).sum()), int((ca & ~cb).sum()), int((~ca & cb).sum())
        rho = _spearman(a, b)
        lines.append(T("两种方法都判为双细胞的 {0:,} 个，只有 Scrublet 判的 {1:,} 个，只有 scDblFinder 判的 {2:,} 个；两种得分的 Spearman 相关为 {3:.2f}。",
                       both, only_a, only_b, rho))
        agreement = {"headings": ["", T("scDblFinder：双细胞"), T("scDblFinder：单细胞")],
                     "rows": [[T("Scrublet：双细胞"), f"{both:,}", f"{only_a:,}"],
                              [T("Scrublet：单细胞"), f"{only_b:,}", f"{int((~ca & ~cb).sum()):,}"]]}
        table = agreement if table is None else {**table, "note": table["note"] + " " + T("两种方法的交叉表见图下方的说明。")}
        group = np.where(ca & cb, 0, np.where(ca, 1, np.where(cb, 2, 3)))
        chart = {"kind": "score_compare", "x_label": T("Scrublet 得分"), "y_label": T("scDblFinder 得分"),
                 "x": [round(v, 5) for v in a], "y": [round(v, 5) for v in b], "group": group.tolist(),
                 "groups": [T("两种都判为双细胞"), T("只有 Scrublet"), T("只有 scDblFinder"), T("都判为单细胞")],
                 "ids": [row["cell_id"] for row in rows], "samples": list(sample_labels) if sample_labels is not None else None,
                 "rho": None if math.isnan(rho) else round(rho, 3), "agreement": agreement}
    return lines, table, chart
