"""Common pitfalls of single-cell analyses, flagged where they happen: in the plan before a step runs, and in its
result. Each warning names what was seen in this data, why it matters and what to do, and the tutorial or paper it
follows. Nothing here blocks a step: the user decides.

Sources
    squair      Squair et al. 2021, Nat Commun 12:5692 — cells as replicates (pseudoreplication) give false
                discoveries; pseudobulk methods that account for between-replicate variation do not
    bestprac    Heumos et al. 2023, Nat Rev Genet (sc-best-practices.org) — replicates, pseudobulk, QC, DA
    osca        OSCA (Bioconductor): QC per batch with MAD, diagnosing cell-type loss; composition bias of library
                size normalisation
    doubledip   Song et al. 2023 (ClusterDE), and Seurat's own warning — markers of clusters found on the same data
    propeller   Phipson et al. 2022 (speckle / propeller vignette); Büttner et al. 2021 (scCODA) — replicates and
                compositionality of cell-type proportions
    enrich      Wijesooriya et al. 2022, PLoS Comput Biol; Timmons et al. 2015, Genome Biol — background lists and
                multiple testing in enrichment analysis
"""

import re

from zmap_i18n import T

SOURCES = {
    "squair": "Squair et al. 2021, Nat Commun",
    "bestprac": "sc-best-practices (Heumos et al. 2023, Nat Rev Genet)",
    "osca": "OSCA, Bioconductor",
    "doubledip": "Song et al. 2023 (ClusterDE); Seurat FindMarkers",
    "propeller": "Phipson et al. 2022 (propeller); Büttner et al. 2021 (scCODA)",
    "enrich": "Wijesooriya et al. 2022, PLoS Comput Biol; Timmons et al. 2015, Genome Biol",
}
BATCH_NAMES = re.compile(r"batch|lane|run|plate|chip|library|seq(?:uencing)?_?(?:run|date)|date|experiment|批次|实验", re.I)
CLUSTER_NAMES = re.compile(r"leiden|louvain|cluster|seurat_clusters|kmeans|聚类", re.I)

FEW_CELLS = 30           # a group of cells below this: Wilcoxon results are fragile
VERY_FEW_CELLS = 10
FEW_SAMPLES = 3          # replicates per group below this: pseudobulk / DA have little power
LOPSIDED = 4             # one side of the volcano this many times the other
LOPSIDED_MIN = 30        # … once there are at least this many significant genes
MANY_DE = 0.25           # share of tested genes called significant
TINY_P = 1e-50
FEW_LIST = 10            # ORA list shorter than this
QC_TYPE_LOSS = 0.5       # a cell type losing more than this share at QC
QC_TOTAL_LOSS = 0.4


def item(text, *sources, kind=""):
    return {"text": text, "sources": list(sources), "kind": kind}


def block(items):
    """The warnings as a reply section ('' when there are none)."""
    if not items:
        return ""
    lines = ["### " + T("⚠️ 可能的坑")]
    for entry in items:
        cited = "; ".join(SOURCES[s] for s in entry["sources"] if s in SOURCES)
        lines.append(f"· {entry['text']}" + (T("（参考：{0}）", cited) if cited else ""))
    return "\n".join(lines)


def _levels(values):
    return {str(v) for v in values if v is not None}


def confounded_batches(columns, condition, groups, skip=()):
    """Batch-like columns whose every level sits in one compared group, one level per group: the comparison is
    then also a comparison of batches."""
    if condition not in columns:
        return []
    out = []
    labels = columns[condition]
    for name, values in columns.items():
        if name == condition or name in skip or not BATCH_NAMES.search(name):
            continue
        owner = {}
        for batch, group in zip(values, labels):
            if batch is None or group is None:
                continue
            owner.setdefault(str(batch), set()).add(str(group))
        compared = {str(g) for g in groups if g is not None}
        in_compared = {b: g & compared for b, g in owner.items() if g & compared}
        if len(compared) >= 2 and in_compared and all(len(g) == 1 for g in in_compared.values()):
            per_group = {g: sum(1 for v in in_compared.values() if g in v) for g in compared}
            if all(n == 1 for n in per_group.values()):
                out.append(name)
    return out


# ───────────────────────────── differential expression ─────────────────────────────

def de_plan(plan):
    """Before DE runs: replicates, method, cells per group, cell types mixed, batch = condition (plan["confounded"],
    found when the plan was made)."""
    out = []
    reference, test = plan["groups"]
    pseudobulk = plan["method"] in ("pydeseq2", "edger")
    samples = plan.get("samples") or {}
    if plan["method"] == "wilcoxon" and reference is not None:
        if plan.get("sample_key"):
            out.append(item(T("obs.{0} 是生物学重复（{1}），Wilcoxon 却把每个细胞当成独立重复（pseudoreplication）："
                              "p 值会偏小，没有真实差异时也能检出几百个基因。比较两个条件时建议用 pseudobulk（说「用 PyDESeq2」或「用 edgeR」）。",
                              plan["sample_key"], "、".join(f"{g} {n}" for g, n in samples.items())), "squair", "bestprac"))
        else:
            out.append(item(T("没有找到生物学重复（每组至少 2 个样本的列）：结果只说明这批细胞之间的差异，样本之间的差别和条件的效应分不开，"
                              "不能直接推广到「{0} 和 {1} 两个条件」。如果有样本列，说「样本列 <列名>」后可以做 pseudobulk。", test, reference),
                            "squair", "bestprac"))
    if pseudobulk and samples:
        few = {g: n for g, n in samples.items() if n < FEW_SAMPLES}
        if few:
            out.append(item(T("每组的生物学重复偏少（{0}）：pseudobulk 估计组内方差靠样本数，每组少于 {1} 个样本时检验力低、结果不稳定，"
                              "没有显著基因也不代表没有差异。", "、".join(f"{g} {n}" for g, n in few.items()), FEW_SAMPLES),
                            "bestprac"))
    cells = plan.get("group_cells") or {}
    small = {g: n for g, n in cells.items() if n < FEW_CELLS}
    if small:
        out.append(item(T("有的组细胞很少（{0}）：少于 {1} 个细胞时检验结果容易被几个细胞左右，{2}",
                          "、".join(f"{g} {n:,}" for g, n in small.items()), FEW_CELLS,
                          T("少于 {0} 个基本没法解读。", VERY_FEW_CELLS) if min(small.values()) < VERY_FEW_CELLS else
                          T("看 log2FC 时要结合检出比例。")), "bestprac"))
    if (plan["method"] == "wilcoxon" and plan.get("celltype_key") and not plan.get("filters")
            and plan.get("celltype_key") != plan.get("condition_key") and reference is not None):
        out.append(item(T("没有分细胞类型就比较两个条件：如果两组的细胞类型组成不同，差异基因可能只是在反映细胞类型比例的差别。"
                          "可以先做差异丰度，或者只看一种细胞，例如「{0} 里 {1} 和 {2} 的差异表达」。",
                          T("某个 {0}", plan["celltype_key"]), test, reference), "squair", "bestprac"))
    if reference is not None:
        for name in plan.get("confounded") or ():
            out.append(item(T("obs.{0} 和比较的分组完全重合（每组只有一个 {0}）：差异分不清是来自条件还是来自批次，换方法也解决不了。",
                              name), "bestprac"))
    return out


def de_result(up, down, tested, min_p=None, method="wilcoxon", replicates=False, cell_type=""):
    """After DE: a lopsided volcano, very many DE genes, p-values far too small."""
    out = []
    where = T("{0}：", cell_type) if cell_type else ""
    total = up + down
    if total >= LOPSIDED_MIN and max(up, down) >= LOPSIDED * max(min(up, down), 1):
        side = T("上调") if up > down else T("下调")
        out.append(item(T("{0}火山图两边很不对称（上调 {1}，下调 {2}，几乎都是{3}）。这可以是真实的生物学，但也常见于："
                          "两组测序深度或总 RNA 量不同（按总 counts 归一化的 composition bias），或者两组的细胞类型组成不同。"
                          "建议看 MA 图（应以 0 为中心）、比较两组每个细胞的总 counts，并分细胞类型比较。",
                          where, up, down, side), "osca", "bestprac"))
    if tested >= 500 and total > MANY_DE * tested:
        out.append(item(T("{0}{1:,} 个检验的基因里有 {2:,} 个（{3:.0%}）显著，比例很高。{4}",
                          where, tested, total, total / tested,
                          T("按细胞检验时这常常是 p 值膨胀，而不是这么多基因真的有差异；请重点看 log2FC 大、检出比例差别大的基因。")
                          if method == "wilcoxon" else T("请检查两组是否混了不同的细胞类型或批次。")),
                        "squair"))
    if method == "wilcoxon" and min_p is not None and 0 <= min_p < TINY_P:
        out.append(item(T("{0}最小的 p 值小于 {1:g}：这是细胞数多、把细胞当成独立样本的结果，不代表效应大，也不能当成条件之间的证据强度。",
                          where, TINY_P) + (T("有生物学重复时用 pseudobulk 更可靠。") if replicates else ""), "squair"))
    if method in ("pydeseq2", "edger") and total == 0:
        out.append(item(T("{0}没有显著基因：样本少时 pseudobulk 检验力有限，没有显著不等于没有差异。", where), "bestprac",
                        kind="none"))
    return out


def pseudobulk_result(plan, summaries):
    """Per cell type of a pseudobulk table."""
    out = []
    for s in summaries:
        out += [x for x in de_result(s["up"], s["down"], s["tested"], method=plan["method"], cell_type=s["cell_type"])
                if x["kind"] != "none"]
    if summaries and all(s["up"] + s["down"] == 0 for s in summaries):
        out += de_result(0, 0, 0, method=plan["method"])
    samples = plan.get("samples") or {}
    few = {g: n for g, n in samples.items() if n < FEW_SAMPLES}
    if few:
        out.append(item(T("每组样本少（{0}）：这些结果的可重复性要打折扣，最好用更多生物学重复验证。",
                          "、".join(f"{g} {n}" for g, n in few.items())), "bestprac"))
    return out[:8]


def markers(column, groups):
    """One-vs-rest marker genes: groups = [(group, n_cells, n_hits)]."""
    out = []
    if CLUSTER_NAMES.search(column):
        out.append(item(T("obs.{0} 看起来是用同一份数据聚类得到的：再用这份数据找每个簇的 marker 是「double dipping」，p 值会严重偏小，"
                          "即使簇本身是假的也能找到「显著」的 marker。这些 p 值只适合用来排序，不能当成簇存在的证据。", column), "doubledip"))
    small = [(g, n) for g, n, _ in groups if n < FEW_CELLS]
    if small:
        out.append(item(T("有的组细胞很少（{0}）：它们的 marker 不稳定。", "、".join(f"{g} {n:,}" for g, n in small[:8])), "bestprac"))
    return out


# ───────────────────────────── differential abundance ─────────────────────────────

def da_plan(plan):
    out = []
    samples = plan.get("samples") or {}
    few = {g: n for g, n in samples.items() if n < FEW_SAMPLES}
    if few:
        out.append(item(T("差异丰度的重复单位是样本，不是细胞：每组少于 {0} 个样本（{1}）时，比例的变化很难和样本之间的波动区分开，"
                          "检验力低、结果不稳定。多加细胞帮助不大，多加样本才有用。", FEW_SAMPLES,
                          "、".join(f"{g} {n}" for g, n in few.items())), "propeller", "bestprac"))
    if plan["method"] in ("propeller",):
        out.append(item(T("细胞类型比例加起来是 1：一种细胞大量增加时，其他类型即使绝对数量没变，比例也会下降。"
                          "propeller 逐个类型检验，结果要结合这一点看；scCODA 用组成模型考虑了这一点。"), "propeller"))
    return out


# ───────────────────────────── pathway enrichment ─────────────────────────────

def enrichment_plan(plan, summary=None):
    out = []
    if plan["source"] == "genes":
        out.append(item(T("给的是一串基因，没有实验里检测到的基因作背景：背景用的是数据库里所有有注释的基因，会让富集看起来更显著。"
                          "如果这些基因来自你的数据，最好先做差异表达，再在它的结果上做富集（背景就是检测过的基因）。"), "enrich"))
    if plan["source"] == "de" and plan.get("de_method") == "wilcoxon":
        out.append(item(T("这次差异表达是按细胞的 Wilcoxon 检验：显著基因列表和 GSEA 的排序都基于偏小的 p 值，富集结果会更「显著」；"
                          "有生物学重复时，在 pseudobulk 结果上做更可靠。"), "squair", "enrich"))
    for entry in summary or []:
        for which, n in (entry.get("lists") or {}).items():
            if "ora" in plan["methods"] and 0 < n < FEW_LIST:
                name = {"up": T("上调"), "down": T("下调"), "genes": T("基因")}.get(which, which)
                out.append(item(T("{0}ORA 的{1}列表只有 {2} 个基因：检验力很低，一两个基因就能让一条通路「显著」。",
                                  T("{0}：", entry["unit"]) if entry.get("unit") else "", name, n), "enrich", kind="list"))
            if "ora" in plan["methods"] and n == 0 and which in ("up", "down"):
                out.append(item(T("{0}没有{1}的显著基因，ORA 这一侧没有输入；可以放宽 FDR / log2FC，或只看 GSEA。",
                                  T("{0}：", entry["unit"]) if entry.get("unit") else "",
                                  T("上调") if which == "up" else T("下调")), "enrich", kind="list"))
    return out[:6]


# ───────────────────────────── QC and doublets ─────────────────────────────

def qc_view(columns):
    """Fixed thresholds over several samples."""
    samples = [name for name, values in columns.items()
               if re.search(r"sample|batch|replicate|fish|embryo|library|样本|批次", name, re.I) and 2 <= len(_levels(values)) <= 200]
    if samples:
        name = samples[0]
        return [item(T("文件里有多个样本（obs.{0}，{1} 个）：同一个固定阈值会对测序深度低的样本更严。"
                       "看分布时留意各样本是否分开成几群；常用做法是按样本用 MAD（例如中位数 ± 3 MAD）定阈值。",
                       name, len(_levels(columns[name]))), "osca", "bestprac")]
    return []


def qc_saved(columns, keep_cells):
    """After filtering: a whole cell type lost, or most of the cells."""
    out = []
    total = len(keep_cells)
    removed = total - int(keep_cells.sum())
    if total and removed / total > QC_TOTAL_LOSS:
        out.append(item(T("去掉了 {0:.0%} 的细胞：阈值可能太严。QC 应该去掉坏细胞，而不是去掉一类真实的细胞。", removed / total), "osca"))
    from zmap_differential import CELLTYPE_NAMES

    for name, values in columns.items():
        if not CELLTYPE_NAMES.search(name) or CLUSTER_NAMES.search(name):
            continue
        lost = []
        counts = {}
        for value, kept in zip(values, keep_cells):
            if value is None:
                continue
            entry = counts.setdefault(str(value), [0, 0])
            entry[0] += 1
            entry[1] += 0 if kept else 1
        for label, (n, gone) in counts.items():
            if n >= 20 and gone / n > QC_TYPE_LOSS:
                lost.append((label, gone / n, n))
        if lost:
            lost.sort(key=lambda x: -x[1])
            out.append(item(T("按 obs.{0}，有的细胞类型大部分被去掉了：{1}。有些细胞类型本来基因数或 counts 就低（例如红细胞、"
                              "某些小细胞），这样的阈值会把整类细胞去掉，可以放宽阈值或按细胞类型检查。", name,
                              "、".join(f"{label} {share:.0%}（{n:,}）" for label, share, n in lost[:6])), "osca"))
            break
    return out


def doublets(sample_key):
    if sample_key:
        return []
    return [item(T("没有找到样本列：双细胞应按样本（每次上样）分别计算，不同样本混在一起算会把样本之间的差别当成双细胞的信号。"
                   "如果有样本列，说「样本列 <列名>」。"), "bestprac")]


__all__ = ["block", "de_plan", "de_result", "pseudobulk_result", "markers", "da_plan", "enrichment_plan", "qc_view",
           "qc_saved", "doublets", "confounded_batches", "SOURCES"]
