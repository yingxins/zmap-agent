"""「评估一下批次效应」: scIB metrics (scib-metrics on C4) for the selected upload.

The C4 side is zmap_annotate_c4.py --analysis batch: the scib-metrics Benchmarker on an unintegrated PCA baseline
plus the file's own embeddings (iLISI, kBET, graph connectivity, PCR comparison, BRAS; cLISI, label silhouette,
KMeans NMI/ARI, isolated labels), and, per embedding, how much of its variance the batch labels explain
(principal component regression). This module understands the request, chooses the columns, and builds the reply.
Nothing is written back into the h5ad; the table is saved as a CSV in exports/.
"""

import csv
import re
from pathlib import Path

import numpy as np

from zmap_i18n import T, current
from zmap_metadata import normalized

HERE = Path(__file__).resolve().parent
EXPORTS = HERE / "exports"
CUE = re.compile(
    r"批次效应|批次影响|批次差异|去批次|批次校正|批次矫正|批次整合|批次混合|整合效果|整合质量|"
    r"(?<![a-z])(?:batch[\s_-]*(?:effects?|correction|mixing|integration|removal)|scib|scib[\s_-]*metrics|i?lisi|clisi|kbet|"
    r"integration\s+(?:quality|benchmark\w*|metrics?|scores?)|benchmark\w*\s+(?:the\s+)?integration)(?![a-z])", re.I)
SKIP_EMBEDDING = re.compile(r"umap|tsne|t_sne|draw_graph|spatial|zmap|fa2|phate", re.I)
MISSING = {"nan", "none", "", "unassigned", "unknown", "na"}

# Metric → (group, Chinese name, English name)
METRICS = (
    ("iLISI", "batch"), ("KBET", "batch"), ("Graph connectivity", "batch"), ("PCR comparison", "batch"), ("BRAS", "batch"),
    ("cLISI", "bio"), ("Silhouette label", "bio"), ("KMeans NMI", "bio"), ("KMeans ARI", "bio"), ("Isolated labels", "bio"),
    ("Batch correction", "aggregate"), ("Bio conservation", "aggregate"), ("Total", "aggregate"),
)


# 「benchmark it」 right after a Harmony run: a bare benchmark request with nothing else named.
BARE_BENCHMARK = re.compile(r"\s*(?:please\s+|can you\s+|let'?s\s+)?(?:run\s+(?:a|the)\s+)?benchmark(?:ing)?"
                            r"(?:\s+(?:it|this|that|them|the\s+(?:results?|correction|harmony(?:\s+result)?)))?\s*[.!?]?\s*|"
                            r"\s*(?:跑|做|算)(?:一下|个)?\s*benchmark\s*|\s*benchmark\s*一下\s*", re.I)


def wants_batch(text):
    lowered = normalized(text)
    return bool(CUE.search(lowered) or BARE_BENCHMARK.fullmatch(lowered))


# ───────────────────────────── which metrics ─────────────────────────────
# Option number → the metric groups it switches on (C4 side: ilisi, kbet, scib_batch, bio, pcr).
OPTIONS = {1: {"ilisi"}, 2: {"kbet"}, 3: {"pcr"}, 4: {"scib_batch"}, 5: {"bio"},
           6: {"ilisi", "kbet", "scib_batch", "bio", "aggregate"},
           7: {"ilisi", "kbet", "scib_batch", "bio", "aggregate", "pcr"}}     # full scIB = everything
RECOMMENDED = (1, 2, 3, 7)
SELECT_ALL = 7
NAMED = (   # words naming metrics directly; a request that names some needs no menu
    (re.compile(r"(?<![a-z])ilisi(?![a-z])", re.I), {1}),
    (re.compile(r"(?<![a-z])kbet(?![a-z])", re.I), {2}),
    (re.compile(r"scib\s*全套|全套|全部指标|所有指标|(?<![a-z])(?:full\s+scib|all\s+(?:the\s+)?(?:scib\s+)?metrics)(?![a-z])", re.I), {SELECT_ALL}),
    (re.compile(r"(?<![a-z])pcr(?!\s*comparison)(?![a-z])|主成分回归|解释了?多少方差|方差解释|(?<![a-z])(?:principal\s+component\s+regression|variance\s+explained)(?![a-z])", re.I), {3}),
    (re.compile(r"graph\s*connectivity|pcr\s*comparison|(?<![a-z])bras(?![a-z])|(?<![a-z])asw(?![a-z])|其余批次指标|其他批次指标", re.I), {4}),
    (re.compile(r"生物信号|生物学信号|(?<![a-z])(?:bio(?:logical)?\s+conservation|clisi|nmi|ari|isolated\s+labels?)(?![a-z])", re.I), {5}),
    (re.compile(r"总分|汇总|综合分|(?<![a-z])(?:aggregate|total\s+score|overall\s+score)(?![a-z])", re.I), {6}),
    (re.compile(r"全选|全部都要", re.I), {SELECT_ALL}),
)


def named_metrics(text):
    """Option numbers the text names outright (no menu needed), or an empty set."""
    lowered = normalized(text)
    found = set()
    for pattern, numbers in NAMED:
        if pattern.search(lowered):
            found |= numbers
    return found


DIGITS_ONLY = re.compile(r"\s*(?:选|选择|选项|要|用|就|我选|我要|option|options|pick|choose)?\s*"
                         r"[\d\s,，、;；/+和与及&]*(?:and[\s\d,，]*)*[\d\s,，、;；/+和与及&]*[.。!！]?\s*", re.I)


def menu_answer_attempt(text):
    """「123」「1 2 3」「1,2,3」「选 1 和 3」: an answer made of option digits, with or without separators."""
    return bool(re.search(r"\d", text)) and bool(DIGITS_ONLY.fullmatch(text))


def choice_in(text):
    """The answer to the metric menu: option numbers, or None when the text does not answer it.
    Digits are options one by one, spaced or not: 「123」 = 「1 2 3」 (there is no option 12)."""
    lowered = normalized(text)
    if menu_answer_attempt(lowered):
        digits = re.findall(r"\d", lowered)
        if digits and all(d in "1234567" for d in digits):
            return {int(d) for d in digits}
        return None
    if re.search(r"推荐|默认|(?<![a-z])(?:recommended|default)(?![a-z])", lowered):
        return set(RECOMMENDED) | {n for n in map(int, re.findall(r"(?<![\d.])[1-7](?![\d.])", lowered))}
    if re.search(r"全选|全部|都要|都算|所有|(?<![a-z])(?:all|everything)(?![a-z])", lowered):
        return {SELECT_ALL}
    numbers = {int(n) for n in re.findall(r"(?<![\d.])[1-7](?![\d.])", lowered)}
    return (numbers | named_metrics(text)) or None


def groups_for(numbers):
    groups = set()
    for n in numbers:
        groups |= OPTIONS[n]
    return sorted(groups)


def menu(name):
    return T("想用哪些指标评估 {0} 的批次效应？（可多选，★ 为推荐）\n"
             "1　iLISI ★　邻域里批次混得匀不匀\n"
             "2　kBET ★　邻域里的批次比例和整体是否一致\n"
             "3　PCR ★　批次标签解释了多少方差\n"
             "4　其余批次指标　graph connectivity、PCR comparison、BRAS\n"
             "5　生物信号保留　cLISI、silhouette label、KMeans NMI/ARI、isolated labels\n"
             "6　汇总分数　批次校正分、生物信号保留分和总分（0.4 × 批次 + 0.6 × 生物；需要同时算批次和生物指标）\n"
             "7　scIB 全套（全选）★　以上全部\n"
             "回复数字（例如「1 2 3」）、「推荐」或「全选」。想先了解某个指标，可以问「iLISI 是什么意思」。", name)


def metric_names(groups):
    names = {"ilisi": "iLISI", "kbet": "kBET", "scib_batch": T("graph connectivity、PCR comparison、BRAS"),
             "bio": T("生物信号保留（cLISI、silhouette label、KMeans NMI/ARI、isolated labels）"), "pcr": T("PCR（批次解释的方差）"),
             "aggregate": T("汇总分数（批次校正分、生物信号保留分、总分）")}
    return _join(names[g] for g in ("ilisi", "kbet", "scib_batch", "bio", "aggregate", "pcr") if g in groups)


# ───────────────────────────── what the metrics mean ─────────────────────────────

EXPLAIN = re.compile(
    r"什么意思|是什么|啥意思|含义|意义|怎么(?:看|理解|解释|读|算)|如何(?:理解|解释|看)|范围|区间|取值|多少算|多高|多低|"
    r"越高|越低|高好|低好|好还是|代表什么|说明什么|原理|定义|"
    r"(?<![a-z])(?:what\s+(?:does|do|is|are)|mean(?:s|ing)?|range|interpret\w*|how\s+(?:to|do\s+i|should\s+i)\s+read|"
    r"good\s+value|higher|lower|defin\w+|explain)(?![a-z])", re.I)
GLOSSARY = (   # key, pattern, Chinese text (English in i18n/en.json)
    ("ilisi", r"(?<![a-z])ilisi(?![a-z])"),
    ("clisi", r"(?<![a-z])clisi(?![a-z])"),
    ("kbet", r"(?<![a-z])kbet(?![a-z])"),
    ("graph", r"graph\s*connectivity|图连通"),
    ("pcr_comparison", r"pcr\s*comparison"),
    ("pcr", r"(?<![a-z])pcr(?!\s*comparison)(?![a-z])|主成分回归|批次解释(?:的)?方差|batch\s+variance"),
    ("bras", r"(?<![a-z])(?:bras|asw|batch\s+asw|silhouette\s+batch)(?![a-z])"),
    ("silhouette", r"silhouette\s*label|cell[\s-]*type\s+asw|轮廓"),
    ("nmi_ari", r"(?<![a-z])(?:nmi|ari)(?![a-z])"),
    ("isolated", r"isolated\s*labels?|孤立标签"),
    ("aggregate", r"总分|汇总|(?<![a-z])(?:total|aggregate|batch\s+correction\s+score|bio\s+conservation\s+score)(?![a-z])"),
    ("lisi", r"(?<![a-z])lisi(?![a-z])"),
    ("scib", r"(?<![a-z])scib(?![a-z])"),
)
# Menu entries that name a group of metrics, and the option numbers themselves (「4 是什么意思」).
GROUPS = (
    (r"(?:其余|其他|别的)批次指标|(?<![a-z])(?:other|remaining|rest\s+of\s+the)\s+batch\s+metrics?(?![a-z])",
     ["graph", "pcr_comparison", "bras"]),
    (r"生物信号(?:保留)?(?!分)|(?<![a-z])bio(?:logical)?[\s-]*(?:conservation|signal)(?!\s+score)(?![a-z])",
     ["clisi", "silhouette", "nmi_ari", "isolated"]),
    (r"scib\s*全套|(?<![a-z])full\s+scib(?![a-z])", ["scib"]),
)
OPTION_KEYS = {1: ["ilisi"], 2: ["kbet"], 3: ["pcr"], 4: ["graph", "pcr_comparison", "bras"],
               5: ["clisi", "silhouette", "nmi_ari", "isolated"], 6: ["aggregate"], 7: ["scib"]}
OPTION_REFERENCE = re.compile(r"(?:选项|第|option|#)\s*([1-7])|^\s*([1-7])\s*(?:是|号|项|指|代表|is|means?|stands|=)", re.I)


def _keys(lowered):
    keys = [key for key, pattern in GLOSSARY if re.search(pattern, lowered, re.I)]
    for pattern, group in GROUPS:
        if re.search(pattern, lowered, re.I):
            keys += [key for key in group if key not in keys]
    for match in OPTION_REFERENCE.finditer(lowered):
        keys += [key for key in OPTION_KEYS[int(match.group(1) or match.group(2))] if key not in keys]
    if "lisi" in keys and ({"ilisi", "clisi"} & set(keys)):
        keys.remove("lisi")
    return keys


def _entry(key):
    return {
        "ilisi": T("iLISI（integration LISI，Korsunsky 等 2019，Harmony 论文）：对每个细胞，看它的近邻（按困惑度加权的 kNN）里"
                   "“等效有几个批次”。原始值在 1 到批次数 B 之间，1 表示邻居全来自同一个批次。scIB 取所有细胞的中位数再缩放成 "
                   "(iLISI − 1)/(B − 1)，范围 0–1，越高说明批次混得越匀。注意：如果各批次本身含的细胞类型就不同，不可能也不应该混到 1。"),
        "clisi": T("cLISI（cell-type LISI）：同样的计算，但看的是细胞类型标签。原始值 1 到类型数 C，1 表示邻居都是同一类。"
                   "scIB 缩放成 (C − cLISI)/(C − 1)，范围 0–1，越高说明同类细胞聚在一起（生物信号保留得好）。"),
        "kbet": T("kBET（k-nearest-neighbour batch effect test，Büttner 等 2019）：在每个细胞的 k 个近邻里做卡方检验，"
                  "看批次比例是否和全体一致；接受率 = 没被拒绝的邻域所占比例。范围 0–1，越高越好（批次混合越像随机）。"
                  "scIB 按细胞类型分别算再平均（kbet_per_label，避免把细胞类型组成差异当成批次效应）。对邻域大小和批次大小不均比较敏感。"),
        "graph": T("Graph connectivity：对每种细胞类型，只保留这类细胞在 kNN 图上的子图，算最大连通分量占这类细胞的比例，再对类型取平均。"
                   "范围 0–1，越高说明同一类细胞跨批次连成一片，没有被批次拆开。"),
        "pcr_comparison": T("PCR comparison：先用主成分回归算批次在校正前的 PCA（文件里未校正的 X_pca）和校正后的嵌入里各解释多少方差，"
                            "再算 (校正前 − 校正后)/校正前。范围 0–1（变大会截到 0），越高说明校正去掉的批次方差越多；X_pca 自身恒为 0。"),
        "pcr": T("PCR（principal component regression）：对每个主成分，用批次标签做回归得到 R²，再按该主成分解释的方差加权求和，"
                 "得到“批次标签解释了嵌入里多少比例的方差”。范围 0–1（这里显示成百分比），越低说明批次效应越弱。"
                 "经验上几个百分点算弱，超过 10–20% 通常算明显，但要结合实验设计看（批次和处理重叠时会偏高）。"),
        "bras": T("BRAS（batch removal adapted silhouette）：scib-metrics 新版用来替代 batch ASW 的指标。在每种细胞类型内，"
                  "把批次当作“簇”算轮廓系数并做了修正，再转换成 0–1，越高说明同类细胞里看不出批次分开。"),
        "silhouette": T("Silhouette label（cell-type ASW）：按细胞类型标签算平均轮廓宽度，原始范围 −1 到 1，scIB 缩放成 (ASW + 1)/2，"
                        "范围 0–1，越高说明不同细胞类型分得越开。"),
        "nmi_ari": T("NMI / ARI：把嵌入用 KMeans 聚成和细胞类型同样多的簇，再和细胞类型标签比较。NMI 范围 0–1；ARI 最大为 1，"
                     "随机时约为 0（可能略小于 0）。都是越高越好，说明聚类结构和注释一致。"),
        "isolated": T("Isolated labels：只出现在最少几个批次里的细胞类型（往往是稀有类型），看它们在嵌入里是否仍然和别的类型分得开"
                      "（scib-metrics 用轮廓系数衡量）。范围 0–1，越高说明去批次没有把稀有类型并进别的类型里。"),
        "aggregate": T("汇总分数：批次校正分 = 所选批次指标的平均，生物信号保留分 = 生物指标的平均，总分 = 0.4 × 批次校正 + 0.6 × 生物信号保留"
                       "（scIB 论文的加权方式）。都在 0–1，越高越好。这里没有做跨嵌入的 min-max 缩放，所以可以和别的数据比较大小，但别把小差异看得太重。"),
        "lisi": T("LISI（local inverse Simpson's index）：近邻里标签的“等效个数”。按批次算就是 iLISI（越高越好），按细胞类型算就是 cLISI"
                  "（scIB 缩放后也是越高越好）。"),
        "scib": T("scIB（single-cell integration benchmarking，Luecken 等 2022, Nature Methods）是评估单细胞数据整合的一套指标："
                  "一半看批次去得干不干净（iLISI、kBET、graph connectivity、PCR comparison、batch ASW/BRAS），一半看生物信号有没有保住"
                  "（cLISI、细胞类型 ASW、NMI/ARI、isolated labels 等），总分 = 0.4 × 批次 + 0.6 × 生物。这里用的是它的 Python 实现 scib-metrics。"),
    }[key]


def wants_explanation(text, after_result=False):
    lowered = normalized(text)
    if not EXPLAIN.search(lowered):
        return False
    if _keys(lowered):
        return True
    return after_result and bool(re.search(r"这些指标|这些分数|每个指标|各个指标|(?<![a-z])(?:these|each|the)\s+(?:metrics?|scores?)(?![a-z])", lowered, re.I))


def explain(text):
    lowered = normalized(text)
    keys = _keys(lowered)
    if not keys:
        keys = ["ilisi", "kbet", "graph", "pcr_comparison", "bras", "clisi", "silhouette", "nmi_ari", "isolated", "pcr", "aggregate"]
    lines = [_entry(key) for key in keys]
    return {"message": "\n\n".join(lines), "routing": {"method": "batch_explain", "op": ",".join(keys)}, "local_metadata": True}


# ───────────────────────────── what else is needed ─────────────────────────────

NEXT = re.compile(r"还需要|还要(?:做|看|算)|下一步|接下来|然后(?:呢|做什么)|还(?:能|可以)做什么|还缺什么|怎么改进|怎么办|"
                  r"(?<![a-z])(?:what\s+else|next\s+steps?|what\s+(?:should|do)\s+i\s+do|what\s+do\s+i\s+need|anything\s+else|"
                  r"what\s+now|how\s+(?:to|can\s+i)\s+improve)(?![a-z])", re.I)
INTEGRATED = re.compile(r"harmony|scvi|scanvi|scanorama|bbknn|combat|integrat|mnn|seurat|liger|corrected", re.I)


def wants_next(text):
    return bool(NEXT.search(normalized(text)))


def advice(last=None):
    """What else to do, on both sides (batch effect and biological signal), from the last result when there is one."""
    lines, batch_side, bio_side, todo = assessment(last)
    if todo:                         # what to do next comes first; the rest is the evidence for it
        lines.append(T("下一步："))
        lines += [f"· {item}" for item in todo]
    lines.append(T("批次效应方面："))
    lines += [f"· {item}" for item in batch_side]
    lines.append(T("生物信号方面："))
    lines += [f"· {item}" for item in bio_side]
    return {"message": "\n".join(lines), "routing": {"method": "batch_advice"}, "local_metadata": True}


def assessment(last=None):
    """(lead lines, batch-effect points, biological-signal points, next steps) for the last result, or general advice."""
    lines = []
    batch_side, bio_side, todo = [], [], []
    if last:
        data, spec = last.get("data") or {}, last.get("spec") or {}
        scores = data.get("scores") or {}
        ref = reference_of(data, spec)
        base = scores.get(ref, {}) if ref else {}
        others = [k for k in (data.get("embeddings") or []) if k != ref]
        integrated = [k for k in others if INTEGRATED.search(k)]
        pcr, ilisi, kbet = base.get("PCR batch variance"), base.get("iLISI"), base.get("KBET")
        lines.append(T("根据刚才 {0} 的结果：", last.get("name", "")))
        strong_before = (pcr is not None and pcr > 0.1) or (ilisi is not None and ilisi < 0.4) or (kbet is not None and kbet < 0.5)
        if strong_before and integrated:
            batch_side.append(T("校正前（{0}）批次效应明显（{1}）。", ref, _strength(pcr, ilisi, kbet)))
        elif strong_before:
            batch_side.append(T("校正前（{0}）批次效应明显（{1}）。建议做批次校正（说「去除批次效应」，可选 Harmony、Scanorama、scVI），再用同样的指标比较校正前后。",
                                ref, _strength(pcr, ilisi, kbet)))
        elif pcr is not None or ilisi is not None or kbet is not None:
            batch_side.append(T("校正前（{0}）批次效应不强（{1}）。不一定需要去批次；如果做了，要确认生物信号分数没有因此下降。",
                                ref, _strength(pcr, ilisi, kbet)))
        if integrated:
            found, todo = next_round(scores, base, ref, integrated, spec, last.get("path"))
            batch_side += found
        if not integrated:
            batch_side.append(T("文件里还没有校正后的嵌入（现有：{0}）。只有和校正结果对比，scIB 的 PCR comparison 和总分才有意义；可以说「去除批次效应」。",
                                _join(data.get("embeddings") or [])))
        for note in spec.get("notes") or []:
            if "完全相同" in note or "identical" in note or "same numbers" in note:
                batch_side.append(note)
        if any("重叠" in note or "overlap" in note for note in spec.get("notes") or []):
            batch_side.append(T("批次和处理条件重叠：去批次可能连处理效应一起去掉。最好换成技术批次（测序批、捕获批）当批次列，"
                                "或者只在同一处理条件内部检查批次效应；做处理组比较的差异表达时用原始计数，不要用整合后的嵌入。"))
        totals = {k: scores[k].get("Total") for k in scores if scores[k].get("Total") is not None}
        if totals and ref in totals and len(totals) > 1:
            best = max(totals.values())
            tops = [k for k, v in totals.items() if abs(v - best) < 1e-6]
            if tops == [ref]:
                batch_side.append(T("总分最高的是校正前的 {0}（{1:.2f}）：现有的校正结果没有带来净收益，可以换参数或方法再比较。", ref, best))
            else:
                batch_side.append(T("总分最高的是 {0}（{1:.2f}，校正前的 {2} 是 {3:.2f}）。总分差别小于约 0.02 时，不同嵌入之间的排名不太稳定。",
                                    _join(t for t in tops if t != ref) or ref, best, ref, totals[ref]))
        bios = {k: scores[k].get("Bio conservation") for k in scores if scores[k].get("Bio conservation") is not None}
        if base.get("Bio conservation") is not None:
            worse = [k for k, v in bios.items() if k != ref and v < base["Bio conservation"] - 0.05]
            if worse:
                bio_side.append(T("{0} 的生物信号保留分比校正前的 {1} 低了 0.05 以上，可能去批次过度，把细胞类型差异也抹掉了。", _join(worse), ref))
        bio_names = ("cLISI", "Silhouette label", "KMeans NMI", "KMeans ARI", "Isolated labels")
        best_key = max(bios, key=bios.get) if bios else None
        if best_key is not None:
            row = scores[best_key]
            present = {m: row[m] for m in bio_names if row.get(m) is not None}
            if present:
                low = min(present, key=present.get)
                hint = {"cLISI": T("同类细胞的邻居里混进了别的类型"),
                        "Silhouette label": T("不同细胞类型在嵌入里分得不够开（发育连续体上这很常见）"),
                        "KMeans NMI": T("无监督聚类和注释的划分不一致，可能是注释粒度和数据结构不同"),
                        "KMeans ARI": T("无监督聚类和注释的划分不一致，可能是注释粒度和数据结构不同"),
                        "Isolated labels": T("稀有细胞类型不够独立")}[low]
                bio_side.append(T("{0} 的生物信号保留分 {1:.2f}，其中最低的是 {2}（{3:.2f}）：{4}。", best_key,
                                  bios[best_key], low, present[low], hint))
        for key, row in scores.items():
            iso = row.get("Isolated labels")
            if iso is not None and iso < 0.5:
                bio_side.append(T("{0} 的 isolated labels 只有 {1:.2f}：只出现在少数批次里的稀有细胞类型可能被并进别的类型了，值得逐个看。", key, iso))
                break
        if spec.get("label_predicted"):
            bio_side.append(T("细胞类型来自 ZMAP 预测，生物信号分数也受预测质量影响；有自己的注释时最好用自己的注释再算一次。"))
        if not spec.get("label_key"):
            bio_side.append(T("这次没有细胞类型列，所以没有算生物信号保留。没有它就看不出去批次有没有过度——可以先「用 ZMAP 注释这份数据」，或指定一列聚类结果。"))
        elif "bio" not in (data.get("metrics") or []):
            bio_side.append(T("这次没有算生物信号保留指标。只看 iLISI/kBET 会偏向“混得越匀越好”，过度校正也会得高分；建议补算一次「生物信号保留」（选项 5）。"))
    else:
        lines.append(T("评估批次效应时，通常要同时看两方面："))
        batch_side.append(T("先确认批次列选对了（技术批次，而不是处理条件），然后用 iLISI、kBET、PCR 看校正前的 PCA 里批次效应有多强。"))
        batch_side.append(T("如果明显，做整合（Harmony、scVI、Scanorama 等），再用同样的指标比较整合前后。"))
        bio_side.append(T("需要一列可靠的细胞类型标签（自己的注释、聚类，或 ZMAP 注释），用 cLISI、细胞类型 ASW、NMI/ARI、isolated labels 确认去批次后细胞类型还分得开。"))
    bio_side.append(T("再用已知 marker 基因核对：比如「PSM 有哪些 marker」，然后在 UMAP 上看这些基因在整合前后是否还落在对应的细胞类型里。"))
    batch_side.append(T("画 UMAP 按批次和按细胞类型分别着色，肉眼确认：同一细胞类型里批次应混在一起，不同类型应分开。"))
    return lines, batch_side, bio_side, todo


def next_round(scores, base, ref, integrated, spec, path=None):
    """After a correction: (what the corrected embedding shows, what to do next — e.g. which Harmony parameter
    to change in the next round, from the parameters recorded in the file)."""
    best = max(integrated, key=lambda k: (scores.get(k, {}).get("Total") or -1, k))
    row = scores.get(best, {})
    ilisi, kbet, pcr = row.get("iLISI"), row.get("KBET"), row.get("PCR batch variance")
    bio, bio_ref = row.get("Bio conservation"), base.get("Bio conservation")
    drop = None if bio is None or bio_ref is None else bio - bio_ref
    still = (ilisi is not None and ilisi < 0.3) or (kbet is not None and kbet < 0.5) or (pcr is not None and pcr > 0.05)
    found = [T("校正后（{0}）：{1}。", best, _strength(pcr, ilisi, kbet))
             + (T("生物信号保留分 {0:.2f}（校正前 {1:.2f}）。", bio, bio_ref) if drop is not None else "")]
    lines = []
    used, platform = None, []
    if path:
        try:
            import h5py

            from zmap_assess import TECHNICAL, confounders
            from zmap_harmony import harmony_runs

            with h5py.File(path, "r") as dataset:
                runs = harmony_runs(dataset)
            used = next((r["harmony"] for r in reversed(runs) if r.get("harmony_key") == best), None) or \
                (runs[-1]["harmony"] if runs else None)
            if spec.get("batch_key"):
                platform = [name for name, _ in confounders(path, spec["batch_key"])
                            if TECHNICAL.search(name) and re.search(r"platform|technolog|chemistry|study", name, re.I)]
        except Exception:  # noqa: BLE001 — the advice falls back to the default parameters
            pass
    from zmap_harmony import METHODS, change_text, describe, label_of, method_of, settings, stronger, weaker

    guess = "scvi" if "scvi" in best.casefold() else "scanorama" if "scanorama" in best.casefold() else "harmony"
    h = {**settings(guess, spec.get("batch_key")), **(used or {})}
    label = label_of(h)
    was = T("（这次 {0}）", describe(h, versions=False).split("，", 1)[-1]) if used else ""
    others = [spec_["label"] for m, spec_ in METHODS.items() if m != method_of(h)]
    tried = {method_of(r) for r in [used] if r}
    if still and (drop is None or drop > -0.05):
        steps = stronger(h)
        lines.append(T("批次效应还没去干净，生物信号也没有变差，所以还有加大校正的余地{0}。下一轮建议一次只改一个，改完用同样的指标再比：", was)
                     + "".join(f"\n    {i}. {name} {old if isinstance(old, str) else f'{old:g}'} → {new:g}（{why}）"
                               for i, (name, old, new, why) in enumerate(steps, 1)))
        first = steps[0]
        lines.append(T("直接说「用 {0} 去除批次效应，{1} {2:g}」就会用新参数重跑。保存的名字带着参数，在已保存的结果上再跑，"
                       "几轮会放在同一个文件里，可以一起评估比较。", label, first[0], first[2]))
        lines.append(T("也可以换一种方法比较：说{0}。", T("或").join(T("「用 {0} 去除批次效应」", o) for o in others)))
        if platform and "scvi" not in tried:
            lines.append(T("另外，批次和 {0} 完全重合（不同平台/研究）。平台之间的差异常常大于在主成分上校正（Harmony、Scanorama）能处理的范围"
                           "（例如成像平台只测了几百个基因）；加大校正后 iLISI 仍然很低的话，可以只用两边都测到的基因重算 PCA，"
                           "或试试 scVI 这类基于计数模型的方法。", _join(platform)))
    elif still:
        lines.append(T("批次效应还在，而生物信号已经下降了 {0:.2f}：再加大校正可能会抹掉细胞类型差异。先确认批次列是技术批次；"
                       "如果是不同平台，可以只用共同基因重算 PCA，或换一种方法（{1}）比较。", -drop, " / ".join(others)))
    elif drop is not None and drop < -0.05:
        lines.append(T("批次已经混开了，但生物信号下降了 {0:.2f}，可能校正过度{1}。下一轮校正弱一点：{2}（一次改一个）。",
                       -drop, was, change_text(weaker(h))))
    else:
        lines.append(T("批次混合和生物信号都可以了{0}，不需要再调参数；后续分析（聚类、UMAP、注释）用 {1}。"
                       "差异表达仍然用原始计数，不要用校正后的嵌入。", was, best))
    return found, lines


def _strength(pcr, ilisi, kbet):
    parts = []
    if pcr is not None:
        parts.append(T("批次解释 {0:.1%} 的方差", pcr))
    if ilisi is not None:
        parts.append(f"iLISI {ilisi:.2f}")
    if kbet is not None:
        parts.append(f"kBET {kbet:.2f}")
    return _join(parts)


def _join(items):
    return ("、" if current() == "zh" else ", ").join(items)


def choose(path, text, overrides=None):
    """The evaluation spec for this file and question:
    {batch_key, label_key, label_predicted, embeddings, matrix_kind, count_layer, n_cells, notes}."""
    import h5py

    from zmap_analysis import choose_matrix
    from zmap_lexicon import lexicon_for
    from zmap_provenance import provenance

    lowered = normalized(text)
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        n_cells, n_genes = lexicon.rows.get("obs", 0), lexicon.rows.get("var", 0)
        columns = lexicon.columns.get("obs", {})
        categories = {name: c for name, c in columns.items() if c.kind == "category" and len(c.labels) >= 2}
        predicted = set(provenance(dataset))
        named = [name for name in categories if re.search(rf"(?<![a-z0-9_]){re.escape(name.casefold())}(?![a-z0-9_])", lowered)]
        # batch: a column named right after a batch word, then the file's batch / sample column
        batch_key = None
        for name in named:
            if re.search(rf"(?:批次|batch(?:[\s_-]*key)?)\s*(?:列|用|是|为|=|:|：|\s)\s*{re.escape(name.casefold())}"
                         rf"|{re.escape(name.casefold())}\s*(?:作为|当作|当成|as)\s*(?:批次|the\s+batch)", lowered):
                batch_key = name
        if batch_key is None:
            for role in ("batch", "sample"):
                found = [c.name for c in lexicon.resolve_role(role) if c.name in categories]
                if found:
                    batch_key = found[0]
                    break
        # labels: a named column used for cell types, then the file's own annotation, clusters, ZMAP predictions
        label_key = None
        for name in named:
            if name != batch_key and re.search(rf"(?:细胞类型|标签|注释|label(?:[\s_-]*key)?|cell\s*types?)\s*(?:列|用|是|为|=|:|：|\s)\s*"
                                                rf"{re.escape(name.casefold())}", lowered):
                label_key = name
        if label_key is None:
            # the file's own annotation first, then annotation columns that came with the file under a ZMAP_ name
            # (not this tool's predictions), then clusters
            for role, zmap_named in (("celltype", False), ("celltype", True), ("cluster", False), ("cluster", True)):
                found = [c.name for c in lexicon.resolve_role(role)
                         if c.name in categories and c.name != batch_key and c.name not in predicted
                         and c.name.startswith("ZMAP_") == zmap_named]
                if found:
                    label_key = found[0]
                    break
        if label_key is None and "ZMAP_CellType_predicted" in categories:
            label_key = "ZMAP_CellType_predicted"
        for key in ("batch_key", "label_key"):
            if (overrides or {}).get(key) in categories:
                if key == "batch_key":
                    batch_key = overrides[key]
                else:
                    label_key = overrides[key]
        obsm = {}
        node = dataset.get("obsm")
        if node is not None:
            for key in node.keys():
                shape = getattr(node[key], "shape", None)
                if shape is not None and len(shape) == 2 and shape[0] == n_cells and 2 <= shape[1] <= 1000:
                    obsm[key] = shape[1]
        asked = [key for key in obsm if re.search(rf"(?<![a-z0-9_]){re.escape(key.casefold())}(?![a-z0-9_])", lowered)]
        embeddings = asked or [key for key in obsm if not SKIP_EMBEDDING.search(key)]
        if not embeddings:
            raise ValueError(T("文件里没有可以评估的嵌入（PCA、Harmony 等）。可以先说「计算 PCA」，或「去除批次效应」生成校正后的嵌入。"))
        # The file's own uncorrected PCA is the reference (PCR comparison, 「校正前」); nothing extra is computed.
        uncorrected = [key for key in obsm if "pca" in key.casefold() and not INTEGRATED.search(key)]
        reference = next((k for k in uncorrected if k.casefold() == "x_pca"), None) or next(iter(uncorrected), None)
        notes = []
        if reference is None:
            notes.append(T("注意：文件里没有未校正的 PCA，PCR comparison（校正前后对比）算不了，其余指标照常计算。"))
        same = _identical(dataset, embeddings)
        # An exact copy of an uncorrected PCA (e.g. X_pca_new from an older Harmony run) is scored once.
        while same and not asked and not INTEGRATED.search(same[1]):
            embeddings = [k for k in embeddings if k != same[1]]
            notes.append(T("{1} 和 {0} 的数值完全相同，只评估 {0}。", *same))
            same = _identical(dataset, embeddings)
        if same:
            notes.append(T("注意：{0} 和 {1} 的数值完全相同，它们会得到一样的分数（可能是去批次结果没有另存，或保存时覆盖了）。", *same))
        if batch_key:
            conditions = [c.name for c in lexicon.resolve_role("condition") if c.name in categories]
            overlapping = confounded_with(dataset, n_cells, batch_key, conditions)
            notes += [T("注意：每个 {0} 只对应一个 {1}（批次和 {1} 完全重叠）。这时“批次效应”里也包含了 {1} 的真实生物差异，"
                        "iLISI/kBET 偏低不一定是坏事，去批次过度反而会抹掉处理效应。", batch_key, condition) for condition in overlapping]
        if label_key in predicted:          # known only from provenance: a file's own ZMAP_CellType is not one
            notes.append(T("细胞类型用的是 {0}，它是 ZMAP 模型的预测值，不是原始注释；生物信号的分数会受预测质量影响。", label_key))
        try:
            kind, matrix, _ = choose_matrix(dataset, n_cells, n_genes)
        except Exception:  # noqa: BLE001 — the evaluation reads only obs and obsm
            kind, matrix = "", "X"
    return {"batch_key": batch_key, "label_key": label_key, "label_predicted": label_key in predicted,
            "embeddings": embeddings, "reference": reference, "available": sorted(obsm), "matrix_kind": kind,
            "count_layer": matrix.split("/", 1)[1] if matrix.startswith("layers/") else "",
            "matrix": matrix, "n_cells": n_cells, "batches": len(categories[batch_key].labels) if batch_key else 0,
            "labels": len(categories[label_key].labels) if label_key else 0, "notes": notes,
            "categories": sorted(categories),
            "label_candidates": [name for name in sorted(categories, key=lambda n: (
                                     not re.search(r"cell.?type|annot|tissue|ontology|identity", n, re.I),
                                     not re.search(r"clust|leiden|louvain", n, re.I), n))
                                 if name != batch_key and 2 <= len(categories[name].labels) <= 500
                                 and not _numeric_labels(categories[name].labels)][:12]}


def _numeric_labels(labels):
    try:
        [float(str(label)) for label in labels]
    except ValueError:
        return False
    return True


def _identical(dataset, keys):
    arrays = {}
    for key in keys:
        try:
            data = dataset["obsm"][key]
            if data.shape[0] * data.shape[1] > 20_000_000:
                continue
            arrays[key] = np.asarray(data[...])
        except (KeyError, TypeError, ValueError):
            continue
    names = list(arrays)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if arrays[a].shape == arrays[b].shape and np.allclose(arrays[a], arrays[b]):
                return a, b
    return None


def confounded_with(dataset, n_cells, batch_key, conditions):
    """The conditions each batch holds only one of: removing the batch effect also removes theirs."""
    from zmap_analysis import _cell_labels

    found = []
    obs = dataset["obs"]
    batches = np.asarray(_cell_labels(obs, n_cells, batch_key), dtype=object)
    for condition in conditions:
        if condition == batch_key:
            continue
        values = np.asarray(_cell_labels(obs, n_cells, condition), dtype=object)
        per_batch = {}
        for b, v in zip(batches, values):
            per_batch.setdefault(b, set()).add(v)
        if len(set(values)) > 1 and all(len(v) == 1 for v in per_batch.values()):
            found.append(condition)
    return found


def label_prompt(spec, groups):
    """No cell-type column was found but the chosen metrics need one: offer the file's categorical columns."""
    lines = [T("所选指标里，生物信号保留、其余批次指标和汇总分数需要一列细胞类型或聚类标签，没有找到明显的一列（批次列是 obs.{0}）。用哪一列？",
               spec["batch_key"])]
    for i, name in enumerate(spec.get("label_candidates") or [], 1):
        lines.append(f"{i}  {name}")
    lines.append(T("0\u3000不用细胞类型，只算 iLISI、kBET、PCR"))
    lines.append(T("回复编号或列名；也可以先「用 ZMAP 注释这份数据」再来评估。"))
    return "\n".join(lines)


def label_answer(text, spec):
    """('label', column) / ('none', None) / ('batch', column) for an answer to label_prompt, or None."""
    lowered = normalized(text).strip(" 。.!！")
    candidates = spec.get("label_candidates") or []
    if re.fullmatch(r"0|不用|都不用|只算.*|(?:no|none|skip)(?:\s+labels?)?", lowered, re.I):
        return ("none", None)
    if re.fullmatch(r"\d{1,2}", lowered):
        index = int(lowered)
        return ("label", candidates[index - 1]) if 1 <= index <= len(candidates) else None
    for name in spec.get("categories") or []:
        if re.search(rf"(?<![a-z0-9_]){re.escape(name.casefold())}(?![a-z0-9_])", lowered):
            return ("batch", name) if name == spec.get("batch_key") else ("label", name)
    return None


def reference_of(data, spec=None):
    """The uncorrected embedding the others are compared with: the file's own X_pca (older results: Unintegrated)."""
    scores = data.get("scores") or {}
    for key in (data.get("reference"), (spec or {}).get("reference"), "Unintegrated"):
        if key and key in scores:
            return key
    return None


def plan_text(spec, name, uploaded, size_mb, groups):
    lines = [T("已准备好用 scIB（scib-metrics）评估 {0} 的批次效应（{1:,} 个细胞）：", name, spec["n_cells"]),
             T("· 批次列：obs.{0}（{1} 个批次）", spec["batch_key"], spec["batches"])]
    if spec.get("label_key"):
        lines.append(T("· 细胞类型列（用于生物信号保留指标和 kBET 分组）：obs.{0}（{1} 类）", spec["label_key"], spec["labels"]))
    elif "kbet" in groups:
        lines.append(T("· 没有细胞类型列：kBET 对全部细胞一起检验，不按细胞类型分组。"))
    lines += [
             T("· 评估的嵌入：{0}（文件里现有的，不另外计算）", _join(spec["embeddings"])),
             (T("· 校正前的参照：{0}（PCR comparison 用它和校正后的嵌入比较）", spec["reference"]) if spec.get("reference")
              else T("· 校正前的参照：无")),
             T("· 指标：{0}", metric_names(groups))]
    lines += spec["notes"]
    step = T("先把文件（{0:,.1f} MB）传到 C4，再", size_mb) if not uploaded else ""
    lines.append(T("要换列或嵌入，可以说「批次用 condition」「细胞类型用 leiden」「只评估 X_pca_harmony」。"
                   "点击「运行此计划」后会{0}在 C4 上提交作业（几分钟到半小时，取决于细胞数）。", step))
    return "\n".join(lines)


def _fmt(value):
    return "–" if value is None else f"{value:.2f}"


def reply(data, run_id, name):
    scores = data.get("scores") or {}
    keys = data.get("embeddings") or list(scores)
    ref = reference_of(data)
    label = lambda key: T("{0}（校正前）", key) if key == ref else key
    chosen = set(data.get("metrics") or [])
    present = [(m, g) for m, g in METRICS if any(scores.get(k, {}).get(m) is not None for k in keys)
               and (g != "aggregate" or "aggregate" in chosen or not chosen)]
    lines = [T("scIB 批次效应评估完成：{0}，{1:,} 个细胞、{2} 个批次、{3} 类细胞。", name, data.get("n_cells", 0),
               data.get("n_batches", 0), data.get("n_labels", 0))]
    if data.get("left_out"):
        lines.append(T("没有批次或细胞类型（缺失、unassigned）的 {0:,} 个细胞没有参与计算。", data["left_out"]))
    if data.get("subsampled"):
        lines.append(T("细胞太多，随机抽取 {0:,} 个细胞计算。", data["subsampled"]))
    base = scores.get(ref, {}) if ref else {}
    pcr = base.get("PCR batch variance")
    if pcr is not None:
        lines.append(T("校正前（{0}），批次标签解释了 {1:.1%} 的方差（主成分回归）。", ref, pcr))
    for key in keys:
        row = scores.get(key, {})
        shown = {m for m, _ in present}
        parts = [f"{title} {_fmt(row.get(metric))}" for metric, title in
                 (("iLISI", "iLISI"), ("KBET", "kBET"), ("Batch correction", T("批次校正分")),
                  ("Bio conservation", T("生物信号保留分")), ("Total", T("总分"))) if metric in shown and row.get(metric) is not None]
        if row.get("PCR batch variance") is not None:
            parts.append(T("批次解释方差 {0:.1%}", row["PCR batch variance"]))
        lines.append(f"· {label(key)}：" + "，".join(parts) if current() == "zh" else f"· {label(key)}: " + ", ".join(parts))
    totals = {k: scores[k]["Total"] for k in keys if scores.get(k, {}).get("Total") is not None and "Total" in {m for m, _ in present}}
    if len(totals) > 1:
        top = max(totals.values())
        best = [label(k) for k, v in totals.items() if abs(v - top) < 1e-6]
        lines.append(T("总分最高的是 {0}（总分 = 0.4 × 批次校正 + 0.6 × 生物信号保留，scIB 的加权方式）。", _join(best)))
    lines.append(T("除批次解释方差外，分数都在 0–1，越高越好；分数未做跨嵌入的 min-max 缩放。"
                   "想知道某个指标的含义和范围，可以问「kBET 是什么意思」；问「还需要做什么」会从批次效应和生物信号两方面给建议。"))
    exported = _export(run_id, keys, scores)
    lines.append(T("来源 C4 · scib-metrics {0} · 作业 {1} · 表格已存为 {2}", (data.get("versions") or {}).get("scib_metrics", "?"),
                   run_id, exported))
    has_pcr = any(scores.get(k, {}).get("PCR batch variance") is not None for k in keys)
    headings = [T("嵌入")] + [m for m, _ in present] + ([T("批次解释方差")] if has_pcr else [])
    rows = [[label(k)] + [_fmt(scores.get(k, {}).get(m)) for m, _ in present]
            + (["–" if scores.get(k, {}).get("PCR batch variance") is None else f"{scores[k]['PCR batch variance']:.1%}"]
               if has_pcr else [])
            for k in keys]
    chart = {"kind": "scib", "title": T("scIB 指标：{0}", name), "source": f"scib-metrics {(data.get('versions') or {}).get('scib_metrics', '')}",
             "scope": run_id,
             "embeddings": [label(k) for k in keys], "metrics": [m for m, _ in present],
             "groups": [g for _, g in present],
             "values": [[scores.get(k, {}).get(m) for m, _ in present] for k in keys],
             "pcr": [scores.get(k, {}).get("PCR batch variance") for k in keys] if has_pcr else None}
    return {"message": "\n".join(lines), "chart": chart,
            "table": {"kind": "scib", "headings": headings, "rows": rows}, "run_id": run_id,
            "routing": {"method": "c4", "workflow": "batch"}}


def _export(run_id, keys, scores):
    EXPORTS.mkdir(exist_ok=True)
    path = EXPORTS / f"scib_{run_id}.csv"
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["embedding"] + [m for m, _ in METRICS] + ["PCR batch variance"])
        for key in keys:
            row = scores.get(key, {})
            writer.writerow([key] + [row.get(m) for m, _ in METRICS] + [row.get("PCR batch variance")])
    try:
        return str(path.relative_to(HERE))
    except ValueError:
        return str(path)
