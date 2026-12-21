"""What the conversation is about right now, so a follow-up is answered from the last answer, not from its keywords.

Every answer that produces something worth asking about (a scIB plan or result, a distribution, doublet scores, a
ZMAP annotation, an embedding plot, a marker list) leaves a Topic on the Dialog:

* ``params``  – how it was computed: (name, value, note) rows, for 「这个测试的参数是什么」;
* ``terms``   – (pattern, explanation) for the words its answer used, for "what is unintegrated pca";
* ``reading`` – what the result says (also shown with the result: 「怎么看」);
* ``steps``   – what to do next (also shown with the result: 「下一步」).

``follow_up(topic, text)`` answers a message that refers back to it (「这个」「刚才的结果」, a word from the answer,
"what does this mean", 「参数」「下一步」) before any rule acts on the message's keywords — so "what is unintegrated
pca" after a scIB plan explains the baseline instead of plotting X_pca.
"""

from dataclasses import dataclass, field
import re

from zmap_i18n import T, current as language

AGE = 4                # a topic is answered for this many turns after the answer that set it

REFERS = re.compile(r"这个|这些|这次|刚才|上面|上一个|前面|该|结果|计划|测试|分析|图|这张|你说的|提到的|刚说的|"
                    r"(?<![a-z])(?:you\s+(?:mentioned|said|wrote|showed)|mentioned|this|that|these|those|"
                    r"it|the\s+(?:result|plan|test|run|analysis|score|scores|plot|figure|output|job))(?![a-z])", re.I)
MEANING = re.compile(r"什么意思|是什么|是啥|指什么|指的是|代表|含义|意味|解释一下|怎么理解|啥意思|"
                     r"(?<![a-z])(?:what\s+(?:is|are|does|do)|what's|whats|mean(?:s|ing)?|explain|stand\s+for|definition)(?![a-z])",
                     re.I)
PARAMS = re.compile(r"参数|设置|配置|怎么算的?|怎么计算|怎么做|用了(?:什么|哪些)|用的(?:是)?(?:什么|哪)|"
                    r"(?<![a-z])(?:set\s+(?:this|it|that|them)\s+up|set\s*up|setup|how\s+(?:will|would|do|did)\s+you\s+"
                    r"(?:do|run|compute|calculate|set))(?![a-z])|"
                    r"(?<![a-z])(?:parameters?|params|settings?|configured|how\s+(?:is|was|are|were)\s+(?:it|this|that|they)\s+"
                    r"(?:computed|calculated|done|run)|what\s+(?:was|is|were)\s+used)(?![a-z])", re.I)
INTERPRET = re.compile(r"怎么看|怎么解读|解读|说明了?什么|意味着什么|结果怎么样|结果如何|好不好|正常吗|算(?:高|低|好|差)|健康吗?|"
                       r"质量(?:好|怎么样|如何|行)|没问题吗|"
                       r"(?<![a-z])(?:healthy|(?:good|bad|poor)\s+quality|look(?:s)?\s+(?:ok|okay|fine|good|bad|normal))(?![a-z])|"
                       r"是不是(?:很)?(?:高|低|好|差|正常|有问题)|有没有问题|可靠吗|可信吗|"
                       r"(?<![a-z])(?:interpret\w*|what\s+does\s+(?:this|that|it|the\s+result)\s+(?:mean|tell|say|show)|"
                       r"is\s+(?:this|that|it)\s+(?:good|bad|normal|ok|okay|high|low|reliable)|so\s+what|any\s+problems?|"
                       r"how\s+(?:good|bad)|takeaway)(?![a-z])", re.I)
NEXT = re.compile(r"还需要|还要(?:做|看|算)|下一步|接下来|然后(?:呢|做什么)|还(?:能|可以)做什么|怎么办|该怎么做|建议|"
                  r"(?<![a-z])(?:what\s+(?:next|else|now|should\s+i)|what\s+would\s+you\s+do|now\s+what|next\s+steps?|"
                  r"then\s+what|recommend\w*|suggest\w*)(?![a-z])",
                  re.I)


@dataclass
class Topic:
    kind: str
    name: str = ""                                  # what it is about, for the reply's first line
    params: tuple = ()                              # (name, value, note)
    terms: tuple = ()                               # (pattern, explanation)
    reading: tuple = ()                             # interpretation lines
    steps: tuple = ()                               # next-step lines
    turn: int = 0
    extra: dict = field(default_factory=dict)


def current(dialog):
    topic = getattr(dialog, "topic", None)
    if topic is None or getattr(dialog, "turn_no", 0) - topic.turn > AGE:
        return None
    return topic


def may_follow(topic, text):
    """Could this message be about the last answer? Then it is not refused as off topic; the rules or the local model
    decide what it asks (「how exactly will you set this up」「and the baseline thing you mentioned?」)."""
    if topic is None:
        return False
    from zmap_judge import JUDGE

    lower = text.casefold()
    return bool(REFERS.search(lower) or NEXT.search(lower) or INTERPRET.search(lower) or PARAMS.search(lower)
                or JUDGE.search(lower)
                or (MEANING.search(lower) and _term(topic, lower)))


def _term(topic, text):
    text = re.sub(r"[a-z0-9]+(?:_[a-z0-9]+)+", " ", text, flags=re.I)   # "total_counts" is a column, not "total"
    for pattern, explanation in topic.terms:
        if re.search(pattern, text, re.I):
            return explanation
    return None


def follow_up(topic, text, following=False):
    """A reply for a message about this topic, or None to let the rules decide. ``following``: zmap_segment already
    decided the message is a follow-up ("and the neighbours?"), so one of the topic's words is enough."""
    if topic is None:
        return None
    lower = text.casefold()
    refers = bool(REFERS.search(lower))
    if ACTION.search(lower):
        return None          # 「画 UMAP 按 sample 着色」「它的最大值」 are new requests, for the rules
    term = _term(topic, lower)
    if term and (MEANING.search(lower) or following or len(re.sub(r"[\s?？。.!！]", "", lower)) <= 12):
        return _reply(topic, "explain", [term])
    if PARAMS.search(lower) and (refers or topic.params):
        if not topic.params:
            return None
        lines = [T("{0} 的参数：", topic.name)]
        chinese = language() == "zh"
        for name, value, note in topic.params:
            lines.append(f"· {name}：{value}" + (f"（{note}）" if note else "") if chinese
                         else f"· {name}: {value}" + (f" ({note})" if note else ""))
        return _reply(topic, "params", lines)
    if INTERPRET.search(lower) and (refers or not _names_something_else(lower)):
        if not topic.reading:
            return None
        return _reply(topic, "interpret", [T("怎么看 {0}：", topic.name)] + [f"· {line}" for line in topic.reading]
                      + ([T("下一步：")] + [f"· {line}" for line in topic.steps] if topic.steps else []))
    if NEXT.search(lower) and topic.steps and (refers or len(lower) <= 40):
        return _reply(topic, "next", [T("接下来可以：")] + [f"· {line}" for line in topic.steps])
    if MEANING.search(lower) and refers and topic.reading and not _names_something_else(lower):
        return _reply(topic, "interpret", [T("怎么看 {0}：", topic.name)] + [f"· {line}" for line in topic.reading])
    return None


ACTION = re.compile(r"画|绘|着色|上色|表达|多少|几个|最大|最小|最高|最低|平均|中位|极值|范围|总和|差异丰度|"
                    r"用\s*[\w-]+\s*(?:来|再)?(?:做|算|跑|比较|看)|(?<![a-z])run(?![a-z])|"
                    r"(?<![a-z])(?:plot|draw|show|colou?r(?:ed)?|expression|expressed|how\s+many|max(?:imum)?|min(?:imum)?|"
                    r"(?:the\s+)?mean\s+(?:of|value|expression|counts?)|the\s+mean|median|average|extreme|range|sum|count|compare)(?![a-z])",
                    re.I)


def _names_something_else(lower):
    """The message also names a gene, a column or a tool of its own: not a question about the last answer."""
    return bool(re.search(r"[a-z]+_[a-z0-9_]+|(?<![a-z])(?:gene|cells?|umap|marker|zmap)(?![a-z])|基因|细胞|marker", lower))


def _reply(topic, op, lines):
    return {"message": "\n".join(lines), "routing": {"method": "follow_up", "op": op, "topic": topic.kind},
            "local_metadata": True}


def summary_block(topic, readings=2, steps=2):
    """「怎么看 / 下一步」 lines appended to the answer that set the topic."""
    lines = []
    if topic.reading:
        lines.append(T("怎么看："))
        lines += [f"· {line}" for line in topic.reading[:readings]]
    if topic.steps:
        lines.append(T("下一步："))
        lines += [f"· {line}" for line in topic.steps[:steps]]
    return lines


# ───────────────────────────── topics ─────────────────────────────

def baseline_term():
    return (r"unintegrated|未整合|基线|baseline|参照|reference|校正前",
            T("校正前的参照：文件里没有做过去批次的 PCA（通常是 X_pca）。PCR comparison 用它和校正后的嵌入比较，"
              "看批次解释的方差减少了多少；评估时不会另外计算任何 PCA。"))


def batch_plan(spec, groups, name, turn):
    from zmap_batch import metric_names

    params = [
        (T("批次列"), f"obs.{spec['batch_key']}", T("{0} 个批次", spec["batches"])),
        (T("细胞类型列"), f"obs.{spec['label_key']}" if spec.get("label_key") else T("无"),
         T("ZMAP 预测值") if spec.get("label_predicted") else (T("{0} 类", spec["labels"]) if spec.get("label_key") else
                                                              T("不算生物信号保留，kBET 不分组"))),
        (T("评估的嵌入"), ", ".join(spec.get("embeddings") or []), T("文件里现有的，不另外计算")),
        (T("校正前的参照"), spec.get("reference") or T("无（PCR comparison 不算）"), ""),
        (T("指标"), metric_names(groups), ""),
        (T("近邻图"), T("每个细胞 90 个近邻（pynndescent，scib-metrics 的默认值）"), T("iLISI、cLISI、kBET、graph connectivity 都用这张图")),
        (T("细胞数上限"), "100,000", T("更多时随机抽样")),
        (T("C4 资源"), T("8 核、64 GB、最长 4 小时，只用带 AVX 的节点"), ""),
    ]
    reading = [note for note in spec.get("notes") or []]
    steps = [T("点「运行此计划」提交；结果出来后会给出每个指标的分数、怎么看和下一步。"),
             T("要换列或嵌入，说「批次用 condition」「细胞类型用 leiden」「只评估 X_pca_harmony」。")]
    return Topic("batch_plan", T("批次效应评估计划（{0}）", name), tuple(params), (baseline_term(),) + _batch_terms(),
                 tuple(reading), tuple(steps), turn)


def _batch_terms():
    from zmap_batch import GLOSSARY, _entry

    terms = []
    for key, pattern in GLOSSARY:
        terms.append((pattern, _entry(key)))
    terms.append((r"pynndescent|近邻|neighbou?rs?|knn", T("近邻图：scIB 的大多数指标在每个细胞的 k 个最近邻上计算（这里 k = 90）。k 越大，看的是越大范围的混合。")))
    return tuple(terms)


def batch_result(last, turn):
    from zmap_batch import assessment

    _, batch_side, bio_side, todo = assessment(last)
    data = last.get("data") or {}
    params = [(T("批次列"), f"obs.{(last.get('spec') or {}).get('batch_key', '?')}", ""),
              (T("细胞类型列"), f"obs.{(last.get('spec') or {}).get('label_key') or T('无')}", ""),
              (T("细胞数"), f"{data.get('n_cells', 0):,}", T("抽样后") if data.get("subsampled") else ""),
              (T("评估的嵌入"), ", ".join(data.get("embeddings") or []), ""),
              (T("指标"), ", ".join(data.get("metrics") or []), "")]
    # each side ends with a general check (UMAP by batch / by type, marker genes): those are next steps, the rest
    # is what this result says
    reading = batch_side[:-1][:3] + bio_side[:-1][:3]
    steps = list(todo) + batch_side[-1:] + bio_side[-1:] + batch_side[:-1][3:] + bio_side[:-1][3:]
    return Topic("batch_result", T("批次效应评估结果（{0}）", last.get("name", "")), tuple(params),
                 (baseline_term(),) + _batch_terms(), tuple(reading), tuple(steps), turn)


QC_LOW = re.compile(r"n_genes|gene_count|n_counts|total_counts|tscp_count|nfeature|ncount|counts$", re.I)
QC_HIGH = re.compile(r"pct_counts_mt|percent_mt|mito|pct_mt|doublet|scrublet", re.I)


def distribution(table, column, stats, values, name, turn):
    """A numeric column's distribution: where the tails are (median ± 3 MAD), which side a QC filter cuts."""
    import numpy as np

    finite = values[np.isfinite(values)]
    median = float(np.median(finite))
    mad = float(np.median(np.abs(finite - median))) * 1.4826
    low, high = median - 3 * mad, median + 3 * mad
    below, above = int((finite < low).sum()), int((finite > high).sum())
    n = len(finite)
    fmt = (lambda v: f"{v:,.0f}") if np.all(np.mod(finite, 1) == 0) else (lambda v: f"{v:,.4g}")
    reading = [T("中位数 {0}；按中位数 ± 3 倍 MAD 算，正常范围约 {1} – {2}：低于它的 {3:,} 个（{4:.1%}），高于它的 {5:,} 个（{6:.1%}）。",
                 fmt(median), fmt(max(low, float(finite.min()))), fmt(min(high, float(finite.max()))), below, below / n, above, above / n)]
    skew = (stats["mean"] - median) / (mad or 1)
    if abs(skew) > 0.5:
        reading.append(T("分布{0}偏（均值 {1} 比中位数{2}），用中位数描述更稳。", T("右") if skew > 0 else T("左"), fmt(stats["mean"]),
                         T("大") if skew > 0 else T("小")))
    steps = []
    if QC_LOW.search(column):
        steps.append(T("这是质控指标，通常只去掉偏低的一端（空液滴、破碎细胞）：可以把竖线拖到 {0} 附近，再按阈值另存。", fmt(max(low, float(finite.min())))))
        steps.append(T("偏高的一端可能是双细胞：可以「算一下双细胞分数」再决定，不要只凭计数去掉。"))
    elif QC_HIGH.search(column):
        steps.append(T("这是越低越好的质控指标，通常只去掉偏高的一端：可以把竖线拖到 {0} 附近，再按阈值另存。", fmt(min(high, float(finite.max())))))
    else:
        steps.append(T("可以拖动竖线看某个阈值两侧各有多少细胞，需要时按阈值另存一份过滤后的 h5ad。"))
    steps.append(T("说「按 sample 画 {0} 的分布」，看各样本是否一致；某个样本整体偏移，往往是批次或质量问题。", column))
    terms = ((r"\bmad\b|中位数绝对偏差", T("MAD（中位数绝对偏差）：各值与中位数之差的中位数，乘 1.4826 后和正态分布的标准差可比。"
                                         "中位数 ± 3 MAD 是单细胞质控里常用的离群界限，比均值 ± 3 标准差更不受极端值影响。")),
             (r"四分位|quartile|iqr", T("四分位：把数值从小到大排好后，处在 25%、50%（中位数）、75% 位置的值；小提琴图里的箱子就是 25%–75%。")),
             (r"小提琴|violin", T("小提琴图：宽度表示该数值附近的细胞有多少，中间的箱线是四分位。")))
    return Topic("distribution", T("{0}.{1} 的分布（{2}）", table, column, name),
                 ((T("列"), f"{table}.{column}", ""), (T("细胞数"), f"{n:,}", "")), terms, tuple(reading), tuple(steps), turn)


def doublets(rates, n_cells, small, name, turn):
    reading = []
    for method, rate in rates.items():
        level = T("偏高") if rate > 0.15 else (T("偏低") if rate < 0.01 else T("在常见范围内"))
        reading.append(T("{0} 判为双细胞的比例 {1:.1%}，{2}（常见的多重率约 1%–10%，取决于每次上样的细胞数和建库方法）。", method, rate, level))
    if small:
        reading.append(T("样本细胞数少，分数和阈值都不太稳定，判定宜作参考。"))
    steps = [T("说「画 doublet 分数的分布」看分数分布，必要时拖动阈值线、按阈值另存去掉双细胞后的文件。"),
             T("在 UMAP 上按双细胞判定着色：真双细胞常聚在两个细胞类型之间，或自成一小群。"),
             T("去掉双细胞后再做聚类和差异表达；批次评估也建议在去掉后再算。")]
    terms = ((r"scrublet", T("Scrublet：把随机两个细胞的表达加起来模拟双细胞，看每个真实细胞的近邻里模拟双细胞占多少，得出 0–1 的分数，再自动定阈值。")),
             (r"scdblfinder", T("scDblFinder：同样模拟双细胞，再用梯度提升分类器区分真实细胞和模拟双细胞；在公开基准里通常比 Scrublet 更准。")),
             (r"spearman|相关", T("Spearman 相关：两种方法给细胞排序的一致程度，1 表示排序完全一样。")),
             (r"多重率|multiplet", T("多重率：一个液滴或一个条形码里装进两个及以上细胞的比例，大致随上样细胞数线性增加。")))
    return Topic("doublets", T("双细胞检测结果（{0}）", name), ((T("细胞数"), f"{n_cells:,}", ""),), terms,
                 tuple(reading), tuple(steps), turn)


def annotation(unassigned_share, threshold, top_types, name, turn, own_column=None):
    reading = [T("概率低于 {0} 的细胞（{1:.1%}）记为 unassigned。", threshold, unassigned_share)]
    if unassigned_share > 0.3:
        reading.append(T("unassigned 比例偏高：可能是数据里有 ZMAP 没覆盖的细胞类型或发育时间，也可能是阈值偏严。"))
    if top_types:
        reading.append(T("最多的 ZMAP 细胞类型：{0}。", ("、" if language() == "zh" else ", ").join(top_types[:5])))
    steps = [T("说「看一下 ZMAP 预测的阈值」，拖动阈值看 unassigned 比例和 UMAP 怎么变。")]
    if own_column:
        steps.append(T("说「对比 ZMAP 的细胞类型和 {0}」，看两套注释怎么对应（表格和热图）。", own_column))
    steps.append(T("对关键的细胞类型，用「XX 有哪些 marker」核对 marker 基因是否在对应的细胞里表达。"))
    terms = ((r"unassigned|未分配", T("unassigned：模型给出的最高概率低于阈值的细胞，不强行指定类型。")),
             (r"阈值|threshold|概率|probability", T("概率阈值：模型对每个细胞给出属于各细胞类型的概率，最高的那个低于阈值时记为 unassigned。")),
             (r"baseline2", T("baseline2：zmap-tools 里用 ZMAP 参考训练的分类模型，同时预测细胞类型、组织和发育时间。")))
    return Topic("annotation", T("ZMAP 注释结果（{0}）", name), ((T("阈值"), str(threshold), ""),), terms,
                 tuple(reading), tuple(steps), turn)


def embedding_plot(key, name, turn):
    terms = ((r"\bpc\d*\b|主成分|principal", T("主成分（PC）：表达矩阵里方差最大的方向，PC1 解释的方差最多，依次递减。坐标轴上的百分比是该 PC 解释的方差占比。")),
             (r"umap", T("UMAP：把高维的近邻关系压到二维的可视化。距离近的点在原空间里也近，但两个群之间的距离和群的大小没有定量含义。")),
             (r"harmony", T("X_pca_harmony：Harmony 去批次后的主成分。和 X_pca 比，同一细胞类型里不同批次应混得更开。")),
             (r"scanorama", T("X_scanorama：Scanorama 去批次后的主成分。")),
             (r"scvi", T("X_scVI：scVI 从原始计数学到的潜空间，批次的影响已去掉。")),
             (r"轴|axis|axes|坐标", T("UMAP 的坐标轴没有单位和含义，只看相对位置；PCA 的坐标轴是主成分得分。")))
    steps = [T("说「按 sample 着色」看批次是否混在一起，「按细胞类型着色」看类型是否分开。"),
             T("说「cdx4 呢」把同一张图按基因表达着色。"),
             T("PCA 可以「做一下 PCA 置换检验」，看前多少个 PC 高于随机水平。")]
    return Topic("embedding", T("{0} 图（{1}）", key, name), ((T("嵌入"), f"obsm.{key}", ""),), terms, (), tuple(steps), turn)


# ───────────────────────────── for the local model (zmap_parser) ─────────────────────────────

def term_names(topic):
    """Short names of the terms a topic can explain (the text before the first colon of each explanation)."""
    names = []
    for _, explanation in topic.terms:
        head = re.split(r"[：:]", explanation, 1)[0].strip()
        names.append(re.sub(r"[（(].*", "", head).strip()[:40] or head[:40])
    return names


# the tool card each topic comes from: the model asking to run it again about its own topic means a follow-up
TOPIC_CARD = {"batch_plan": "batch_effect", "batch_result": "batch_effect", "distribution": "distribution",
              "doublets": "doublets", "annotation": "annotate_zmap", "embedding": "plot_embedding",
              "harmony": "batch_correction", "differential": "differential_expression",
              "abundance": "differential_abundance", "preprocess": "preprocess"}


def answer_about(topic, about, term="", question=""):
    """The model said the message is a follow-up on this topic: about = params / explain / interpret / next."""
    if topic is None:
        return None
    lower = question.casefold()
    if not term and about != "params":
        named = _term(topic, lower)
        if named:                                    # "the baseline thing you mentioned?": the word decides
            return _reply(topic, "explain", [named])
    if not about and PARAMS.search(lower):
        about = "params"
    if about == "explain" and term:
        for name, (_, explanation) in zip(term_names(topic), topic.terms):
            if name == term:
                return _reply(topic, "explain", [explanation])
    if about == "params" and topic.params:
        return follow_up(topic, "parameters of this")
    if about == "next" and topic.steps:
        return _reply(topic, "next", [T("接下来可以：")] + [f"· {line}" for line in topic.steps])
    if topic.reading:
        return _reply(topic, "interpret", [T("怎么看 {0}：", topic.name)] + [f"· {line}" for line in topic.reading]
                      + ([T("下一步：")] + [f"· {line}" for line in topic.steps] if topic.steps else []))
    return None


def harmony(run, name, keys, turn):
    """A batch-correction result (Harmony, Scanorama or scVI): its parameters, its words, and how to check it
    (the scIB evaluation on the new file)."""
    from zmap_harmony import METHODS, change_text, label_of, method_of, stronger, weaker

    h = run.get("harmony") or {}
    method, label = method_of(h), label_of(h)
    corrected = run.get("harmony_key") or METHODS[method]["key"]
    before = run.get("pca_key") or run.get("pca_source") or "X_pca"
    shown = lambda v: f"{v:g}" if isinstance(v, float) else str(v)
    version = {"harmony": "harmonypy", "scanorama": "scanorama", "scvi": "scvi-tools"}[method]
    params = ((T("方法"), label, ""), (T("批次列"), f"obs.{h.get('batch_key', '?')}", "")) + tuple(
        (key, shown(h.get(key, spec["default"])) if (method, key) != ("scvi", "max_epochs") or h.get(key) else T("自动"), "")
        for key, spec in METHODS[method]["params"].items()) + (
        (version, str(h.get({"harmony": "harmonypy"}.get(method, method)) or "?"), ""), (T("新增 obsm"), ", ".join(keys), ""))
    terms = {
        "harmony": ((r"theta|θ|多样性", T("theta（多样性惩罚）：越大，Harmony 越强制每个聚类里各批次的比例接近整体比例；太大可能把真实的类型差异也抹平。默认 2。")),
                    (r"lambda|λ|岭", T("lambda（岭惩罚）：限制每个批次的校正幅度；越小校正越强。默认 1。")),
                    (r"sigma|σ|软聚类", T("sigma：软聚类的宽度，越大每个细胞同时属于更多聚类。默认 0.1。")),
                    (r"max[_\s-]?iter|迭代|iteration", T("max_iter：Harmony 交替“软聚类 → 按批次线性校正”的轮数，收敛后会提前停止。")),
                    (r"harmony", T("Harmony：在主成分空间里，把细胞软聚类后，对每个聚类按批次做线性校正，迭代到各批次在每个聚类里混合。"
                                   "它只改主成分（{0}），不改表达矩阵；差异表达仍应在原始计数上做，并把批次当协变量。", corrected))),
        "scanorama": ((r"alpha|α|阈值", T("alpha：两批之间的相似度达到这个阈值才对齐；越小越容易对齐（校正越强）。默认 0.1。")),
                      (r"knn|近邻", T("对齐近邻数 knn：在两批之间找“互为近邻”的细胞对时看几个近邻；越大越容易找到对应细胞。默认 20。")),
                      (r"sigma|σ|平滑", T("sigma：把细胞对的校正向量平滑到周围细胞时的高斯宽度；越大校正越平滑。默认 15。")),
                      (r"batch[_\s-]?size", T("batch_size：每次处理的细胞数，只影响内存和速度，不影响结果。")),
                      (r"scanorama", T("Scanorama：在主成分空间里找不同批次之间互为近邻的细胞对（类似全景拼接），沿这些细胞对把批次逐个拼接对齐。"
                                       "它只改主成分（{0}），不改表达矩阵。", corrected))),
        "scvi": ((r"latent|潜|隐变量", T("n_latent：潜空间维度。scVI 把每个细胞的表达压缩成这么多维，批次作为单独的输入不进入潜空间。默认 30。")),
                 (r"layers|层数", T("n_layers：编码器和解码器的隐藏层数。默认 2。")),
                 (r"hidden|隐藏", T("n_hidden：每个隐藏层的节点数。默认 128。")),
                 (r"epoch|训练轮", T("max_epochs：训练轮数；不写就用 scvi-tools 的默认（最多 400，细胞越多越少），并在验证损失不再下降时早停。")),
                 (r"scvi", T("scVI：用原始计数训练一个变分自编码器（负二项分布），把批次当作解码器的协变量，潜空间（{0}）里就去掉了批次的影响。"
                             "它不改表达矩阵；差异表达仍在原始计数上做。", corrected))),
    }[method]
    steps = (T("说「评估批次效应」，用 scIB 比较 {0}（校正前）和 {1}（校正后）：批次指标应变好，生物信号保留不应明显下降。", before, corrected),
             T("在 UMAP 上按批次和按细胞类型分别着色：同一类型里批次应混在一起，不同类型仍应分开。"),
             T("如果不同类型被混到一起，校正弱一点再做一次（{0}）；批次仍分得开，可以校正强一点（{1}），或换一种方法比较。",
               change_text(weaker(h)[:1]), change_text(stronger(h)[:2])))
    reading = (T("{0} 只校正了嵌入（{1}）和由它画的 UMAP；表达矩阵没变，差异表达和 marker 仍在原始数据上算。", label, corrected),)
    return Topic("harmony", T("{0} 去批次（{1}）", label, name), params, terms, reading, steps, turn)



def differential(plan, data, name, turn):
    """A differential expression (pseudobulk) or abundance result: settings, words, how to read it."""
    from zmap_differential import LABELS

    method = plan["method"]
    reference, test = plan["groups"]
    reference = reference if reference is not None else T("其余细胞")
    params = ((T("方法"), LABELS.get(method, method), ""), (T("条件列"), f"obs.{plan['condition_key']}", ""),
              (T("比较"), T("{0} 相对 {1}（参照）", test, reference), ""))
    if plan.get("sample_key") and method != "wilcoxon":
        params += ((T("样本列"), f"obs.{plan['sample_key']}", T("每个样本是一个生物学重复")),)
    if plan.get("kind") == "de":
        params += (("FDR", f"{plan.get('fdr', 0.05):g}", ""), ("|log2FC|", f"{plan.get('log2fc', 0.5):g}", ""))
    if plan.get("celltype_key"):
        params += ((T("细胞类型列"), f"obs.{plan['celltype_key']}", ""),)
    used = {"pydeseq2": ("min_cells",), "edger": ("min_cells",), "milo": ("k", "prop"), "sccoda": ("num_samples", "fdr")}
    if plan.get("kind") == "de":
        used = {"pydeseq2": ("min_cells", "top_n"), "edger": ("min_cells", "top_n"), "wilcoxon": ("top_n",)}
    params += tuple((key, f"{plan[key]:g}" if isinstance(plan[key], float) else str(plan[key]), "")
                    for key in used.get(method, ()) if key in plan)
    terms = (
        (r"pseudo\s*-?bulk|伪\s*bulk|伪批量", T("pseudobulk：把同一个样本、同一种细胞类型的细胞计数加起来当作一个“样本”，再用 bulk RNA-seq 的方法比较。"
                                             "这样重复单位是样本而不是细胞，p 值不会因为细胞多而虚低。")),
        (r"deseq", T("DESeq2（PyDESeq2）：负二项广义线性模型，按样本估计离散度并向趋势收缩，用 Wald 检验；log2FC 是 {0} 相对 {1}。", test, reference)),
        (r"edger|ql|quasi", T("edgeR QL：负二项模型加准似然 F 检验（glmQLFit/glmQLFTest），对样本少时的离散度估计更保守；先用 filterByExpr 去掉低表达基因。")),
        (r"wilcoxon|秩和", T("Wilcoxon：把每个细胞当独立样本的秩和检验，适合快速找 marker；比较条件时会因为同一样本的细胞相关而让 p 值过小，有重复时应优先用 pseudobulk。")),
        (r"propeller", T("propeller：先算每个样本里各细胞类型的比例，做反正弦平方根变换，再用 limma 的经验贝叶斯 t 检验比较两组；FDR 用 BH 校正。")),
        (r"milo|邻域|neighbou?rhood|nhood", T("Milo：在 kNN 图上取许多有重叠的细胞邻域，统计每个邻域里各样本的细胞数，用负二项模型检验丰度变化；"
                                               "能发现细胞类型内部的局部变化。spatial FDR 是考虑邻域重叠后的 FDR。")),
        (r"sccoda|inclusion|包含概率|参照类型|reference", T("scCODA：贝叶斯组成模型，把各类型的细胞数一起建模（总数固定，一个变多别的看起来就变少），"
                                                           "需要一个参照类型当作不变的基准；inclusion probability 高、效应不为 0 才算“可信变化”。")),
        (r"fdr|padj|校正", T("FDR（BH 校正后的 p 值）：在所有被检验的基因或细胞类型里控制假阳性的比例；这里以 0.05 为界（scCODA 用它自己的 FDR 设置）。")),
        (r"log2\s*fc|fold|倍数", T("log2FC：{0} 相对 {1} 的对数倍数变化；1 表示约 2 倍，负数表示在 {0} 中更低。", test, reference)),
    )
    if method in ("pydeseq2", "edger"):
        reading = (T("每种细胞类型单独比较；样本太少或细胞太少（每样本少于 min_cells）的类型会被跳过。"),
                   T("差异基因多的类型不一定变化最大：细胞多、样本多的类型检验力更高。"))
        steps = (T("在火山图里切换细胞类型，看上调和下调的基因。"),
                 T("把感兴趣的基因画到 UMAP 上，确认表达确实集中在这种类型。"),
                 T("换另一种方法（PyDESeq2 和 edgeR）再做一次，两者都显著的基因更可靠。"))
    elif method == "wilcoxon":
        reading = (T("每个细胞当作一个样本：细胞多时很小的差别也会显著，看 log2FC 和表达比例比只看 FDR 更可靠。"),
                   T("比较处理条件时，同一样本的细胞彼此相关，p 值偏小；有生物学重复时用 pseudobulk 确认。"))
        steps = (T("在图上方切换火山图、热图和点图，看差异基因是否在大多数细胞里都变化。"),
                 T("把感兴趣的基因画到 UMAP 上看它在哪里表达。"))
    else:
        reading = (T("比例变化是相对的：一种类型变多，其他类型的比例就会被动变小。"),
                   T("样本数少时检验力有限；没有显著结果不等于没有变化。"))
        steps = (T("用另一种丰度方法交叉验证（propeller、Milo、scCODA）。"),
                 T("对比例变化的类型做 pseudobulk 差异表达，看它们的状态是否也变了。"))
    return Topic("differential" if method in ("pydeseq2", "edger", "wilcoxon") else "abundance", T("{0}：{1} 相对 {2}（{3}）", LABELS.get(method, method), test, reference, name),
                 params, terms, reading, steps, turn)


def preprocess(plan, data, summary, name, turn):
    """A finished preprocessing run: its settings, its words, what to do next."""
    from zmap_preprocess import SCALED_KEY, job_spec

    spec = job_spec(plan)
    params = ((T("原始计数"), summary["counts"], ""), ("target_sum", f"{spec['target_sum']:,.0f}", ""),
              ("log1p", T("是") if spec["log1p"] else T("否"), T("自然对数")))
    if summary.get("n_hvg") is not None:
        params += ((T("高变基因"), f"{summary['n_hvg']:,}",
                    T("沿用文件里的") if spec["hvg"]["mode"] == "reuse" else f"flavor {spec['hvg']['flavor']}"),)
    if summary.get("scaled"):
        limit = spec["scale"]["max_value"]
        params += (("max_value", f"{limit:g}" if limit is not None else T("不截断"), ""),
                   ("zero_center", str(spec["scale"]["zero_center"]), ""))
    terms = (
        (r"target_?sum|每百万|每万|cpm|normaliz|标准化|归一化",
         T("normalize：每个细胞的计数除以它的总计数再乘 target_sum，消除测序深度的差别。ZMAP（zmap-tools）用 1e6（类似 CPM），scanpy 教程常用 1e4；"
           "只影响 log 之后数值的大小，对细胞之间的相对关系影响很小。")),
        (r"log\s*1p|对数", T("log1p：log(1+x)，自然对数。让高表达基因不至于主导距离和方差，0 仍是 0。")),
        (r"hvg|高变基因|highly\s+variable|flavor|seurat|cell_ranger|dispersion|离散",
         T("高变基因：在细胞之间变化最大的基因（按平均表达分箱后的标准化离散度或方差排序），PCA、聚类和去批次通常只用它们。"
           "seurat / cell_ranger 在 log 值上算，seurat_v3 在原始计数上算；按批次选可以避免只挑出批次差异的基因。")),
        (r"scale|缩放|z-?score|max_?value|截断|zero_?center",
         T("scale：每个基因减去均值、除以标准差，让每个基因在 PCA 里权重相同；截断在 ±max_value 防止少数极端值主导。"
           "这里只对高变基因做，存在 obsm['{0}']，因为全部基因 scale 后是很大的稠密矩阵。", SCALED_KEY)),
    )
    reading = (T("X 现在是 log 后的表达值，可以直接用来画基因、找 marker；原始计数还在，pseudobulk 差异表达仍从计数开始。"),)
    steps = (T("在新文件上「重新算 PCA 和 UMAP」，或「去除批次效应」。"),
             T("确认没问题后说「保存」，之后的分析都可以用这份文件。"))
    return Topic("preprocess", T("预处理（{0}）", name), params, terms, reading, steps, turn)
