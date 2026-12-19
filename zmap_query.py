"""Structured queries over an uploaded H5AD: compile a question into one Query, check it, run it exactly.

    question ──zmap_lexicon.link──▶ pieces (columns, labels, genes, roles)
             ──compile_query──────▶ Query  (or None plus the reason, so the old path can answer instead)
             ──execute────────────▶ reply whose first line states the interpretation

Numbers only ever come from execute(). A model, when one is used later, would only fill missing Query
slots chosen from the file's real columns; it never writes an answer.
"""

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field, replace
import re
import statistics

from zmap_lexicon import lexicon_for
from zmap_metadata import (MetadataInput, boolean_flag, current_upload, normalized, visible_value)
from zmap_i18n import T

COUNT = re.compile(r"总量|多少|几(?:个|份|种|类|条|只|颗|行|组)?|数量|个数|总数|数目|计数|规模|(?:的|所占)比例|占比|百分之几|"
                   r"(?<![a-z])(?:what\s+(?:fraction|share|proportion|percent(?:age)?)|fraction|proportion|percent(?:age)?)\s+of(?![a-z])|(?<=[a-z一-鿿])数(?:是|为)?(?:多少)?$|"
                   r"(?<![a-z0-9_])(?:how many|number of|count|n_obs|n_vars)(?![a-z0-9_])")
LIST = re.compile(r"哪些|哪几|列出|名单|清单|(?<![a-z0-9_])(?:which|list)(?![a-z0-9_])")
VALUES = re.compile(r"(?:有)?哪些(?:取值|值|类别|标签)?$|取值|(?<![a-z0-9_])(?:values|levels|categories)(?![a-z0-9_])")
GROUP = re.compile(r"每(?:一)?(?:个|种|组|类)?|各(?:个|组|种|自)?|分别|按(?:照)?|(?<![a-z0-9_])(?:per|by|each)(?![a-z0-9_])")
AGGREGATES = (("median", r"中位(?:数|值)?|(?<![a-z0-9_])median(?![a-z0-9_])"),
              ("mean", r"平均(?:值|数)?|均值|(?<![a-z0-9_])(?:mean|average)(?![a-z0-9_])"),
              ("max", r"最大(?:值)?|最高|(?<![a-z0-9_])max(?:imum)?(?![a-z0-9_])"),
              ("min", r"最小(?:值)?|最低|(?<![a-z0-9_])min(?:imum)?(?![a-z0-9_])"),
              ("sum", r"总和|合计|(?<![a-z0-9_])sum(?![a-z0-9_])"),
              ("range", r"极值|极端值|范围|最大最小|最小最大|(?<![a-z0-9_])(?:range|extremes?|extreme values?)(?![a-z0-9_])"))
COUNTED_INDIVIDUALS = re.compile(
    r"(?:几|多少|每|各)\s*(?:一)?(?:条|个|只|尾)?\s*(?:(?<!斑马)鱼|个体|胚胎|幼鱼)|(?:(?<!斑马)鱼|个体|胚胎|幼鱼)(?:的)?(?:数量|数目|个数|有几)|"
    r"(?<![a-z])(?:how\s+many|number\s+of|count\s+(?:the\s+)?|per|each)\s*(?:fish|individuals?|embryos?|larvae|animals?)(?![a-z])")
# 「它的最大值」 "what's the extreme value of it": the column the previous answer was about (dataset_context.column)
COLUMN_PRONOUN = re.compile(r"(?<![其别])它(?!们)|这一?列|这个(?:值|指标|分数)?(?![基细])|那一?列|"
                            r"(?<![a-z])(?:it|that|this(?:\s+(?:column|score|metric|value))?)(?![a-z])")
COMPARE = (("ge", r"大于等于|大于或等于|不少于|不低于|至少|>=|≥|(?<![a-z])at least(?![a-z])"),
           ("le", r"小于等于|小于或等于|不超过|不高于|至多|<=|≤|(?<![a-z])at most(?![a-z])"),
           ("gt", r"大于|超过|高于|多于|>|(?<![a-z])(?:greater than|more than|above|over)(?![a-z])"),
           ("lt", r"小于|低于|少于|<|(?<![a-z])(?:less than|fewer than|below|under)(?![a-z])"),
           ("eq", r"等于|==|=|(?<![a-z])(?:equals?|is)(?![a-z])"))
NUMBER = r"(-?\d+(?:\.\d+)?)"
FLAG_VALUE = re.compile(r"(?:=|==|为|是|is)\s*(true|false)(?![a-z])")
NEGATION = re.compile(r"不是|不属于|不为|非|没有被|未被|(?<![a-z])not(?![a-z])")
# 「cdx4 在多少个细胞里能检测到」: a count of detecting cells is about this file (the reference has no cell counts)
DETECTED = re.compile(r"检测到|检出|能测到|表达的细胞|有表达|表达.{0,3}细胞|细胞.{0,6}表达|"
                      r"(?<![a-z])(?:detected|expressing|express(?:es)?\s+it|cells?\s+(?:that\s+)?express(?:es)?)(?![a-z])")
# 「主要是什么」 "mostly": the commonest labels of a column
MAINLY = re.compile(r"主要|大多|最多的|最常见|(?<![a-z])(?:mostly|mainly|most\s+common|predominant(?:ly)?)(?![a-z])")
# 「拿到了 ZMAP 细胞类型」: cells that received a label, i.e. not "unassigned"
ASSIGNED = re.compile(r"拿到|分到|得到|获得|有了|被注释|注释上|(?<![a-z])(?:assigned|got|received|labell?ed)(?![a-z])")
EXPRESSION = re.compile(r"(?<!差异)表达|(?<![a-z])express(?:ion|ed)?(?![a-z])")
YES_NO = re.compile(r"吗|是否|是不是|有没有|(?:^|\s)(?:is|does|are)\s")
# A question naming any of these is about another data source or another workflow: leave it to the old router.
EXTERNAL = re.compile(r"参考图谱|官网|网站|zebrahub|(?<![a-z0-9_])(?:p32|c4|umap|atlas|reference)(?![a-z0-9_])|轨迹|报告|映射|投影|"
                      r"启动子|可及性|气泡图|差异表达|富集|重叠|交集|对比|比较|(?<![a-z0-9_])zmap(?![a-z0-9_])")
FILE_SCOPE = re.compile(r"(?:这个|这份|这张|当前|该|我的|上传的?|本地)\s*(?:h5ad|数据集?|文件|矩阵)|"
                        r"(?<![a-z])(?:this|current|uploaded|my)\s+(?:file|dataset|data)(?![a-z])")
# Distribution plots. A plot word alone (画 / plot) only counts together with a numeric column.
DISTRIBUTION_CUE = re.compile(r"分布|箱线图|箱形图|箱图|小提琴图?|直方图|"
                              r"(?<![a-z])(?:distributions?|box\s*plots?|violin(?:\s*plots?)?|histograms?)(?![a-z])")
PLOT_WORD = re.compile(r"画|作图|绘图|(?<![a-z])(?:plot|draw|visuali[sz]e)(?![a-z])")
BOX_CUE = re.compile(r"箱线图|箱形图|箱图|(?<![a-z])box\s*plots?(?![a-z])")
PLOT_LIMIT = 500_000          # values sent to the page; larger columns are sampled for drawing only
LOWER_IS_BETTER = re.compile(r"mt|mito|ribo|doublet|dropout", re.I)   # default 「keep ≤」 for these QC columns
UNIT = {"obs": "细胞", "var": "基因特征"}
OP_TEXT = {"eq": "=", "ne": "≠", "gt": ">", "ge": "≥", "lt": "<", "le": "≤", "in": "∈"}
AGG_TEXT = {"median": "中位数", "mean": "平均值", "max": "最大值", "min": "最小值", "sum": "总和", "range": "范围（最小–最大）"}
PREVIEW = 12


@dataclass
class Filter:
    column: str
    op: str
    value: object        # label text, a number as text, True/False for flags, or a list for "in"

    def text(self, table):
        value = "、".join(self.value) if isinstance(self.value, list) else self.value
        return f"{table}.{self.column} {OP_TEXT[self.op]} {value}"


@dataclass
class Query:
    table: str
    op: str              # count, distinct, values, list, aggregate, gene_field, gene_expression
    column: str = None   # counted / summarised / annotated column
    filters: list = field(default_factory=list)
    group_by: str = None
    agg: str = None
    gene: str = None
    plot: str = None     # violin | box, for op == distribution

    def describe(self):
        unit = T(UNIT[self.table])
        where = T("且").join(f.text(self.table) for f in self.filters)
        scope = T("在 {0} 的{1}中，", where, unit) if where else ""
        per = T("按 {0}.{1} 分组，", self.table, self.group_by) if self.group_by else ""
        if self.op == "count":
            return T("{0}{1}统计{2}数。", scope, per, unit)
        if self.op == "distinct":
            return T("{0}{1}统计 {2}.{3} 有多少个不同的值。", scope, per, self.table, self.column)
        if self.op == "values":
            return T("{0}列出 {1}.{2} 的取值和{3}数。", scope, self.table, self.column, unit)
        if self.op == "list":
            return T("列出 {0} 的{1}。", where, unit)
        if self.op == "aggregate":
            return T("{0}{1}计算 {2}.{3} 的{4}。", scope, per, self.table, self.column, AGG_TEXT[self.agg])
        if self.op == "gene_field":
            return T("读取 {0} 在 var.{1} 中的值。", self.gene, self.column)
        if self.op == "gene_expression":
            return T("{0}{1}汇总 {2} 的表达。", scope, per, self.gene)
        if self.op == "distribution":
            shape = T("箱线图") if self.plot == "box" else T("小提琴图")
            return T("{0}{1}画 {2}.{3} 的分布（{4}）。", scope, per, self.table, self.column, shape)
        if self.op == "shape":
            return T("统计细胞数（obs 行数）和基因数（var 行数）。")
        if self.op == "individuals_unrecorded":
            return T("统计这些细胞来自多少个个体（鱼）。")
        return self.op

    def to_json(self):
        return asdict(self)


class NotCompiled(Exception):
    """The question could not be turned into one complete, unambiguous query."""


class AmbiguousLabel(NotCompiled):
    """A label the question names is in several columns (「unassigned」 in both ZMAP_CellType_predicted and
    ZMAP_Tissue_predicted): the user is asked which one, and the answer comes back as context["label_columns"]."""

    def __init__(self, label, table, columns):
        super().__init__(T("标签「{0}」在多列中出现", label))
        self.label, self.table, self.columns = label, table, columns


# ───────────────────────────── compile ─────────────────────────────

def compile_query(question, lexicon, context=None):
    context = context if isinstance(context, dict) else {}
    mentions, text = lexicon.link(question)
    kinds = defaultdict(list)
    for mention in mentions:
        kinds[mention.kind].append(mention)
    schema_mentions = kinds["column"] + kinds["value"]
    if EXTERNAL.search(text) and not schema_mentions:
        raise NotCompiled(T("问题指向参考图谱或其他流程"))

    genes = {m.value for m in kinds["gene"]}
    if not genes and context.get("gene") and re.search(r"(?<![其别])它(?!们)|这个基因|该基因|(?<![a-z])(?:it|this gene)(?![a-z])", text):
        genes = {normalized(context["gene"])}
    if len(genes) > 1:
        raise NotCompiled(T("提到了多个基因"))
    gene = next(iter(genes), None)
    if gene is not None and gene not in lexicon.genes:
        raise NotCompiled(T("基因不在当前文件的 var 中"))

    columns = []      # (mention, Column) for named columns and resolved roles
    individuals_unrecorded = False
    for mention in kinds["column"] + kinds["role"]:
        if mention.column is None:
            # 「几条鱼」 / "how many fish" with no fish ID in the file — only when the fish are what is counted:
            # 「RA 处理的胚胎里有多少个 PSM」 counts cells, the embryos only say where they came from.
            if mention.role == "individual" and COUNTED_INDIVIDUALS.search(text):
                individuals_unrecorded = True
                continue
            if mention.kind == "role":
                raise NotCompiled(T("当前文件没有可表示「{0}」的列", text[mention.start:mention.end]))
            continue
        if mention.kind == "role" and mention.candidates and lexicon.column(mention.table, mention.column).kind != "bool":
            raise NotCompiled(T("「{0}」可能对应多列", text[mention.start:mention.end]))
        columns.append((mention, lexicon.column(mention.table, mention.column)))
    entities = {m.value for m in kinds["entity"]}

    _known_object(text, mentions)
    filters, used = _filters(text, kinds, columns, lexicon, convert_flags=not (VALUES.search(text) and not COUNT.search(text)),
                             prefer=context.get("label_columns") or {})
    aggregate = next((name for name, pattern in AGGREGATES if re.search(pattern, text)), None)
    counting, listing, grouping = COUNT.search(text), LIST.search(text), GROUP.search(text)
    if aggregate == "range" and (counting or listing):      # 「500 到 1000 范围内的细胞有多少」 is a filter, not a range
        aggregate = None

    # ── a single gene
    if gene is not None:
        flags = list({c.name: (m, c) for m, c in columns if c.table == "var"}.values())
        if DETECTED.search(text) and (counting or "cells" in entities):
            return _checked(Query("obs", "gene_expression", gene=gene, filters=filters), lexicon)
        if EXPRESSION.search(text):
            # Generic words like 细胞类型 also describe the ZMAP reference; only an explicit file reference or a
            # column / label that exists in this file makes it a question about the upload.
            if not (FILE_SCOPE.search(text) or schema_mentions):
                raise NotCompiled(T("没有说明是上传文件里的表达"))
            group = _group_column(text, columns, used, grouping, filters)
            return _checked(Query("obs", "gene_expression", gene=gene, filters=filters, group_by=group), lexicon)
        if len(flags) == 1:
            return _checked(Query("var", "gene_field", flags[0][1].name, gene=gene), lexicon)
        raise NotCompiled(T("没有识别出要读的 var 字段"))

    if individuals_unrecorded and (counting or grouping):
        sample = lexicon.resolve_role("sample")
        return _checked(Query("obs", "individuals_unrecorded", sample[0].name if sample else None), lexicon)

    if counting and {"cells", "genes"} <= entities and not filters and not columns \
            and not any(re.search(rf"(?:{pattern})\s*{NUMBER}", text) for _, pattern in COMPARE):
        return _checked(Query("obs", "shape"), lexicon)       # 「一共几个细胞、几个基因」
    table = _table(columns, entities, filters)
    previous = None
    if aggregate and not columns and context.get("column") and COLUMN_PRONOUN.search(text):
        previous = lexicon.column(context.get("table") or "obs", context["column"])
        if previous is not None and table in (None, previous.table):
            table = previous.table
    if table is None:
        raise NotCompiled(T("没有识别出要统计的对象"))

    # ── the distribution of a numeric column (or the label counts of a category column)
    if DISTRIBUTION_CUE.search(text) or PLOT_WORD.search(text):
        candidates = [c for _, c in columns if c.table == table and c not in used]
        numeric = [c for c in candidates if c.kind == "numeric"]
        if len(numeric) == 1:
            group = _group_column(text, columns, used | {numeric[0]}, grouping, filters)
            plot = "box" if BOX_CUE.search(text) else "violin"
            return _checked(Query(table, "distribution", numeric[0].name, filters, group, plot=plot), lexicon)
        if not numeric and DISTRIBUTION_CUE.search(text) and len(candidates) == 1 and not filters:
            return _checked(Query(table, "values", candidates[0].name), lexicon)
        if PLOT_WORD.search(text) and not DISTRIBUTION_CUE.search(text) and not (counting or aggregate):
            raise NotCompiled(T("要画哪一个数值列？"))

    # ── a statistic of a numeric column
    if aggregate:
        numeric = [c for _, c in columns if _numeric(c) and c.table == table and c not in used]
        if not numeric and previous is not None and _numeric(previous):
            numeric = [previous]
        if len(numeric) != 1:
            raise NotCompiled(T("需要正好一个数值列来计算统计量"))
        group = _group_column(text, columns, used | {numeric[0]}, grouping, filters)
        return _checked(Query(table, "aggregate", numeric[0].name, filters, group, aggregate), lexicon)

    free = [c for _, c in columns if c not in used and c.table == table]
    # 「多少细胞拿到了 ZMAP 的细胞类型」: count the cells whose label is not "unassigned"
    if counting and ASSIGNED.search(text) and len(free) == 1 and "unassigned" in (free[0].labels or ()):
        return _checked(Query(table, "count", filters=[*filters, Filter(free[0].name, "ne", "unassigned")]), lexicon)
    if not counting and MAINLY.search(text) and len(free) == 1 and free[0].kind in ("category", "bool", "text") and not filters:
        return _checked(Query(table, "values", free[0].name), lexicon)
    # ── which values does a column take
    if not counting and not listing and VALUES.search(text) and len(free) == 1 and not filters:
        return _checked(Query(table, "values", free[0].name), lexicon)
    if not counting and listing and len(free) == 1 and not filters and free[0].kind in ("category", "bool"):
        return _checked(Query(table, "values", free[0].name), lexicon)

    # ── which rows match
    if listing and filters and not counting:
        return _checked(Query(table, "list", filters=filters), lexicon)

    if not counting:
        raise NotCompiled(T("没有识别出要做什么（计数、列出或统计量）"))
    # 「预测概率低于 0.5 的细胞有多少」 with no column that takes the 0.5: never count every cell instead
    if any(re.search(rf"(?:{pattern})\s*{NUMBER}", text) for _, pattern in COMPARE) and \
            not any(f.op in ("gt", "ge", "lt", "le") for f in filters):
        raise NotCompiled(T("有数值条件，但没认出它属于哪一列"))

    # ── how many
    row_entity = {"obs": "cells", "var": "genes"}[table] in entities
    group = _group_column(text, columns, used, grouping, filters)
    if group:
        free = [c for c in free if c.name != group]
    if not row_entity and len(free) == 1 and not group:
        target = free[0]
        if target.kind in ("category", "text", "id"):
            return _checked(Query(table, "distinct", target.name, filters), lexicon)
    if row_entity and not group and len(free) == 1 and free[0].kind in ("category", "text") and _counts_column(text, free[0], kinds):
        return _checked(Query(table, "distinct", free[0].name, filters), lexicon)
    if free and not row_entity:
        raise NotCompiled(T("不确定要数的是行还是某一列的取值"))
    return _checked(Query(table, "count", filters=filters, group_by=group), lexicon)


# What may stand between a count word and the counted thing: measure words and "different / distinct" are part
# of the bilingual counting vocabulary (they change nothing about what is counted), not filler words.
COUNT_HEAD = re.compile(r"(?:多少|几)(?:个|份|种|类|条|只|颗|行|组)?|哪些|哪几(?:个|种|类)?|"
                        r"(?<![a-z])(?:how many|which|number of)(?![a-z])")
COUNT_MODIFIER = re.compile(r"\s*(?:(?:不同|不重复|唯一)的?|(?:different|distinct|unique|total)\s+)?\s*")
LITERAL = re.compile(r"(?:true|false)(?![a-z])|-?\d")


def _numeric(column):
    """Numbers, also when few distinct values made the lexicon list them as labels (predicted hours: 14.0, 18.0…)."""
    if column.kind == "numeric":
        return True
    if column.kind != "category" or not column.labels:
        return False
    try:
        [float(label) for label in column.labels]
        return True
    except ValueError:
        return False


def _known_object(text, mentions):
    """Refuse when the thing right after a count word is not recognised (「几条鱼」 / "how many fish").

    Language-independent by construction: the counted thing must be something the vocabularies recognise
    (a column, label, concept, 细胞 / cells …) or a literal value, or the count word ends the clause
    (「细胞有多少」). There is no list of particles or filler words to skip; anything unrecognised there
    means we do not know what is being counted, and the question is left to the older route.
    """
    for match in COUNT_HEAD.finditer(text):
        start = match.end() + COUNT_MODIFIER.match(text, match.end()).end() - match.end()
        rest = text[start:]
        if not rest.strip() or re.match(r"[?？。.!！,，;；:：)）]", rest) or LITERAL.match(rest):
            continue
        if any(m.start <= start < m.end for m in mentions):
            continue
        # 「多少是 RA」「how many are RA」: a label or column two or three characters on is what is counted
        if any(start <= m.start <= start + 3 and m.kind in ("value", "column", "entity") for m in mentions):
            continue
        word = re.match(r"[\u4e00-\u9fff]{1,4}|[a-z][a-z0-9_.-]*|\S", rest)[0]
        raise NotCompiled(T("不认识要数的对象「{0}」", word))


def _filters(text, kinds, columns, lexicon, convert_flags=True, prefer=None):
    filters, used = [], set()
    by_column = defaultdict(list)
    for mention in kinds["value"]:
        if mention.candidates:
            others = [c[1] if isinstance(c, tuple) else c for c in mention.candidates]
            options = [mention.column] + [c for c in others if c != mention.column]
            chosen = (prefer or {}).get(str(mention.value))
            if chosen not in options:
                raise AmbiguousLabel(str(mention.value), mention.table, options)
            mention = replace(mention, column=chosen, candidates=())
        by_column[(mention.table, mention.column)].append(mention)
    for (table, name), mentions in by_column.items():
        values = list(dict.fromkeys(m.value for m in mentions))
        negated = any(NEGATION.search(text[max(0, m.start - 4):m.start]) for m in mentions)
        if len(values) == 1:
            filters.append(Filter(name, "ne" if negated else "eq", values[0]))
        elif not negated:
            filters.append(Filter(name, "in", values))
        else:
            raise NotCompiled(T("同时排除多个标签"))
        used.add(lexicon.column(table, name))
    for mention, column in columns:
        after = text[mention.end:mention.end + 24]
        before = text[max(0, mention.start - 6):mention.start]
        if column.kind == "numeric":
            for op, pattern in COMPARE:
                match = re.match(rf"\s*(?:的(?:值)?)?\s*(?:{pattern})\s*{NUMBER}", after)
                if match:
                    filters.append(Filter(column.name, op, match[1]))
                    used.add(column)
                    break
        elif column.kind == "bool" and (convert_flags or re.search(r"(?<![a-z])(?:true|false)(?![a-z])", after)):
            explicit = re.search(r"(?<![a-z])(true|false)(?![a-z])", after)
            state = (explicit[1] == "true") if explicit else True
            if NEGATION.search(before):
                state = not state
            filters.append(Filter(column.name, "eq", state))
            used.add(column)
    return filters, used


def _group_column(text, columns, used, grouping, filters=()):
    if not grouping:
        several = [f.column for f in filters if f.op == "in"]
        return several[0] if len(several) == 1 else None
    candidates = [(m, c) for m, c in columns if c.kind in ("category", "bool", "text") and c.table == "obs"]
    # 「WT 和 RA 各多少细胞」: the grouping column is the one whose labels were named
    if not candidates:
        named = [c for c in used if c.kind in ("category",) and c.table == "obs"]
        return named[0].name if len(named) == 1 else None
    after = [c for m, c in candidates if m.start >= grouping.start() and c not in used]
    pool = after or [c for _, c in candidates if c not in used]
    if len({c.name for c in pool}) == 1:
        return pool[0].name
    named = [c for c in used if c.kind == "category" and c.table == "obs"]
    return named[0].name if len(named) == 1 and not pool else None


def _counts_column(text, column, kinds):
    """True when the count word sits right before the column's mention (「几份样本」「多少种细胞类型」)."""
    for mention in kinds["role"] + kinds["column"]:
        if mention.column == column.name:
            before = text[max(0, mention.start - 6):mention.start]
            if re.search(r"(?:多少|几)(?:个|份|种|类|组)?\s*$|(?:多少|几)(?:个|份|种|类|组)?不同的?\s*$", before):
                return True
            if re.match(r"\s*(?:数(?:量)?|有多少种|有几种|的数量)", text[mention.end:mention.end + 6]):
                return True
    return False


def _table(columns, entities, filters):
    tables = {c.table for _, c in columns}
    if len(entities) == 1:
        return {"cells": "obs", "genes": "var"}[next(iter(entities))]
    if len(tables) == 1:
        return next(iter(tables))
    if not tables and not entities:
        return None
    if "obs" in tables and "cells" in entities:
        return "obs"
    return None


def _checked(query, lexicon):
    columns = lexicon.columns.get(query.table, {})
    for name in filter(None, [query.column if query.op not in ("gene_field",) else None, query.group_by,
                              *(f.column for f in query.filters)]):
        if name not in columns:
            raise NotCompiled(T("{0} 中没有 {1}", query.table, name))
    if query.op == "gene_field" and query.column not in lexicon.columns.get("var", {}):
        raise NotCompiled(T("var 中没有 {0}", query.column))
    for f in query.filters:
        if f.op in ("gt", "ge", "lt", "le") and columns[f.column].kind != "numeric":
            raise NotCompiled(T("{0} 不是数值列", f.column))
    return query


# ───────────────────────────── execute ─────────────────────────────

def _matcher(f):
    from zmap_matches import predicate

    if f.op == "in":
        targets = {normalized(v) for v in f.value}
        return lambda actual: normalized(visible_value(actual)) in targets
    if isinstance(f.value, bool):
        return lambda actual: boolean_flag(actual) is f.value
    if f.op == "eq":
        target = normalized(str(f.value))
        return lambda actual: normalized(visible_value(actual)) == target
    keep = predicate(f.op, str(f.value))
    return lambda actual: bool(keep(actual))


def _rows(node, n_rows, fields, filters, stats=None):
    """Yield dicts of the requested fields for rows that pass every filter (missing values never pass)."""
    from zmap_h5ad import frame_blocks, missing_value

    checks = [(f.column, _matcher(f)) for f in filters]
    names = tuple(dict.fromkeys([*fields, *(f.column for f in filters)]))
    if not names:
        for position in range(n_rows):
            yield position, {}
        return
    offset = 0
    for block in frame_blocks(node, names, n_rows):
        for position, values in enumerate(zip(*block)):
            row = dict(zip(names, values))
            if any(missing_value(row[name]) for name, _ in checks):
                if stats is not None:
                    stats["missing"] = stats.get("missing", 0) + 1
                continue
            if all(check(row[name]) for name, check in checks):
                yield offset + position, row
        offset += len(block[0]) if block else 0


def execute(dataset, file, query, lexicon):
    from zmap_h5ad import child, frame_info, missing_value

    node = child(dataset, query.table)
    n_rows, index, _ = frame_info(node)
    unit = T(UNIT[query.table])
    lead = T("解读：{0}", query.describe())
    source = T("来源 {0} · {1} · 查询层", file['name'], query.table)
    selection = {**file, "table": query.table}
    if query.table == "var" and query.op in ("count", "list"):
        # Keep the selected gene set (HVG / MT) for follow-ups like 「这些基因和 ZMAP 重叠多少」.
        from zmap_metadata import GENE_SET_FLAGS

        keys = [key for key, (_, names, _) in GENE_SET_FLAGS.items()
                if any(f.column in names and f.value is True for f in query.filters)]
        if keys:
            flag = next(f.column for f in query.filters if f.value is True)
            selection.update(gene_set=keys, column=flag)
    reply = {"routing": {"method": "query", "op": query.op, "query": query.to_json()}}

    if query.op == "shape":
        n_cells, n_genes = lexicon.rows["obs"], lexicon.rows["var"]
        return {**reply, "message": T("{0}\n共 {1:,} 个细胞、{2:,} 个基因。\n{3}", lead, n_cells, n_genes, source),
                "dataset_context": selection}

    if query.op == "gene_field":
        position = lexicon.genes[query.gene]
        from zmap_h5ad import display_value, frame_values

        value = display_value(frame_values(node, query.column, slice(position, position + 1))[0])
        label = visible_value(frame_values(node, index, slice(position, position + 1))[0]) if index else query.gene
        selection.update(gene=label, column=query.column)
        return {**reply, "message": T("{0}\n{1} 的 var.{2} 为 {3}。\n{4}.{5}", lead, label, query.column, value, source, query.column),
                "dataset_context": selection}

    if query.op == "gene_expression":
        return {**reply, **_gene_expression(dataset, file, query, lexicon, lead, source, selection)}

    if query.op == "distribution":
        return {**reply, **_distribution(node, n_rows, file, query, lead, source, selection)}

    if query.op == "individuals_unrecorded":
        message = T("{0}\n这份文件的 obs 里没有记录鱼（个体）编号的列，所以无法从文件确定这些细胞来自几条鱼。", lead)
        if query.column:
            counts = Counter(visible_value(row[query.column]) for _, row in _rows(node, n_rows, (query.column,), [])
                             if not missing_value(row[query.column]))
            labels = "、".join(label for label, _ in counts.most_common(4)) + ("…" if len(counts) > 4 else "")
            message += (T("相关的 obs.{0} 有 {1:,} 个样本（{2}）；一个样本可能混合了多条鱼或多个胚胎，样本数不等于鱼的数量。", query.column, len(counts), labels))
            selection["column"] = query.column
        return {**reply, "message": f"{message}\n{source}", "dataset_context": selection}

    if query.op == "list":
        fields = (index,) if index else ()
        stats = {}
        matches = [(position, row) for position, row in _rows(node, n_rows, fields, query.filters, stats)]
        names = [visible_value(row[index]) if index else str(position + 1) for position, row in matches]
        shown = "、".join(names[:6])
        message = T("{0}\n共 {1:,} 个{2}。", lead, len(names), unit) + (T("有 {0:,} 行缺失或无法比较。", stats['missing']) if stats.get("missing") else "")
        message += T("前 {0} 个：{1}", min(6, len(names)), shown) if names else ""
        if not names and query.filters:
            message += "\n" + _why_zero(node, n_rows, query, unit, lexicon)
        table = {**file, "kind": "match_summary", "headings": [T("名称或 ID")], "rows": [[n] for n in names[:50]],
                 "row_total": len(names)}
        if len(names) > 50:
            table["note"] = T("显示前 50 个，共 {0:,} 个。", len(names))
        return {**reply, "message": f"{message}\n{source}", "table": table, "dataset_context": selection}

    group = query.group_by
    fields = tuple(name for name in (group, query.column) if name)
    tally = defaultdict(list) if query.op == "aggregate" else defaultdict(Counter)
    skipped = 0
    scope_rows = 0
    for _, row in _rows(node, n_rows, fields, query.filters):
        scope_rows += 1
        label = visible_value(row[group]) if group else "合计"
        if group and missing_value(row[group]):
            skipped += 1
            continue
        if query.op == "count":
            tally[label]["n"] += 1
            continue
        value = row[query.column]
        if missing_value(value):
            skipped += 1
            continue
        if query.op == "aggregate":
            try:
                tally[label].append(float(value))
            except (TypeError, ValueError):
                skipped += 1
        else:
            tally[label][visible_value(value)] += 1

    note = T("有 {0:,} 行因缺失值跳过。", skipped) if skipped else ""
    if query.op == "values":
        counts = tally["合计"]
        rows = [[value, f"{count:,}"] for value, count in counts.most_common(50)]
        preview = "、".join(f"{value}（{count:,}）" for value, count in counts.most_common(3))
        missing = T("缺失 {0:,} 个。", skipped) if skipped else ""
        message = T("{0}\n{1}.{2} 有 {3:,} 个不同的值，{4}{5}为 {6}。", lead, query.table, query.column, len(counts), missing, T('最常见') if len(counts) > 3 else T('各取值'), preview)
        selection["column"] = query.column
        return {**reply, "message": f"{message}\n{source}.{query.column}", "dataset_context": selection,
                "table": {**file, "kind": "metadata_summary", "headings": [T("取值"), T("{0}数", unit)], "rows": rows}}

    def result(label):
        if query.op == "count":
            return tally[label]["n"]
        if query.op == "distinct":
            return len(tally[label])
        values = tally[label]
        if not values:
            return None
        if query.agg == "range":
            return f"{shown(min(values))} – {shown(max(values))}"
        return {"median": statistics.median, "mean": statistics.fmean, "max": max, "min": min, "sum": sum}[query.agg](values)

    def shown(value):
        if value is None:
            return "—"
        if isinstance(value, float) and not value.is_integer():
            return f"{value:,.4g}"
        return f"{int(value):,}" if isinstance(value, (int, float)) else str(value)

    title = {"count": T("{0}数", unit), "distinct": T("不同值数"), "aggregate": T(AGG_TEXT.get(query.agg, ""))}[query.op]
    if not group:
        value = result("合计") if tally else (0 if query.op != "aggregate" else None)
        labels_text = ""
        if query.op == "distinct" and tally and len(tally["合计"]) <= 10:
            labels_text = "：" + "、".join(f"{k}（{v:,}）" for k, v in tally["合计"].most_common())
        what = {"count": T("共 {0} 个{1}", shown(value), unit), "distinct": T("{0}.{1} 有 {2} 个不同的值{3}", query.table, query.column, shown(value), labels_text),
                "aggregate": T("{0}.{1} 的{2}为 {3}", query.table, query.column, title, shown(value))}[query.op]
        if query.filters and query.op != "count":
            what += T("（范围内 {0:,} 个{1}）", scope_rows, unit)
        if query.filters and query.op == "count" and n_rows:
            share = (value or 0) / n_rows
            what += T("，占全部 {0:,} 个{1}的 {2}", n_rows, unit, f"{share:.1%}" if share == 0 or share >= 0.001 else "<0.1%")
        if query.op == "count" and not value and query.filters:
            note = (note + "\n" if note else "") + _why_zero(node, n_rows, query, unit, lexicon)
        return {**reply, "message": f"{lead}\n{what}。{note}\n{source}", "dataset_context": selection}
    labels = sorted(tally, key=lambda label: (-(result(label) or 0), label)) if query.op != "aggregate" else sorted(tally)
    rows = [[label, shown(result(label))] for label in labels[:100]]
    preview = "、".join(f"{label} {shown(result(label))}" for label in labels[:4])
    message = T("{0}\n共 {1:,} 个分组：{2}{3}。{4}", lead, len(labels), preview, T('，其余见表格') if len(labels) > 4 else '', note)
    return {**reply, "message": f"{message}\n{source}", "dataset_context": {**selection, "column": group},
            "table": {**file, "kind": "metadata_summary", "headings": [group, title], "rows": rows}}


def _why_zero(node, n_rows, query, unit, lexicon=None):
    """Why a filtered count came out 0: what each condition matches on its own, and the observed range of numbers."""
    from zmap_h5ad import missing_value

    parts, alones = [], []
    for f in query.filters:
        alone = sum(1 for _ in _rows(node, n_rows, (), [f]))
        alones.append(alone)
        text = T("单独满足「{0}」的有 {1:,} 个", f.text(query.table), alone)
        if f.op in ("gt", "ge", "lt", "le") or (f.op == "eq" and not isinstance(f.value, (bool, list))):
            numbers = []
            for _, row in _rows(node, n_rows, (f.column,), []):
                value = row[f.column]
                if missing_value(value):
                    continue
                try:
                    numbers.append(float(value))
                except (TypeError, ValueError):
                    numbers = None
                    break
            if numbers:
                text += T("（{0} 的实际范围 {1:.4g}–{2:.4g}）", f.column, min(numbers), max(numbers))
        elif isinstance(f.value, bool) and alone == 0:
            text += T("（这一列没有任何 {0}）", f.value)
            sibling = _flag_sibling(node, n_rows, query.table, f, lexicon)
            if sibling:
                text += T("；相近的 {0}.{1} 有 {2:,} 个 {3}", query.table, sibling[0], sibling[1], f.value)
        parts.append(text)
    if len(query.filters) > 1 and all(alones):
        lead = T("每个条件单独都有{0}，但同时满足的为 0：", unit)
    else:
        lead = T("结果为 0 的原因：")
    return lead + "；".join(parts) + "。"


def _flag_sibling(node, n_rows, table, f, lexicon):
    """Another True/False column with a similar name that is not empty (predicted_doublet → predicted_doublets)."""
    import difflib

    if lexicon is None:
        return None
    flags = [name for name, column in lexicon.columns.get(table, {}).items()
             if column.kind == "bool" and name != f.column]
    for name in difflib.get_close_matches(f.column, flags, n=3, cutoff=0.6):
        hits = sum(1 for _ in _rows(node, n_rows, (), [Filter(name, "eq", f.value)]))
        if hits:
            return name, hits
    return None


def _gene_expression(dataset, file, query, lexicon, lead, source, selection):
    from zmap_h5ad import child, frame_info, missing_value

    position = lexicon.genes[query.gene]
    vector, layer, unit = gene_vector(dataset, position, lexicon.rows["var"], lexicon.rows["obs"])
    selection["gene"] = query.gene
    if vector is None:
        raise NotCompiled(T("没有读到与 var 对应的表达矩阵"))
    obs = child(dataset, "obs")
    n_rows, _, _ = frame_info(obs)
    groups = defaultdict(list)
    for row_position, row in _rows(obs, n_rows, (query.group_by,) if query.group_by else (), query.filters):
        label = visible_value(row[query.group_by]) if query.group_by else "合计"
        if query.group_by and missing_value(row[query.group_by]):
            continue
        groups[label].append(vector[row_position])
    unit_text = unit or T("存储值")
    detect = unit is not None

    def stats(values):
        mean = sum(values) / len(values) if values else 0.0
        positive = sum(1 for v in values if v > 0)
        return mean, positive, len(values)

    layer_note = T("表达来源 {0}。", layer) + ("" if detect else T("X 可能已缩放，检出比例不适用。"))
    if not query.group_by:
        mean, positive, total = stats(groups["合计"])
        detail = T("，{0:,}/{1:,} 个细胞检出（{2:.1%}）", positive, total, positive / total) if detect and total else ""
        return {"message": T("{0}\n平均 {1} 为 {2:.4g}{3}。{4}\n{5}", lead, unit_text, mean, detail, layer_note, source),
                "dataset_context": selection}
    ranked = sorted(groups, key=lambda label: -stats(groups[label])[0])
    rows = []
    for label in ranked:
        mean, positive, total = stats(groups[label])
        rows.append([label, f"{mean:.4g}", f"{positive:,}/{total:,}" if detect else "—"])
    preview = "、".join(f"{r[0]} {r[1]}" for r in rows[:3])
    return {"message": T("{0}\n按平均 {1} 从高到低：{2}{3}。{4}\n{5}", lead, unit_text, preview, T('，其余见表格') if len(rows) > 3 else '', layer_note, source),
            "dataset_context": {**selection, "table": "obs", "column": query.group_by},
            "table": {**file, "kind": "metadata_summary", "headings": [query.group_by, T("平均 {0}", unit_text), T("检出细胞")],
                      "rows": rows[:100]}}


def _distribution(node, n_rows, file, query, lead, source, selection):
    """Values (and groups) of one numeric column for the page's box / violin plot with a threshold line."""
    from base64 import b64encode

    import numpy as np

    def encode(array):
        return b64encode(np.ascontiguousarray(array).tobytes()).decode("ascii")

    def floats(raw):
        try:
            return float(raw)
        except (TypeError, ValueError):
            return float("nan")

    fields = (query.column,) + ((query.group_by,) if query.group_by else ())
    shown, labels = [], []
    for _, row in _rows(node, n_rows, fields, query.filters):
        shown.append(floats(row[query.column]))
        if query.group_by:
            labels.append(None if missing_value_of(row[query.group_by]) else visible_value(row[query.group_by]))
    values = np.asarray(shown, dtype=np.float64)
    # Threshold counts always refer to the whole file, because saving filters the whole file.
    whole = values if not query.filters else np.asarray(
        [floats(row[query.column]) for _, row in _rows(node, n_rows, (query.column,), [])], dtype=np.float64)
    finite = values[np.isfinite(values)]
    if not len(finite):
        raise NotCompiled(T("{0}.{1} 没有可画的数值", query.table, query.column))
    integer = bool(np.all(np.mod(finite, 1) == 0))
    q1, median, q3 = (float(v) for v in np.percentile(finite, [25, 50, 75]))
    stats = {"n": int(len(finite)), "missing": int(len(values) - len(finite)), "min": float(finite.min()),
             "q1": q1, "median": median, "q3": q3, "max": float(finite.max()), "mean": float(finite.mean())}
    unit = T(UNIT[query.table])
    fmt = (lambda v: f"{v:,.0f}") if integer else (lambda v: f"{v:,.4g}")
    reading = (T("{0:,} 个{1}：最小 {2}，四分位 {3} / {4} / {5}，最大 {6}", stats['n'], unit, fmt(stats['min']), fmt(q1), fmt(median), fmt(q3), fmt(stats['max'])) + (T("；缺失 {0:,} 个", stats['missing']) if stats["missing"] else "") + "。")
    sampled = len(values) > PLOT_LIMIT
    keep_rows = np.sort(np.random.default_rng(0).choice(len(values), PLOT_LIMIT, replace=False)) if sampled else None
    plotted = values[keep_rows] if sampled else values
    chart = {"kind": "distribution", "title": T("{0}.{1} 的分布", query.table, query.column), "source": file["name"],
             "scope": T("{0:,} 个{1}", len(values), unit) + (T("（按筛选条件）") if query.filters else ""), "reading": reading,
             "upload_id": file["upload_id"], "name": file["name"], "table": query.table, "column": query.column,
             "unit": unit, "plot": query.plot or "violin", "integer": integer, "stats": stats,
             "keep": "le" if LOWER_IS_BETTER.search(query.column) else "ge", "threshold": median,
             "values": encode(plotted.astype(np.float32)), "sampled": sampled, "filtered": bool(query.filters),
             "total": int(len(whole))}
    if query.filters:
        chart["all_values"] = encode(whole.astype(np.float32))
    if query.group_by:
        order = sorted({label for label in labels if label is not None}, key=lambda s: (len(s) > 0, s))
        if len(order) > 60:
            raise NotCompiled(T("分组太多，无法画清楚"))
        index = {label: i for i, label in enumerate(order)}
        codes = np.asarray([index.get(label, 65535) for label in labels], dtype=np.uint16)
        chart.update(groups=order, group_by=query.group_by, group_codes=encode(codes[keep_rows] if sampled else codes))
    message = T("{0}\n{1}拖动图中的竖线（或输入数值）设定阈值，可以按阈值另存一份过滤后的 h5ad。", lead, reading)
    from zmap_topics import distribution as distribution_topic, summary_block

    topic = distribution_topic(query.table, query.column, stats, values, file["name"], 0)
    message += "\n" + "\n".join(summary_block(topic, readings=2, steps=2))
    return {"message": T("{0}\n来源 {1} · {2}.{3} · 查询层", message, file['name'], query.table, query.column), "chart": chart,
            "dataset_context": {**selection, "column": query.column}, "_topic": topic}


def missing_value_of(value):
    from zmap_h5ad import missing_value

    return missing_value(value)


def gene_vector(dataset, position, n_features, n_cells):
    """One gene's values across all cells, from the same layer order expression_summary uses."""
    import numpy as np
    from zmap_h5ad import SPARSE_FORMATS, child, encoding, matrix_shape

    layers = child(dataset, "layers")
    candidates = [(f"layers/{name}", child(layers, name), unit) for name, unit in
                  (("tpm_nolog", "TPM"), ("counts", T("计数")), ("raw_nolog", T("计数")))]
    candidates.append(("X", child(dataset, "X"), None))
    for layer, node, unit in candidates:
        shape = matrix_shape(node) if node is not None else None
        if not shape or shape != (n_cells, n_features):
            continue
        import h5py

        if isinstance(node, h5py.Dataset):
            return np.asarray(node[:, position], dtype=np.float64), layer, unit
        values = np.zeros(n_cells, dtype=np.float64)
        pointers = child(node, "indptr")[:]
        indices, data = child(node, "indices"), child(node, "data")
        if SPARSE_FORMATS[encoding(node)] == "CSC":
            start, stop = int(pointers[position]), int(pointers[position + 1])
            values[indices[start:stop]] = data[start:stop]
            return values, layer, unit
        step = 2_000_000
        for start in range(0, int(pointers[-1]), step):
            stop = min(start + step, int(pointers[-1]))
            hits = np.flatnonzero(indices[start:stop] == position) + start
            if len(hits):
                rows = np.searchsorted(pointers, hits, side="right") - 1
                values[rows] = data[start:stop][hits - start]
        if unit is not None and (values < 0).any():
            continue
        return values, layer, unit
    return None, None, None


# ───────────────────────────── entry point ─────────────────────────────

def which_column_reply(which, file, question):
    """Ask which column a label shared by several columns means; the answer (zmap_questions.pending_label_column)
    reruns the question with that column."""
    lines = [T("「{0}」在这几列里都有，你指的是哪一列？", which.label)]
    lines += [f"{n}  {which.table}.{name}" for n, name in enumerate(which.columns, 1)]
    lines.append(T("回复编号或列名。"))
    return {"message": "\n".join(lines), "routing": {"method": "query", "op": "which_column"},
            "_pending": ("pending_label_column", {"question": question, "label": which.label,
                                                  "columns": which.columns, "upload_id": file["upload_id"]})}


def try_answer(root, question, context=None):
    """Answer a question about the selected upload, or return None so the existing router answers it."""
    import h5py

    context = context if isinstance(context, dict) else {}
    original = question
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    if context.get("upload_id") != file["upload_id"]:
        context = {}
    question = normalized(question).replace(normalized(file["name"]), " ")
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        try:
            query = compile_query(question, lexicon, context)
        except AmbiguousLabel as which:
            return which_column_reply(which, file, original)
        except NotCompiled:
            return None
        reply = execute(dataset, file, query, lexicon)
        from zmap_provenance import mark

        used = [query.column, query.group_by, *(f.column for f in query.filters)]
        return mark(reply, dataset, used)


PREFERRED_OPS = {"aggregate", "shape"}


def try_preferred(root, question, context=None):
    """try_answer, but only for questions the older route cannot answer correctly (the file lookups that come before any action word)."""
    import h5py

    from zmap_provenance import provenance

    context = context if isinstance(context, dict) else {}
    if not context.get("upload_id"):
        return None
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    text = normalized(question).replace(normalized(file["name"]), " ")
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        try:
            query = compile_query(text, lexicon, context)
        except NotCompiled:
            return None
        predicted = set(provenance(dataset))
        used = {query.column, query.group_by, *(f.column for f in query.filters)}
        if not (query.op in PREFERRED_OPS or used & predicted
                or (query.op == "gene_expression" and DETECTED.search(text))):
            return None
    return try_answer(root, question, context)


def upload_evidence(root, question, context, gene):
    """(names a column/label of the selected file, gene is in its var, recognises anything else to do)
    — or None without an H5AD. The last flag is language-independent: it is True when the bilingual
    vocabularies find a column, label, concept (高变 / highly variable) or an operation word."""
    import h5py

    context = context if isinstance(context, dict) else {}
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    question = normalized(question).replace(normalized(file["name"]), " ")
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        mentions, _ = lexicon.link(question)
    schema = any(m.kind in ("column", "value") for m in mentions)
    concepts = any(m.kind in ("column", "value", "role") for m in mentions)   # 「基因 / gene」 alone says nothing
    operation = any(pattern.search(question) for pattern in (COUNT, LIST, VALUES, GROUP)) or \
        any(re.search(pattern, question) for _, pattern in (*AGGREGATES, *COMPARE[:4]))
    return schema, normalized(gene) in lexicon.genes, concepts or operation


def explain(root, question, context=None):
    """For logs and eval: the query that would run, or why none could be built."""
    import h5py

    context = context if isinstance(context, dict) else {}
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError) as exc:
        return {"compiled": False, "reason": str(exc)}
    question = normalized(question).replace(normalized(file["name"]), " ")
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        try:
            query = compile_query(question, lexicon, context if context.get("upload_id") == file["upload_id"] else {})
        except NotCompiled as exc:
            return {"compiled": False, "reason": str(exc)}
    return {"compiled": True, "query": query.to_json(), "describe": query.describe()}
