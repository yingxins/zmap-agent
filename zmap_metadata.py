"""Route simple metadata questions to the uploaded H5AD's obs and var tables."""

import re
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass

from zmap_uploads import list_saved_datasets, saved_dataset
from zmap_i18n import T


METADATA_TABLES = ("obs", "var")
TABLE_NAME = re.compile(r"(?<![a-z0-9_])(obs|var)(?![a-z0-9_])")
VAR_WORD = r"(?<![a-z0-9_])var(?![a-z0-9_])"
DISTINCT = re.compile(r"(?<![a-z0-9_])(?:unique|unqiue|distinct)(?![a-z0-9_])|唯一值|去重|不重复(?:的)?(?:值|取值)|不同(?:的)?(?:值|取值)|(?:哪些|所有|全部)取值")
COLUMNS = re.compile(r"列名|字段名|(?:哪些|所有|全部|每一)\s*(?:列|字段)|(?:show|list|what|which)\b[^?]{0,42}\bcolumns\b")
QUESTION = re.compile(r"哪些|什么|多少|几个|哪几|列出|查看|看看|\b(?:what|which|how many|show|list)\b")
DIMENSION_TOTALS = {
    "cell_total": ("obs", "细胞", re.compile(r"细胞(?!\s*(?:类型|群|亚型))|(?<![a-z0-9_])cells?(?![a-z0-9_]|\s+types?\b)")),
    "gene_total": ("var", "基因", re.compile(r"基因(?!\s*(?:组|型|名|编号))|(?<![a-z0-9_])genes?(?![a-z0-9_]|\s+(?:id|symbol|name)s?\b)")),
    "feature_total": ("var", "特征", re.compile(r"特征(?!\s*(?:名|类型|编号))|(?<![a-z0-9_])features?(?![a-z0-9_])")),
}
EXTERNAL_DATA = re.compile(r"参考图谱|官网|\b(?:zebrahub|reference atlas|zmap\.pages\.dev)\b")
ANALYSIS = re.compile(r"表达|启动子|轨迹|映射|可及性|\b(?:expression|umap|promoter)\b")
EXPRESSION_LEVEL = re.compile(r"高表达|低表达|表达(?:量)?[的算是]*[高低]|表达水平|\b(?:highly|lowly) expressed\b|\b(?:high|low) expression\b")
HVG_QUERY = re.compile(r"高(?:度)?(?:可变|变异|变)(?:基因)?|(?<![a-z0-9_])(?:h(?:ighly|igly)[\s_-]+variable(?:[\s_-]+genes?)?|hvgs?)(?![a-z0-9_])")
HVG_FIELDS = ("highly_variable", "is_highly_variable", "hvg", "is_hvg")
MITO_QUERY = re.compile(r"线粒体基因|(?<![a-z0-9_])(?:mitochondri(?:a|al|on)[\s_-]+genes?|mt[\s_-]+genes?|var\s*\.\s*mt)(?![a-z0-9_])")
VAR_FLAGS = (
    (HVG_QUERY, HVG_FIELDS, "高变基因"),
    (MITO_QUERY, ("mt", "mitochondrial", "is_mitochondrial", "mitochondrial_gene", "is_mitochondrial_gene"), "线粒体基因"),
)
GENE_SET_FLAGS = {"hvg": VAR_FLAGS[0], "mt": VAR_FLAGS[1]}
MT_SET_TERM = re.compile(r"(?<![a-z0-9_])mt(?![a-z0-9_])")
JOINT_FLAGS = re.compile(r"又是|既是|且是|同时|都(?:有|是|为)|交集|重叠|重合|[&＆+]|\b(?:both|intersection|overlap)\b")
FLAG_SET_QUESTION = re.compile(r"哪些基因|基因(?:的)?(?:当?中|里面?|列表|集合)|多大|规模|大小|\b(?:which genes|gene (?:set|list)|size|how large)\b")
NEGATED_FLAG = re.compile(r"不是|不属于|非高变|非线粒体|为\s*false|\bnot\b|!=")
ZMAP_NAME = re.compile(r"(?<![a-z0-9_])zmap(?![a-z0-9_])")
OVERLAP_QUERY = re.compile(r"重叠|重合|交集|共同基因|共有|\b(?:overlap|intersection|shared)\b")
WHOLE_GENE_SET = re.compile(r"(?:全量|全部|所有)基因|整份(?:数据|文件)|整个(?:数据集|文件)|\ball genes\b")
DISPERSION_NORM_QUERY = re.compile(r"(?<![a-z0-9_])(?:norm(?:ali[sz]ed)?[\s_-]+dispersions?|dispersions?[\s_-]+norm(?:ali[sz]ed)?)(?![a-z0-9_])|(?:归一化|标准化)(?:后的?)?\s*(?:离散度|dispersions?)|离散度(?:的)?(?:归一化|标准化)")
DISPERSION_QUERY = re.compile(r"(?<![a-z0-9_])dispersions?(?![a-z0-9_])|离散度")
DISPERSION_ALIASES = (
    (DISPERSION_NORM_QUERY, ("dispersions_norm", "dispersion_norm", "normalized_dispersion", "normalized_dispersions"), "归一化离散度"),
    (DISPERSION_QUERY, ("dispersions", "dispersion"), "离散度"),
)
NORMALIZED_FOLLOWUP = re.compile(
    r"(?:(?:那(?:么)?|它的|它)\s*)?(?:norm(?:ali[sz]ed)?|归一化|标准化)"
    r"(?:\s*完)?(?:\s*(?:之后|以后|过后|后))?"
    r"(?:\s*(?:的(?:值|数值|结果)?|值|数值|结果))?\s*(?:(?:是)?多少|呢|吗)?[\s?？。!！]*"
)
NORMALIZED_COLUMN = re.compile(r"(?:^|[\s_.-])norm(?:ali[sz]ed)?(?:$|[\s_.-])")
FIELD_QUESTION = re.compile(r"^(?:var\s*\.\s*)?[a-z][a-z0-9_.-]*(?:[ \t]+[a-z][a-z0-9_.-]*){0,4}\s*(?:的(?:值|数值)?)?\s*(?:是|为)?\s*(?:多少|什么|呢)\s*[?？。!！]*$")
GENE_REFERENCE = re.compile(r"(?<![其别])(?:它|他)(?!们)|这个基因|这个gene|该基因|刚才的基因|\b(?:it|its|this gene|that gene)\b")
GENE_LOOKUP = re.compile(rf"在不在(?:表(?:格)?里|\s*{VAR_WORD})|(?:在|有没有|是否有|能找到).{{0,30}}(?:表(?:格)?里|{VAR_WORD})|(?:表(?:格)?里|{VAR_WORD}).{{0,32}}(?:在不在|有没有|有这个基因|有\s*[a-z]|找到|信息|包含)|\bin\s+(?:the\s+)?var\b|\bvar\s+(?:contain|contains|have|has)\b")
GENE_ID_FIELDS = ("gene_symbol", "gene_name", "symbol", "feature_name", "gene_id", "ensembl_id", "feature_id")
QUERY_WORDS = {"var", "obs", "gene", "genes", "id", "is", "are", "in", "the", "this", "that", "it", "has", "have",
               "what", "does", "can", "you", "find", "show", "check", "if", "exists", "contain", "contains", "which",
               "high", "low", "highly", "lowly", "expressed", "expression", "h5ad", "tpm", "rna", "row", "top", "please",
               "a", "an", "as", "of", "on", "for", "from", "and", "present", "table", "considered", "relatively"}
FIELD_ALIASES = (
    (re.compile(r"物种|(?<![a-z0-9_])(?:species|organism)(?![a-z0-9_])"), ("species", "organism", "organism_ontology_term_id")),
    (re.compile(r"样本|(?<![a-z0-9_])samples?(?![a-z0-9_])"), ("sample", "sample_id", "sample_name")),
    (re.compile(r"实验条件|处理组|条件|(?<![a-z0-9_])(?:conditions?|treatments?|perturbations?)(?![a-z0-9_])"),
     ("condition", "treatment", "treatment_group", "perturbation")),
    (re.compile(r"组织|\btissues?\b"), ("tissue", "tissue name", "tissue_type")),
    (re.compile(r"细胞类型|\bcell\s*types?\b"), ("cell_type", "celltype", "harmony_annot")),
)
GROUP_MARKER = re.compile(r"每(?:一个|个|种|组)?|各(?:个|种|组)?|按(?:照)?|不同(?:的)?|\b(?:per|by|for each|for every)\s+")
COUNT_QUERY = re.compile(r"多少|几(?:个|只|条|种|颗|行|类)|总数|数量|个数|计数|(?:样本|细胞|基因|特征|个体|鱼|处理组|hvgs?)(?:数|只数)|\b(?:how\s+many|counts?|number\s+of)\b")
LIST_QUERY = re.compile(r"哪些|哪几|列出|名单|清单|列表|\b(?:which|list|show|identify|return)\b")
DOUBLET_QUERY = re.compile(r"双细胞|(?<![a-z0-9])doublets?(?![a-z0-9])")
ROW_COUNT = re.compile(r"(?:几|多少)行|行数|\brows?\b")
COUNT_SCOPE = re.compile(r"(?:当前|我的|刚上传(?:的)?|这(?:个|份)|该)(?:的)?\s*(?:文件|数据集?|样本|h5ad)(?:中|里(?:面)?)?(?:的)?|\b(?:in|from)\s+(?:this|the\s+current)\s+(?:file|dataset|sample)\b")
FILE_COUNT_WORDS = re.compile(r"请问|帮我|查一下|看一下|统计|现在|目前|当前|一共|总共|合计|总计|共计|所有|全部|已标记|标记为|总|共|有|是|为|个|只|颗|行|数|里(?:面)?|中|的|\b(?:are|there|what|is|the|total|does|it|contain|contains|true)\b|[\s,.!?，。！？:：()（）=]")
GROUP_ROLES = (
    (re.compile(r"处理组|处理条件|实验条件|条件|处理|(?<![a-z0-9_])(?:treatments?|conditions?|experimental groups?|groups?)(?![a-z0-9_])"),
     ("treatment", "condition", "treatment_group", "experimental_condition", "experimental_group", "perturbation", "group")),
    (re.compile(r"样本|(?<![a-z0-9_])samples?(?![a-z0-9_])"), ("sample", "sample_id", "sample_name", "orig.ident")),
    (re.compile(r"组织|(?<![a-z0-9_])tissues?(?![a-z0-9_])"), ("tissue", "tissue name", "tissue_type")),
    (re.compile(r"细胞类型|(?<![a-z0-9_])cell\s*types?(?![a-z0-9_])"), ("cell_type", "celltype", "harmony_annot")),
)
FISH_COUNT = re.compile(r"鱼|个体|动物|(?<![a-z0-9_])(?:fish|individuals?|animals?)(?![a-z0-9_])")
SAMPLE_COUNT = re.compile(r"样本|重复|(?<![a-z0-9_])(?:samples?|replicates?)(?![a-z0-9_])")
CELL_COUNT = re.compile(r"细胞|(?<![a-z0-9_])cells?(?![a-z0-9_])")
FISH_FIELDS = ("fish_id", "fish_identifier", "fish_number", "individual_id", "animal_id", "embryo_id", "specimen_id",
               "subject_id", "donor_id", "鱼编号", "个体编号")
# UCSC's danRer11 announcement identifies the assembly as Danio rerio.
# https://genome.ucsc.edu/goldenpath/newsarch.html
ZEBRAFISH_LABELS = {"danrer11", "grcz11", "danio rerio", "zebrafish", "斑马鱼"}
CHAT_VALUES = 10


class MetadataInput(Exception):
    pass


class MetadataRouteMissing(MetadataInput):
    """The question needs a lookup outside the deterministic routes."""


@dataclass(frozen=True)
class CountQuery:
    operation: str
    table: str
    label: str
    column: str | None = None


def normalized(value):
    return unicodedata.normalize("NFKC", value).casefold().strip()


def var_flag(question):
    return next((flag for flag in VAR_FLAGS if flag[0].search(question)), None)


def gene_set_keys(question):
    return [key for key, (pattern, _, _) in GENE_SET_FLAGS.items()
            if pattern.search(question) or (key == "mt" and MT_SET_TERM.search(question))]


def row_match_table(question):
    listing = LIST_QUERY.search(question)
    counting = COUNT_QUERY.search(question)
    if (not listing or EXTERNAL_DATA.search(question) or ZMAP_NAME.search(question)
            or (counting and counting.start() < listing.start())
            or re.search(r"多大|规模|大小|\b(?:size|how large)\b", question)):
        return None
    tables = set(TABLE_NAME.findall(question))
    if ANALYSIS.search(question) and not (tables and re.search(r"[=<>≥≤≠]", question)):
        return None
    targets = [(match.start(), table) for table, _, pattern in DIMENSION_TOTALS.values()
               if (match := pattern.search(question))]
    if len(tables) == 1:
        if (targets or var_flag(question) or DOUBLET_QUERY.search(question)
                or re.search(r"[=<>≥≤≠]|有哪些行|\brows?\b", question)):
            return next(iter(tables))
        return None
    if tables:
        return None
    if targets:
        return min(targets)[1]
    if var_flag(question) or MT_SET_TERM.search(question):
        return "var"
    if DOUBLET_QUERY.search(question):
        return "obs"
    return None


def metadata_request(message, context=None):
    question = normalized(message).replace("`", "")
    if ZMAP_NAME.search(question) and OVERLAP_QUERY.search(question):
        return "gene_overlap", question
    if EXTERNAL_DATA.search(question):
        return None
    if JOINT_FLAGS.search(question) and len(gene_set_keys(question)) > 1:
        return "flag_intersection", question
    if NORMALIZED_FOLLOWUP.fullmatch(question):
        return "gene_annotation", question
    counting = COUNT_QUERY.search(question)
    group = GROUP_MARKER.search(question)
    if (group and counting and not ANALYSIS.search(question)
            and not (group[0].startswith("不同") and counting.start() < group.start())
            and (group[0] in {"每组", "各组"} or not COUNT_QUERY.match(question[group.end():].lstrip()))
            and (TABLE_NAME.search(question) or any(pattern.search(question) for pattern in
                 (FISH_COUNT, SAMPLE_COUNT, CELL_COUNT, *(pattern for pattern, _ in GROUP_ROLES))))):
        return "group_count", question
    if DISTINCT.search(question):
        return "values", question
    if COLUMNS.search(question):
        return "columns", question
    if row_match_table(question):
        return "row_matches", question
    if EXPRESSION_LEVEL.search(question):
        return "gene_expression", question
    flag = var_flag(question)
    if flag:
        return ("metadata_count" if counting or FLAG_SET_QUESTION.search(question) else "gene_annotation"), question
    previous_gene = isinstance(context, dict) and context.get("gene")
    if not ANALYSIS.search(question):
        if (QUESTION.search(question) or previous_gene) and any(pattern.search(question) for pattern, _, _ in DISPERSION_ALIASES):
            return "gene_annotation", question
        if previous_gene and GENE_REFERENCE.search(question) and not FIELD_ALIASES[0][0].search(question):
            return "gene_annotation", question
        if counting and (TABLE_NAME.search(question) or (isinstance(context, dict) and context.get("upload_id"))
                         or any(pattern.search(question) for _, _, pattern in DIMENSION_TOTALS.values())
                         or any(pattern.search(question) for pattern, _ in FIELD_ALIASES)
                         or FISH_COUNT.search(question)):
            if not (previous_gene and FIELD_QUESTION.fullmatch(question)
                    and not re.search(r"^(?:obs|var)\s*\.", question)
                    and not any(pattern.search(question) for _, _, pattern in DIMENSION_TOTALS.values())
                    and not any(pattern.search(question) for pattern, _ in FIELD_ALIASES)):
                return "metadata_count", question
        if previous_gene and FIELD_QUESTION.fullmatch(question):
            return "gene_annotation", question
    if GENE_LOOKUP.search(question):
        return "gene", question
    if ANALYSIS.search(question) and not TABLE_NAME.search(question):
        return None
    field = next((fields for pattern, fields in FIELD_ALIASES if pattern.search(question)), ())
    if field and (QUESTION.search(question) or question.strip("?？") in {"物种", *field}):
        return ("species" if field[0] == "species" else "values"), question
    if TABLE_NAME.search(question) and QUESTION.search(question):
        return "values", question
    return None


def contains_name(question, name):
    return name_match(question, name) is not None


def name_match(question, name):
    return re.search(rf"(?<![a-z0-9_]){re.escape(normalized(name))}(?![a-z0-9_])", question)


def field_key(name):
    return re.sub(r"[\s_.-]+", "", normalized(name))


def role_column(fields, aliases):
    by_key = {field_key(name): name for name in fields}
    return next((by_key[field_key(alias)] for alias in aliases if field_key(alias) in by_key), None)


def normalized_annotation_column(fields, context):
    prior = context.get("column")
    if context.get("table") != "var" or not context.get("gene") or not isinstance(prior, str) or prior not in fields:
        raise MetadataInput(T("请先查一个基因的 var 数值字段，例如「tent5ba 的 dispersion 是多少」，再问「norm」。"))
    if NORMALIZED_COLUMN.search(normalized(prior)):
        return prior
    aliases = DISPERSION_ALIASES[0][1] if DISPERSION_QUERY.fullmatch(normalized(prior)) else ()
    column = role_column(fields, aliases + (f"{prior}_norm", f"{prior}_normalized", f"normalized_{prior}",
                                             f"{prior}_normalised", f"normalised_{prior}", f"norm_{prior}"))
    if column is None:
        raise MetadataInput(T("var.{0} 没有匹配到对应的归一化字段。可以查看 var 列名来指定字段。", prior))
    return column


def annotation_fields(question, fields):
    """Resolve named measures before matching literal var column names."""
    lookup = question
    for pattern, _, _ in VAR_FLAGS:
        lookup = pattern.sub(" ", lookup)
    selected = []
    missing = []
    for pattern, aliases, label in DISPERSION_ALIASES:
        if pattern.search(lookup):
            field = role_column(fields, aliases)
            if field:
                selected.append(field)
            else:
                missing.append(label)
            lookup = pattern.sub(" ", lookup)
    for field in sorted(fields, key=len, reverse=True):
        terms = re.split(r"[\s_.-]+", normalized(field))
        separated = r"[\s_.-]+".join(map(re.escape, terms))
        pattern = rf"(?<![a-z0-9_]){separated}(?![a-z0-9_])"
        lookup, count = re.subn(pattern, " ", lookup)
        if count and field not in selected:
            selected.append(field)
    return selected, lookup, missing


def current_upload(root, question, context):
    uploads = list_saved_datasets(root)
    named = [file for file in uploads if contains_name(question, file["name"])]
    if len({file["name"] for file in named}) > 1:
        raise MetadataInput(T("这条问题提到了多份数据。请先指定一份已上传的 H5AD 文件。"))
    active = next((file for file in (named or uploads) if file["upload_id"] == context.get("upload_id")), None)
    if active is None and context.get("upload_id") and not named:
        raise MetadataInput(T("当前数据文件已无法读取。请在「已上传的数据」里重新选择文件。"))
    if active is None and not named:
        # Nothing selected and no file named: never answer from whichever upload happens to be first.
        raise MetadataInput(T("请先上传或选择一份 H5AD 文件，再查询其中的细胞或基因注释。"))
    file = active or next((item for item in named if item["name"].casefold().endswith(".h5ad")), None)
    if file is None or not file["name"].casefold().endswith(".h5ad"):
        raise MetadataInput(T("请先上传或选择一份 H5AD 文件，再查询其中的细胞或基因注释。"))
    return saved_dataset(root, file["upload_id"]), file


def select_fields(question, mode, frames, context):
    found_tables = set(TABLE_NAME.findall(question))
    if len(found_tables) > 1:
        raise MetadataInput(T("请先指定一张表，例如「列出 obs 的所有唯一值」。"))
    named = next(iter(found_tables), None)
    recent = context.get("table")
    preferred = named or ("obs" if mode == "species" else recent)
    choices = (named or "obs",) if named or mode == "species" else METADATA_TABLES
    if mode == "columns":
        return preferred or "obs", []

    all_fields = {table: fields + ([index] if index else []) for table, (_, index, fields) in frames.items()}
    matches = [(table, field) for table in choices for field in all_fields[table] if contains_name(question, field)]
    qualified = re.search(r"\b(obs|var)\s*\.\s*([a-z0-9_.-]+)", question)
    if qualified:
        matches = [(table, field) for table, field in matches
                   if table == qualified[1] and normalized(field).startswith(qualified[2].rstrip("."))]
        if not matches:
            raise MetadataRouteMissing(T("{0} 中找不到「{1}」这列。可以问「{2} 有哪些列」。", qualified[1], qualified[2].rstrip('.'), qualified[1]))
    elif mode == "species":
        matches = [(table, field) for table, field in matches if normalized(field) in FIELD_ALIASES[0][1]]
    if not matches:
        for pattern, aliases in FIELD_ALIASES:
            if pattern.search(question):
                for alias in aliases:
                    matches = [(table, field) for table in choices for field in all_fields[table] if field_key(field) == field_key(alias)]
                    if matches:
                        break
                if not matches:
                    raise MetadataRouteMissing(T("{0} 中找不到 {1} 对应的列。可以先问「obs 有哪些列」。", named or T('obs 和 var'), aliases[0]))
                break
    if matches:
        if preferred and any(table == preferred for table, _ in matches):
            matches = [(table, field) for table, field in matches if table == preferred]
        tables = {table for table, _ in matches}
        if len(tables) > 1:
            raise MetadataInput(T("两张表都有匹配的列。请加上表名，例如「obs.") + matches[0][1] + T(" 的唯一值」。"))
        return matches[0][0], [field for _, field in matches]

    table = preferred or "obs"
    if table not in METADATA_TABLES:
        raise MetadataInput(T("可以汇总 obs 或 var 的唯一值。请说「obs 的所有唯一值」或指定其中一列。"))
    column = context.get("column")
    if not named and re.search(r"这一?列|该列|\b(?:this|that) column\b", question) and column in all_fields[table]:
        return table, [column]
    return table, []


def visible_value(value):
    from zmap_h5ad import text

    return text(value) or T("（空字符串）")


def boolean_flag(value):
    state = normalized(visible_value(value))
    if state in {"true", "1", "1.0", "yes"}:
        return True
    if state in {"false", "0", "0.0", "no"}:
        return False
    return None


def count_rows(counts, limit=None):
    return [[visible_value(value), f"{count:,}"] for value, count in counts.most_common(limit)]


def group_columns(question, fields):
    marker = GROUP_MARKER.search(question)
    scope = question[marker.end():]
    count = COUNT_QUERY.search(scope)
    group_phrase = scope[:count.start()] if count else scope
    candidates = []
    for field in fields:
        match = name_match(group_phrase, field)
        if match:
            candidates.append((match.start(), 0, -len(match[0]), match.end(), field))
    for pattern, aliases in GROUP_ROLES:
        match = pattern.search(group_phrase)
        field = role_column(fields, aliases)
        if match and field:
            candidates.append((match.start(), 1, -len(match[0]), match.end(), field))
    if candidates:
        _, _, _, end, group = min(candidates)
    elif marker[0] in {"每组", "各组"}:
        end, group = 0, role_column(fields, GROUP_ROLES[0][1])
    else:
        end, group = 0, None
    if not group:
        raise MetadataRouteMissing(T("obs 里找不到匹配的分组字段。请先问「obs 有哪些列」，或指定例如 condition 的字段名。"))

    target = question[:marker.start()] + " " + scope[end:]
    if FISH_COUNT.search(target):
        fish = role_column(fields, FISH_FIELDS)
        if fish:
            return group, fish, T("个体 ID"), False
        sample = role_column(fields, GROUP_ROLES[1][1])
        if sample:
            return group, sample, T("样本标签"), True
        raise MetadataInput(T("obs 中找不到鱼个体 ID 或样本 ID 字段。请指定记录个体或样本的那一列。"))
    if SAMPLE_COUNT.search(target):
        sample = role_column(fields, GROUP_ROLES[1][1])
        if not sample:
            raise MetadataInput(T("obs 中找不到样本 ID 字段。请指定记录样本的列。"))
        return group, sample, T("样本标签"), False
    for pattern, aliases in GROUP_ROLES[2:]:
        if pattern.search(target):
            column = role_column(fields, aliases)
            if column:
                return group, column, T("不同取值"), False
            raise MetadataInput(T("obs 里找不到匹配的计数字段。请指定要在哪一列去重。"))
    named = [field for field in fields if contains_name(target, field)]
    if len(named) == 1:
        return group, named[0], T("不同取值"), False
    if CELL_COUNT.search(target):
        return group, None, T("细胞"), False
    raise MetadataInput(T("请指定要按组统计细胞、样本标签还是鱼个体。"))


def answer_group_count(node, info, file, question):
    from zmap_h5ad import frame_blocks, missing_value

    n_rows, _, fields = info
    if n_rows is None:
        raise MetadataInput(T("这份文件的 obs 表暂时无法读取。"))
    group, unit, unit_label, proxy = group_columns(question, fields)
    counts = Counter()
    units = defaultdict(set)
    missing_groups = missing_units = 0

    def missing_label(value):
        return missing_value(value) or value in ("", b"")

    for columns in frame_blocks(node, (group, unit) if unit else (group,), n_rows):
        labels = columns[0]
        members = columns[1] if unit else [None] * len(labels)
        for label, member in zip(labels, members):
            if missing_label(label):
                missing_groups += 1
                continue
            counts[label] += 1
            if unit:
                if missing_label(member):
                    missing_units += 1
                else:
                    units[label].add(member)

    rows = []
    for label, cells in sorted(counts.items(), key=lambda item: visible_value(item[0])):
        if unit:
            members = sorted(map(visible_value, units[label]))
            shown = "、".join(members[:8]) + ("…" if len(members) > 8 else "")
            rows.append([visible_value(label), f"{len(members):,}", f"{cells:,}", shown or "—"])
        else:
            rows.append([visible_value(label), f"{cells:,}"])
    headings = [T("分组（{0}）", group), T("{0}数", unit_label), T("细胞数"), T("{0} 取值预览", unit)] if unit else [T("分组（{0}）", group), T("细胞数")]
    evidence = T("按 obs.{0} 分组，在各组内对 obs.{1} 去重计数。", group, unit) if unit else T("按 obs.{0} 分组并统计细胞行数。", group)
    notes = []
    if missing_groups:
        notes.append(T("有 {0:,} 行缺少 {1}，未纳入分组。", missing_groups, group))
    if missing_units:
        notes.append(T("已分组的细胞中，有 {0:,} 行缺少 {1}，未计入{2}数。", missing_units, unit, unit_label))
    overlap = sum(n > 1 for n in Counter(value for distinct in units.values() for value in distinct).values())
    if overlap:
        notes.append(T("有 {0:,} 个不同的 {1} 标签跨组出现，组内分别计数。", overlap, unit))
    preview = "、".join(f"{label} {count}" for label, count, *_ in rows[:3])
    if len(rows) > 3:
        preview += T("，其余见表格")
    result = T("{0}数为 {1}。", unit_label, preview) if preview else ""
    proxy_note = T("鱼只数需要样本与鱼个体的对应记录。") if proxy else ""
    return {"message": T("找到 {0:,} 个分组。{1}{2}{3}\n来源 {4} · obs · {5:,} 行", len(counts), result, evidence, proxy_note, file['name'], n_rows),
            "table": {**file, "kind": "metadata_summary", "headings": headings, "rows": rows, "note": " ".join(notes)},
            "dataset_context": {**file, "table": "obs"}}


def matching_features(node, info, question, previous_gene):
    from zmap_h5ad import frame_values, text

    n_rows, index, fields = info
    query = re.sub(r"\bvar\s*\.\s*", "", question)
    mentions = {token for token in re.findall(r"[a-z][a-z0-9_:-]*(?:\.[a-z0-9_:-]+)*", query)
                if token not in QUERY_WORDS}
    if not mentions and previous_gene:
        mentions.add(normalized(previous_gene))
    if not mentions:
        raise MetadataInput(T("请给出基因名或基因 ID，例如「cdx4 在 var 里吗？」。"))
    names = [name for name in fields if normalized(name) in GENE_ID_FIELDS]
    identifiers = list(dict.fromkeys(([index] if index else []) + names))
    if not identifiers:
        raise MetadataInput(T("var 中找不到可用于匹配基因名或基因 ID 的字段。"))
    matches = {}
    for name in identifiers:
        for start in range(0, n_rows, 16_384):
            values = frame_values(node, name, slice(start, min(start + 16_384, n_rows)))
            for position, value in enumerate(values, start):
                key = normalized(text(value))
                if key in mentions:
                    matches.setdefault(key, set()).add(position)
    if len(matches) == 1:
        gene, positions = next(iter(matches.items()))
        return gene, sorted(positions)
    if not matches and len(mentions) == 1:
        return next(iter(mentions)), []
    raise MetadataInput(T("请先问一个基因，例如「cdx4 在 var 里吗？」。"))


def expression_summary(dataset, n_features, position, question):
    from zmap_h5ad import child, expression_totals, frame_info, matrix_shape

    layers = child(dataset, "layers")
    obs_rows = frame_info(child(dataset, "obs"))[0]
    candidates = [(f"layers/{name}", child(layers, name), unit) for name, unit in
                  (("tpm_nolog", "TPM"), ("counts", T("计数")), ("raw_nolog", T("计数")))]
    candidates.append(("X", child(dataset, "X"), None))
    for layer, node, unit in candidates:
        shape = matrix_shape(node)
        if not shape or not shape[0] or shape[1] != n_features or (obs_rows is not None and shape[0] != obs_rows):
            continue
        try:
            totals, detected = expression_totals(node, position, require_nonnegative=unit is not None)
        except (OSError, ValueError, TypeError, IndexError):
            continue
        n_cells = shape[0]
        mean = totals[position] / n_cells
        scope = T("表达来源 {0} · 当前文件的全部 {1:,} 个细胞。", layer, n_cells)
        if unit is None:
            rank = int((totals > totals[position]).sum()) + 1
            return T("X 中的平均存储值为 {0:.4g}，在 {1:,} 个特征中排第 {2:,}。表达单位需要由数据来源确认。\n{3}", mean, n_features, rank, scope)
        if not detected:
            return T("这一层在当前文件的 {0:,} 个细胞中均为零。平均 {1} 为 0。\n{2}", n_cells, unit, scope)
        observed = int((totals > 0).sum())
        rank = int((totals > totals[position]).sum()) + 1
        top = rank / observed * 100
        match = re.search(r"(?:前|\btop\s*)(\d+(?:\.\d+)?)\s*%", question)
        threshold = float(match[1]) if match else 10
        if not 0 < threshold <= 100:
            raise MetadataInput(T("请把高表达的百分比阈值设在 0 到 100 之间，例如「按前 5% 判断」。"))
        verdict = T("达到相对高表达阈值") if top <= threshold else T("排名在高表达阈值之外")
        return (T("平均 {0} 为 {1:.4g}，{2:,}/{3:,} 个细胞检出（{4:.1%}）。在 {5:,} 个检出特征中按均值排第 {6:,}（前 {7:.2f}%）。按前 {8:g}% 的口径，{9}。\n{10}", unit, mean, detected, n_cells, detected / n_cells, observed, rank, top, threshold, verdict, scope))
    return T("当前文件没有读到与 var 特征对应的表达矩阵。可以查看下方的 var 原表注释。")


def answer_gene(dataset, node, info, file, mode, question, context):
    from zmap_h5ad import PAGE_ROWS, display_value, frame_values, view_link

    n_rows, index, fields = info
    if n_rows is None:
        raise MetadataInput(T("这份文件的 var 表暂时无法读取。"))
    requested = []
    missing_fields = []
    flag = var_flag(question) if mode == "gene_annotation" else None
    flag_field = role_column(fields, flag[1]) if flag else None
    lookup = question
    previous_gene = context.get("gene")
    if mode == "gene_annotation":
        if NORMALIZED_FOLLOWUP.fullmatch(question):
            requested = [normalized_annotation_column(fields, context)]
            lookup = ""
        else:
            requested, lookup, missing_fields = annotation_fields(question, fields)
            if flag_field and flag_field not in requested:
                requested.insert(0, flag_field)
            if previous_gene and (GENE_REFERENCE.search(question) or (not requested and FIELD_QUESTION.fullmatch(question))):
                lookup = ""
    gene, matches = matching_features(node, info, lookup, previous_gene)
    selection = {**file, "table": "var", "gene": None}
    source = T("来源 {0} · var", file['name'])
    if not matches:
        return {"message": T("在这份文件的 var 中未找到「{0}」的精确匹配。检索了特征索引和可用的基因 ID 字段。\n{1}", gene, source),
                "dataset_context": selection}
    if len(matches) > 1:
        return {"message": T("「{0}」在 var 中匹配到 {1:,} 行。请用对应的基因 ID 指定一行。\n{2}", gene, len(matches), source),
                "dataset_context": selection}
    position = matches[0]
    row = slice(position, position + 1)
    label = display_value(frame_values(node, index, row)[0]) if index else gene
    selection["gene"] = gene
    message = T("在 var 中找到了 {0}，位于第 {1:,} 行。", label, position + 1)
    if mode == "gene_expression":
        message += "\n" + expression_summary(dataset, n_rows, position, question)
    values = [[name, display_value(frame_values(node, name, row)[0])] for name in requested or fields]
    if mode == "gene_annotation":
        if flag:
            if flag_field:
                value = dict(values)[flag_field]
                message = (T("{0} 的{1}标记为 {2}（var.{3}）。", label, flag[2], value, flag_field) if value != "—"
                           else T("{0} 在 var.{1} 中的标记缺失。", label, flag_field))
                source += f".{flag_field}"
            else:
                message = T("在 var 中找到了 {0}。这份表缺少{1}标记字段。", label, flag[2])
        elif len(requested) == 1:
            field, value = values[0]
            message = T("{0} 的 var.{1} 为 {2}。", label, field, value)
            source += f".{field}"
        elif requested:
            preview = "，".join(f"{name} = {value}" for name, value in values[:3])
            message = T("{0} 的 var 注释为 {1}{2}。", label, preview, T('，其余见表格') if len(values) > 3 else '')
        elif missing_fields:
            message = T("这份文件的 var 表缺少{0}字段。", '、'.join(missing_fields))
        else:
            raise MetadataRouteMissing(T("当前问题还未匹配到 {0} 的 var 字段。可以先查看 var 的字段名。", label))
        if len(requested) == 1:
            selection["column"] = requested[0]
        if missing_fields and requested:
            message += T("var 中缺少{0}字段。", '、'.join(missing_fields))
    link = {**view_link(T("查看基因所在的 var 表页"), "var"), "page": position // PAGE_ROWS}
    return {"message": f"{message}\n{source}", "dataset_context": selection,
            "table": {**file, "kind": "metadata_summary", "headings": [T("字段"), T("var 原表值")], "rows": values,
                      "note_link": link}}


def answer_dimension_total(dataset, nodes, frames, file, mode):
    from zmap_h5ad import child, count_frame_values, matrix_shape

    table, noun, _ = DIMENSION_TOTALS[mode]
    count, _, fields = frames[table]
    source = T("{0} 行数", table)
    if count is None:
        shape = matrix_shape(child(dataset, "X"))
        if shape is None:
            raise MetadataInput(T("统计{0}数需要可读取的 {1} 行索引或 X 矩阵维度。", noun, table))
        axis = METADATA_TABLES.index(table)
        count, source = shape[axis], (T("X 行数") if axis == 0 else T("X 列数"))
    extra = ""
    if mode == "gene_total":
        noun = T("特征")
        feature_type = role_column(fields, ("feature_types", "feature_type"))
        if feature_type:
            counts, _ = count_frame_values(nodes[table], feature_type, count)
            genes = sum(n for value, n in counts.items()
                        if normalized(visible_value(value)) in {"gene expression", "gene", "rna", "gex"})
            source = f"var.{feature_type}"
            if genes:
                extra = T("var 共 {0:,} 个特征。", count) if genes != count else ""
                count, noun = genes, T("基因特征")
            else:
                extra = T("类型列中没有找到基因表达标签。")
        elif role_column(fields, ("gene_id", "gene_ids", "gene_name", "gene_symbol", "gene_symbols")):
            noun = T("基因特征")
        else:
            extra = T("基因数需要可识别的基因特征注释。")
    return {"message": T("当前文件共有 {0:,} 个{1}。{2}\n来源 {3} · {4}", count, noun, extra, file['name'], source),
            "dataset_context": {**file, "table": table}}


def is_file_count(question, measure):
    scope = COUNT_SCOPE.sub(" ", question)
    scope = measure.sub(" ", scope)
    scope = TABLE_NAME.sub(" ", COUNT_QUERY.sub(" ", scope))
    return not FILE_COUNT_WORDS.sub("", scope)


def resolve_count_query(question, frames):
    flag = var_flag(question)
    if flag:
        measure, aliases, label = flag
        if not is_file_count(question, measure):
            raise MetadataRouteMissing(T("请指定整份文件的{0}总数，或先选定要统计的数据子集。", label))
        column = role_column(frames["var"][2], aliases)
        if column is None:
            raise MetadataInput(T("这份文件的 var 缺少{0}标记列，无法统计已标记的数量。", label))
        return CountQuery("flag", "var", label, column)

    tables = set(TABLE_NAME.findall(question))
    if len(tables) == 1 and ROW_COUNT.search(question) and is_file_count(question, ROW_COUNT):
        table = next(iter(tables))
        mode = "cell_total" if table == "obs" else "feature_total"
        return CountQuery(mode, table, DIMENSION_TOTALS[mode][1])
    for mode, (table, label, pattern) in DIMENSION_TOTALS.items():
        if (not tables or tables == {table}) and pattern.search(question) and is_file_count(question, pattern):
            return CountQuery(mode, table, label)
    return None


def answer_flag_count(node, info, file, query):
    from zmap_h5ad import count_frame_values

    row_total = info[0]
    counts, missing = count_frame_values(node, query.column, row_total)
    decoded = Counter()
    for value, count in counts.items():
        decoded[boolean_flag(value)] += count
    marked = decoded[True]
    recognized = marked + decoded[False]
    unknown = row_total - missing - recognized
    exclusions = [T("{0:,} 行{1}", count, reason) for count, reason in ((missing, T("缺失")), (unknown, T("无法识别"))) if count]
    detail = T("另有{0}。", '、'.join(exclusions)) if exclusions else ""
    scope = [key for key, flag in GENE_SET_FLAGS.items() if flag[2] == query.label]
    return {"message": T("当前文件标记了 {0:,} 个{1}。{2}\n来源 {3} · {4}.{5} · 共 {6:,} 行", marked, query.label, detail, file['name'], query.table, query.column, row_total),
            "dataset_context": {**file, "table": query.table, "column": query.column, "gene_set": scope}}


def answer_gene_set(node, info, file, mode, question, context):
    from zmap_gene_sets import gene_overlap, read_gene_sets, reference_gene_sets

    keys = gene_set_keys(question)
    if keys and NEGATED_FLAG.search(question):
        raise MetadataInput(T("请指定要比较的正向标记，例如「同时属于 MT 和 HVG 的基因」。"))
    if not keys and mode == "gene_overlap" and not WHOLE_GENE_SET.search(question):
        previous = context.get("gene_set")
        if isinstance(previous, list):
            keys = [key for key in GENE_SET_FLAGS if key in previous]
    flags = [GENE_SET_FLAGS[key] for key in keys]
    scope = " ∩ ".join("HVG" if key == "hvg" else "MT" for key in reversed(keys))
    sets = read_gene_sets(node, info, flags)
    context = {**file, "table": "var", "gene_set": keys}
    sources = "、".join(f"var.{name}" for name in sets.flag_columns)
    missing = T("有 {0:,} 行的标记不足以确认交集。", sets.unknown_flags) if sets.unknown_flags else ""
    if mode == "flag_intersection":
        names = sorted(sets.selected_names.values(), key=normalized)
        message = T("同时标记为 MT 和 HVG 的基因有 {0:,} 个。", len(names))
        if names:
            message += T("基因名包括 ") + "、".join(names[:8]) + (T("，其余见表格。") if len(names) > 8 else "。")
        if sets.selected_rows != len(names):
            message += T("两列同时为 True 的 var 行数为 {0:,}。", sets.selected_rows)
        reply = {"message": T("{0}{1}\n来源 {2} · {3}", message, missing, file['name'], sources), "dataset_context": context}
        if names:
            reply["table"] = {**file, "kind": "metadata_summary", "headings": [T("基因")], "rows": [[name] for name in names]}
        return reply

    if not sets.all_names:
        raise MetadataInput(T("当前文件的 var 缺少可与 ZMAP 对齐的基因标识。"))
    reference = reference_gene_sets()
    (all_counts, selected_counts), method, atlas_count = gene_overlap(sets, reference)
    overlap, total = all_counts
    message = T("整份文件与 ZMAP 重叠 {0:,} / {1:,} 个基因（{2:.2%}）。", overlap, total, overlap / total)
    if keys:
        shared, selected = selected_counts
        detail = (T("{0} 集合与 ZMAP 重叠 {1:,} / {2:,} 个基因（{3:.2%}）。", scope, shared, selected, shared / selected)
                  if selected else T("{0} 集合为空，与 ZMAP 重叠 0 个基因。", scope))
        message = f"{detail}{missing}\n{message}"
    if re.search(r"zmap\s*(?:里面?|中|的)?\s*的?\s*(?:hvgs?|高(?:度)?(?:可)?变)", question):
        # 「和 ZMAP 里的 HVG 重叠」: the reference has no HVG list here, so say what is being compared instead.
        message = (T("ZMAP 参考这里没有可用的高变基因（HVG）列表，无法和它的 HVG 比较。下面是{0}与 ZMAP 全部基因的重叠：\n{1}", T('你文件里的 ') + scope + ' ' if keys else T('你文件里的基因'), message))
    return {"message": T("{0}\n按{1}去重后比较。ZMAP 参考含 {2:,} 个可比基因。\n来源 {3} · var.{4}，ZMAP {5}", message, method, atlas_count, file['name'], sets.identifier_column, reference['asset_id']),
            "dataset_context": context}


def answer_metadata(root, request, context):
    import h5py
    from zmap_h5ad import child, count_frame_values, frame_info, view_link

    mode, question = request
    context = context if isinstance(context, dict) else {}
    path, file = current_upload(root, question, context)
    if context.get("upload_id") != file["upload_id"]:
        context = {}
    question = question.replace(normalized(file["name"]), " ")
    with h5py.File(path, "r") as dataset:
        nodes = {name: child(dataset, name) for name in METADATA_TABLES}
        frames = {name: frame_info(node) for name, node in nodes.items()}
        if mode in ("flag_intersection", "gene_overlap"):
            return answer_gene_set(nodes["var"], frames["var"], file, mode, question, context)
        if mode in DIMENSION_TOTALS:
            return answer_dimension_total(dataset, nodes, frames, file, mode)
        if mode == "metadata_count":
            query = resolve_count_query(question, frames)
            if query:
                if query.operation == "flag":
                    return answer_flag_count(nodes[query.table], frames[query.table], file, query)
                return answer_dimension_total(dataset, nodes, frames, file, query.operation)
            if any(pattern.search(question) for _, _, pattern in DIMENSION_TOTALS.values()):
                raise MetadataRouteMissing(T("请指定要统计哪个数据范围内的细胞或特征。"))
        if mode == "group_count":
            return answer_group_count(nodes["obs"], frames["obs"], file, question)
        if mode == "row_matches":
            from zmap_matches import resolve_filter, row_matches_reply

            section = row_match_table(question)
            node, info = nodes[section], frames[section]
            return row_matches_reply(node, info, file, section, *resolve_filter(node, info, section, question))
        if mode in ("gene", "gene_expression", "gene_annotation"):
            return answer_gene(dataset, nodes["var"], frames["var"], file, mode, question, context)
        section, selected = select_fields(question, mode, frames, context)
        if mode == "metadata_count" and not selected:
            raise MetadataRouteMissing(T("请指定要统计的对象或字段，例如「有多少基因」「有多少样本」或「obs.sample 的唯一值数」。"))
        if section not in frames or frames[section][0] is None:
            raise MetadataInput(T("此文件的注释表暂时无法读取。可以先在上传摘要里打开 obs 或 var。"))
        n_rows, _, fields = frames[section]
        display = {"kind": "metadata_summary", **file}
        selection = {**file, "table": section}
        source = T("来源 {0} · {1}", file['name'], section)
        if mode == "columns":
            return {"message": T("{0} 有 {1:,} 个字段、{2:,} 行。\n{3}", section, len(fields), n_rows, source),
                    "table": {**display, "headings": [T("字段")], "rows": [[field] for field in fields]},
                    "dataset_context": selection}

        if len(selected) == 1:
            field = selected[0]
            selection["column"] = field
            counts, missing = count_frame_values(nodes[section], field, n_rows)
            single_species = mode == "species" and counts and all(normalized(visible_value(value)) in ZEBRAFISH_LABELS for value in counts)
            lead = T("记录的物种是斑马鱼（Danio rerio）。") if single_species else ""
            unit = T("细胞") if section == "obs" else T("特征")
            summary = T("{0}.{1} 有 {2:,} 个不同的值，共 {3:,} 个{4}，缺失 {5:,} 个。", section, field, len(counts), n_rows, unit, missing)
            if len(counts) == 1:
                summary += T("该列记录值为 {0}。", visible_value(next(iter(counts))))
            elif counts:
                preview = "、".join(f"{value}（{count}）" for value, count in count_rows(counts, 3))
                summary += T("{0}为 {1}。", T('各取值及频数') if len(counts) <= 3 else T('最常见的取值及频数'), preview)
            display.update(headings=[T("原始值"), T("{0}数", unit)], rows=count_rows(counts, CHAT_VALUES))
            if len(counts) > CHAT_VALUES:
                display["note"] = T("显示频数最高的 {0} 个值。", CHAT_VALUES)
                display["note_link"] = view_link(T("查看全部 {0:,} 个唯一值", len(counts)), "values", section, field)
            return {"message": f"{lead}{summary}\n{source}.{field}", "table": display, "dataset_context": selection}

        rows = []
        for field in selected or fields:
            try:
                counts, missing = count_frame_values(nodes[section], field, n_rows)
            except (TypeError, ValueError, KeyError, IndexError, OSError):
                rows.append([field, "—", "—", T("此列暂时无法汇总")])
                continue
            examples = "、".join(visible_value(value) for value, _ in counts.most_common(3))
            if len(counts) > 3:
                examples += "…"
            rows.append([view_link(field, "values", section, field), f"{len(counts):,}", f"{missing:,}", examples or "—"])
        display.update(headings=[T("字段"), T("唯一值数"), T("缺失数"), T("常见取值")], rows=rows,
                       note=T("点击字段名可分页查看该列全部实际取值和频数。"))
        message = T("已按列汇总 {0} 的 {1:,} 个字段，共 {2:,} 行。\n{3}", section, len(rows), n_rows, source)
        return {"message": message, "table": display, "dataset_context": selection}


def read_unique_table(path, view, page):
    import h5py
    from zmap_h5ad import PAGE_ROWS, child, count_frame_values, frame_info, page_slice

    if len(view) != 3 or view[1] not in METADATA_TABLES or not isinstance(view[2], str):
        raise ValueError("Invalid metadata table")
    _, section, field = view
    with h5py.File(path, "r") as dataset:
        node = child(dataset, section)
        n_rows, index, fields = frame_info(node)
        if n_rows is None or (field not in fields and field != index):
            raise ValueError("Unknown metadata column")
        counts, missing = count_frame_values(node, field, n_rows)
    selection = page_slice(len(counts), page, PAGE_ROWS)
    rows = [[visible_value(value), f"{count:,}"] for value, count in counts.most_common(selection.stop)[selection]]
    return {"kind": "dataset_table", "headings": [T("原始值"), T("频数")], "rows": rows,
            "row_start": selection.start, "row_total": len(counts), "row_page": selection.start // PAGE_ROWS,
            "column_start": 0, "column_total": 1, "column_page": 0,
            "note": T("按频数排序 · 共 {0:,} 行 · 缺失 {1:,} 行", n_rows, missing)}
