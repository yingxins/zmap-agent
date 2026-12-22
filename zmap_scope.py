"""Is a question about the data at all? The first gate, and again the last one before the local model (zmap_parser).

The model reads a question against the selected upload, so it should only see questions that mention something in
that file or plainly ask about single-cell data. 「斑马鱼有几条腿」 mentions neither (the species label alone does not count):
it gets a short scope reply instead of a model answer built from whatever columns exist.
"""

import re

from zmap_i18n import T

# Words that only make sense about single-cell data or this tool. Generic verbs (compare, draw, list, save, 统计,
# 画, 比较) and generic nouns (file, status, distribution) are deliberately not here: 「比较一下奥巴马和特朗普」
# and "draw me a cat" use them too. They count only next to a real topic word (see early_in_scope).
DATA_WORDS = re.compile(
    r"细胞|基因|字段|列名|这一列|样本|注释|聚类|矩阵|数据集|这份数据|这个数据|当前数据|我的数据|上传的|阈值|物种|"
    r"测序深度|文库大小|文库|表达量|表达水平|表达模式|表达谱|高表达|低表达|共表达|差异表达|在哪.{0,6}表达|计数|线粒体|核糖体|方差|"
    r"(?:和|到|与|跟)参考|参考(?:上|里|中|数据|图谱|集)|"
    r"(?<![a-z])(?:obs|var|obsm|varm|uns|layers?|umap|pca|tsne|h5ad|anndata|clusters?|cells?|genes?|columns?|samples?|"
    r"expressed|expression|annotat\w*|matrix|dataset|species|organism|uploaded|upload|barcodes?|counts?|qc|"
    r"doublets?|hvgs?|library\s+sizes?|sequencing\s+depth|sequenced|transcript\w*|isoforms?|mito\w*|ribo\w*|variance|parallel\s+analysis)(?![a-z])(?!\s+phones?)|"
    r"(?-i:\b(?:DE|PCs?|PC\d+|QC|HVGs?)\b)|\b[0-9a-f]{16,}\b|"
    r"(?<![a-z0-9])[a-z][a-z0-9]*_[a-z0-9_]+", re.I)        # column-like identifiers: n_genes, X_umap, pct_counts_mt
SPECIES = re.compile(r"species|organism|物种|taxon", re.I)
SPECIES_VALUES = {"zebrafish", "danio rerio", "斑马鱼", "danio_rerio"}


def _mentions_file(root, question, context):
    """True/False when a selected file can be checked; None when there is no file to check against."""
    said = file_mention(root, question, context)
    return said if said is None else bool(said)


def file_mention(root, question, context):
    """The first words of the question that name a column or label of the selected file ("" if none; None when
    there is no file to check against)."""
    if not context.get("upload_id"):
        return None
    try:
        import h5py

        from zmap_lexicon import lexicon_for
        from zmap_metadata import MetadataInput, current_upload, normalized

        path, file = current_upload(root, "", context)
        if not file["name"].casefold().endswith(".h5ad"):
            return None
        with h5py.File(path, "r") as dataset:
            mentions, _ = lexicon_for(path, dataset).link(normalized(question))
    except (ImportError, OSError, ValueError, KeyError, MetadataInput):
        return None
    for mention in mentions:
        column = getattr(mention, "column", "") or ""
        value = str(getattr(mention, "value", "") or "").casefold()
        if mention.kind == "value" and (SPECIES.search(column) or value in SPECIES_VALUES):
            continue
        said = question[mention.start:mention.end].casefold() if hasattr(mention, "start") else value
        if said in EVERYDAY_GENE_WORDS or said in EVERYDAY_TISSUES or value in EVERYDAY_TISSUES:
            continue                          # "draw me a cat", "a broken heart": a gene or label by accident
        return said or value or column or "file"
    return ""


def card_words():
    """Topic words a tool card adds (zmap_cards.Card.words): a new feature's own words are in scope with its card."""
    global _CARD_WORDS
    if _CARD_WORDS is None:
        from zmap_cards import CARDS

        words = [card.words for card in CARDS if card.words]
        _CARD_WORDS = re.compile("|".join(f"(?:{w})" for w in words), re.I) if words else re.compile(r"(?!x)x")
    return _CARD_WORDS


_CARD_WORDS = None


def in_scope(root, question, context):
    """False only when the question names nothing about data and nothing in the selected file."""
    if DATA_WORDS.search(question):
        return True
    return _mentions_file(root, question, context) or False


def out_of_scope():
    return {"message": T("这个问题不在我能回答的范围里：我只回答 ZMAP 参考图谱，以及你上传的单细胞数据里的问题。"
                         "说「你能做什么」可以看能问哪些问题。"),
            "routing": {"method": "scope", "op": "out_of_scope"}, "local_metadata": True}


# ───────────────────────────── the early gate ─────────────────────────────
# Run right after a pending question of ours has had its chance: a question with no sign of being about this
# tool's world is refused before any router, rule or model sees it. Any one sign lets it through; the later
# layers still decide what it means.

TOOL_WORDS = re.compile(
    r"zmap|zebrahub|p32|图谱|官网|marker|标记基因|标志基因|标记物|特征基因|映射|投影|双细胞|热图|置换检验|主成分|降维|嵌入|"
    r"轨迹|启动子|可及性|发育阶段|发育时间|体节期|胚胎|箱线图|小提琴图|富集分析|参考数据|参考图谱|单细胞|测序|批次|去批次|整合效果|"
    r"差异表达|差异丰度|差异基因|细胞比例|细胞组成|预处理|高变基因|质控|低质量|(?:标准化|归一化|对数化)(?:过|一下|下|和|与)|(?:做|进行|帮我|请)\s*(?:一下)?\s*(?:标准化|归一化)|"
    r"(?<![a-z])(?:c4|zfin|atlas|portal|markers?|annotate|doublets?|heatmap|crosstab|permutation|differential|trajectory|"
    r"promoters?|accessib\w*|peaks?|atac|scrna|snrna|rna-?seq|hpf|somites?|embryos?|developmental|scrublet|scdblfinder|"
    r"scanpy|seurat|embeddings?|projections?|projected|benchmark\w*|violin|boxplot|enrichment|knn|min_dist|neighbors|zebrafish\s+atlas|batch\w*|scib|i?lisi|clisi|kbet|harmony|scanorama|scvi|pcr|pseudo-?bulk|deseq2?|pre-?process\w*|normali[sz]\w*|log1p|hvgs?|highly\s+variable|pydeseq2|edger|milo|sccoda|propeller|limma|wilcoxon|qc|low[\s-]*quality|filter_(?:cells|genes)|min_(?:genes|cells|counts)|bras|graph\s+connectivity|silhouette|isolated\s+labels?|nmi|"
    r"reference\s+(?:atlas|map\w*|data)|single[-\s]cell)(?![a-z])|\d+\s*hpf|\bpc\d+\b", re.I)
GREETING_ONLY = re.compile(
    r"\s*(?:你好|您好|嗨|哈喽|在吗|谢谢|多谢|感谢|谢了|再见|好的|好|可以|行|确认|取消|不用了?|算了|没事|ok(?:ay)?|"
    r"(?:hello|hi|hey)(?:\s+there)?|thanks?(?:\s+you)?(?:\s+so\s+much)?|thx|bye|yes|no|yep|nope|sure|cancel|confirm|got\s+it)"
    r"(?:[\s,，.。!！~～]+(?:你好|谢谢|ok|thanks|hi|hello|啊|呀|哦|了))*[\s,，.。!！?？~～]*", re.I)
HELP = re.compile(
    r"你(?:都)?能(?:做|干)什么|你会什么|怎么用|如何使用|使用说明|有(?:哪些|什么)功能|这个工具|帮助$|^帮助|"
    r"(?<![a-z])(?:what\s+can\s+you\s+do|what\s+do\s+you\s+do|how\s+do\s+i\s+use|how\s+does\s+this\s+work|"
    r"what\s+is\s+this(?:\s+tool)?|^\s*help\s*[?？!.]*$|help\s+me\s+get\s+started|get(?:ting)?\s+started|"
    r"where\s+(?:do|should)\s+i\s+start)(?![a-z])|怎么开始|从哪(?:里)?开始|入门", re.I)
TOKEN = re.compile(r"[a-z0-9][a-z0-9.\-:_]*[a-z0-9]|[a-z0-9]", re.I)
# Zebrafish gene symbols that are also everyday English words (wordfreq top 30,000 ∩ gene table): "draw me a cat",
# "she", "star wars" are not about genes. They still count next to a topic word ("cat 在哪里表达").
EVERYDAY_GENE_WORDS = frozenset("""
ace ache ada aes aga apc ar asl atm blm bora btc cad cars cast cat ccs cfb chad chico coil comp copa cope cp cs ctrl
dharma dlc dub ell espn ezra fas fer gale gan gc gem grasp hal hdr hells hp hrc hunk ide ids ik impact ins jun june
kin kl ky lat lyn mag mak mao marco mars max mb mcc mcu met mia mos moto mpg msc musk mvp ndp nes nrl numb org otc pam
pdf pes pigs plat pole polk poll ppl prep pts quo ran rel ren rest ret saga sars she sms sparta sri star strap sts sync
tank tat tec tg th timeless tub ust vent vip vox wars zak
""".split())
# Organ words of everyday speech (「心脏」 "heart"): a cell type only when the question is about biology data too.
EVERYDAY_TISSUES = frozenset("""
heart eye eyes lens skin blood liver muscle muscles brain bone bones gut intestine kidney fin fins tail head
心脏 心 眼 眼睛 皮肤 血 血液 肝 肝脏 肌肉 脑 大脑 骨 骨头 肠 肾 鳍 尾巴 头
""".split())


def _gene_tokens(text, genes):
    return [t for t in TOKEN.findall(text) if t.casefold() in genes and len(t) >= 2]


def _named_types(text, cell_types):
    """ZMAP cell types / tissues named in the text (from the dialog's aliases and the marker table)."""
    lowered = text.casefold()
    names = (item[0] if isinstance(item, tuple) else item for item in cell_types)
    found = [alias for alias in names if (len(alias) >= 3 or not alias.isascii()) and
             (re.search(rf"(?<![a-z0-9_]){re.escape(alias)}(?![a-z0-9_])", lowered) if alias.isascii() else alias in lowered)]
    try:
        from zmap_markers import find_type_spans

        found += [text[start:end].casefold() for start, end, _ in find_type_spans(text)]
    except Exception:  # noqa: BLE001 — a missing marker table must not refuse questions
        pass
    return found


FOLLOW_UP = re.compile(
    r"呢\s*[?？]?$|^那|^再|^还有|^换成|^改成|^只看|^看|它|这个|那个|这些|刚才|上一个|之前|同样|一样|所有|全部|阶段|时期|表达|归一化|"
    r"还需要|还要|下一步|接下来|然后|怎么办|改进|"
    r"(?<![a-z])(?:what\s+about|how\s+about|and\s+the|again|previous|same|instead|the\s+other|it|its|this|that|those|"
    r"all|only|stages?|express\w*|normali[sz]\w*|these|what\s+else|next|improve)(?![a-z])", re.I)
STATUS_ONLY = re.compile(r"\s*(?:查|看)(?:一下)?(?:任务|作业)?(?:的)?(?:状态|进度)\s*[?？]?\s*|"
                         r"\s*(?:check|show)(?:\s+the)?(?:\s+job)?\s+(?:status|progress)\s*[?？.]?\s*", re.I)


def early_in_scope(root, question, context, genes=(), cell_types=(), job=False, ongoing=False):
    """Is the question about ZMAP, single-cell data or the selected file? Only topic evidence counts:
    a data or tool word, a gene symbol, a ZMAP cell type, or a column/label of the selected file. Greetings and
    "what can you do" pass when that is all the message says. ``job`` (a C4 job in this dialog) lets
    「结果呢」 through; ``ongoing`` (this dialog already talked about data) lets follow-ups like 「那归一化后的呢」
    through, which a fresh dialog would refuse (「那奥巴马呢」)."""
    text = question.strip()
    if len(text) <= 4 or re.fullmatch(r"[\d\s,，.、]+", text):
        return True                       # 「1」「是」「cdx4」: answers and bare names are for the later layers
    if GREETING_ONLY.fullmatch(text) or HELP.search(text):
        return True
    if DATA_WORDS.search(text) or TOOL_WORDS.search(text) or card_words().search(text):
        return True
    if STATUS_ONLY.fullmatch(text):
        return True                       # the tool's own job status; it asks for the job id if there is none
    if ongoing and FOLLOW_UP.search(text):
        return True                       # 「那归一化后的呢」「它的表达高吗」「看所有阶段」 inside a data conversation
    if job and re.search(r"状态|结果|进度|跑完|(?<![a-z])(?:status|result|results|progress|done|finished)(?![a-z])", text, re.I):
        return True
    gene_hits = _gene_tokens(text, genes)
    if any(g.casefold() not in EVERYDAY_GENE_WORDS for g in gene_hits):
        return True
    if any(t not in EVERYDAY_TISSUES for t in _named_types(text, cell_types)):
        return True
    return bool(_mentions_file(root, question, context))


# ───────────────────────────── short replies mid-conversation ─────────────────────────────

ANSWER_LIKE = re.compile(
    r"\s*(?:选|要|用)?\s*(?:[\d\s,，、;；/+和与及&]+|是|对|不是|好|行|可以|不要|要|第[一二三四五六七八九十\d]+(?:个|项|种|行|列)?|"
    r"上面那个|前面那个|最后一个|这个|那个|yes|no|ok(?:ay)?|sure|that\s+one|this\s+one|"
    r"the\s+(?:first|second|third|fourth|last)(?:\s+one)?)[.。!！?？]?\s*", re.I)


def unclear_in_context(question, recent):
    """A clarification instead of a refusal, when the dialog has been about data and the message is a short reply
    («7», «是», «第二个») that means nothing on its own. Long off-topic questions are still refused."""
    text = question.strip()
    if not recent or not (ANSWER_LIKE.fullmatch(text) or len(text) <= 4):
        return None
    last = recent[-1]
    asked = last.get("question", "")
    return {"message": T("「{0}」单独看我不确定指的是什么。上一个问题是「{1}」——如果是接着它，请说完整一点，"
                         "比如要选的选项、基因名、列名或要做的事；如果刚才的选项菜单已经关掉，可以重新问一次。", text, asked[:60]),
            "routing": {"method": "scope", "op": "unclear_in_context"}, "local_metadata": True}
