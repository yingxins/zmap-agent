"""What published papers say, next to what ZMAP shows (「cdx4 在尾芽的表达，文献怎么说」).

Only free literature databases, no key and no paid web search:

* Europe PMC (REST, no key): abstracts of PubMed, PMC and preprints (bioRxiv …) in one index — the main source;
* PubMed E-utilities (no key): the fallback when Europe PMC does not answer.

What leaves this computer is the search query only (gene, tissue and condition words), never the user's data. The
query is shown and confirmed before it is sent. Answers are cached in cache/literature/ for 30 days.

The steps, and which of them use a model:

1. ``parse``      – the request from the message, no model: genes (the ZMAP gene list), ZMAP cell types and tissues
                     (zmap_markers, Chinese names included), conditions (RA, mutant, morpholino …), years, preprints.
2. ``search``     – Europe PMC, else PubMed; cached.
3. ``evidence``   – abstract sentences that name the gene (and the tissue / condition), ranked by rule, at most two
                     per paper. Nothing is paraphrased here: these are the papers' own sentences.
4. ``summarize``  – the local model writes a few lines from those sentences only; each line must cite the sentences
                     it uses, and a line whose numbers or genes are not in what it cites is dropped.
5. ``compare``    – ZMAP's mean expression by cell type (the ZMAP portal) against the cell types and tissues the
                     abstracts name: agree / named only in papers / high in ZMAP but not named in these abstracts.
"""

import copy
import hashlib
import html
import json
import re
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from functools import lru_cache
from pathlib import Path
from xml.etree import ElementTree

from zmap_i18n import T, current as language

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache" / "literature"
TTL = 30 * 86400
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
AGENT = "zmap-agent/1.0 (https://github.com/yingxins/zmap-agent)"
TIMEOUT = 20
MIN_INTERVAL = 0.4          # seconds between two calls to the same host (both ask for ≤3 requests a second)
DEFAULT_SIZE = 100          # the most relevant papers read and listed; the page shows the first 20
MAX_SIZE = 500
LIST_FIRST = 20
MAX_EVIDENCE = 8
PER_PAPER = 3
FETCH = None                # tests: FETCH(url) -> bytes instead of the network


class LiteratureError(Exception):
    def __init__(self, message, code=None):
        super().__init__(message)
        self.code = code


WANTS = re.compile(
    r"文献|论文|(?:之前|以前|已有|已经有|别人|其他人|前人)的?(?:研究|工作|报道|文章)|已发表|发表过|有没有(?:人)?(?:报道|研究)过|报道过|"
    r"pubmed|europe\s*pmc|"
    r"研究进展|研究现状|相关(?:的)?研究|前人|"
    r"(?<![a-z])(?:papers?|literature|publications?|published|previous(?:ly)?\s+(?:stud(?:y|ies)|work|reports?|reported)|"
    r"(?:previous|prior|past|earlier|existing|recent|published)\s+(?:research(?:es)?|stud(?:y|ies)|work|findings|reports?)|"
    r"(?:has|have|did)\s+(?:anyone|anybody|someone|people|others|any\s+(?:study|paper|lab))\s+(?:ever\s+)?(?:reported|shown|found|described|studied|published|looked\s+at)|"
    r"what\s+is\s+(?:already\s+)?known\s+(?:about|on)|what\s+do\s+(?:we|people|others)\s+know\s+about|"
    r"research(?:es)?\s+(?:on|about|into|of)|related\s+(?:references?|research|stud(?:y|ies)|work)|"
    r"prior\s+(?:stud(?:y|ies)|work)|been\s+reported|reported\s+(?:in|before)|citations?|articles?\s+(?:on|about))(?![a-z])",
    re.I)
PAPER_NUMBER = re.compile(r"第\s*([1-9]\d?|[一二三四五六七八九十])\s*篇|(?<![a-z])(?:paper|article|reference|ref)\s*#?\s*([1-9]\d?)(?![0-9])|"
                          r"^\s*#\s*([1-9]\d?)\s*$|(?<![a-z])(?:the\s+)?(first|second|third|fourth|fifth)\s+(?:paper|article|one)",
                          re.I)
CHINESE_DIGITS = {"一": 1, "二": 2, "三": 3, "四": 4, "五": 5, "六": 6, "七": 7, "八": 8, "九": 9, "十": 10}
ORDINALS = {"first": 1, "second": 2, "third": 3, "fourth": 4, "fifth": 5}

ORGANISM = '(zebrafish OR "danio rerio")'
ZEBRAFISH = re.compile(r"斑马鱼|zebrafish|danio", re.I)

# Conditions and methods → (label, Europe PMC term, sentence pattern for ranking)
CONDITIONS = (
    (r"视黄酸|(?-i:(?<![A-Za-z])RA(?![A-Za-z]))|retinoic\s+acid", "RA", '"retinoic acid"',
     r"retinoic acid|(?-i:(?<![A-Za-z])RA(?![A-Za-z]))"),
    (r"突变体|突变|mutant|mutation", "mutant", "mutant*", r"mutant|mutation"),
    (r"敲低|吗啉|morpholino|knock\s*-?\s*down|morphant", "knockdown", "(morpholino OR knockdown OR morphant)",
     r"morpholino|knock-?down|morphant"),
    (r"敲除|crispr|knock\s*-?\s*out", "knockout", "(CRISPR OR knockout)", r"crispr|knock-?out"),
    (r"再生|regenerat", "regeneration", "regenerat*", r"regenerat"),
    (r"过表达|overexpress", "overexpression", "overexpress*", r"overexpress"),
    (r"(?<![a-z])wnt", "Wnt", "Wnt", r"(?<![a-z])wnt"),
    (r"(?<![a-z])fgf", "Fgf", "Fgf", r"(?<![a-z])fgf"),
    (r"(?<![a-z])bmp", "Bmp", "Bmp", r"(?<![a-z])bmp"),
    (r"(?<![a-z])notch", "Notch", "Notch", r"(?<![a-z])notch"),
    (r"(?<![a-z])shh(?![a-z])|hedgehog", "Hedgehog", "(Hedgehog OR Shh)", r"hedgehog|(?<![a-z])shh(?![a-z])"),
    (r"单细胞|single[\s-]*cell|scrna", "single-cell", '("single-cell" OR "single cell" OR scRNA-seq)', r"single[ -]cell|scrna"),
    (r"原位杂交|in\s+situ|(?<![a-z])wish(?![a-z])", "in situ", '"in situ"', r"in situ"),
    (r"谱系|lineage|fate\s+map", "lineage", "(lineage OR \"fate map*\")", r"lineage|fate map"),
)
# Methods whose use is checked in each paper, not taken from a mention: the title or abstract says the paper used it,
# or its Methods or the last paragraph of its Introduction (where the aims are set out) do. "single-cell suspension"
# (a FACS step) or "previous single-cell studies" is not using single-cell sequencing.
METHOD_USED = {
    "single-cell": r"single[- ]cell (?:RNA|transcriptom\w*|sequenc\w*|ATAC|multi-?om\w*|profil\w*|atlas|resolution|analys\w*)|"
                   r"(?<![A-Za-z])s[cn](?:RNA|ATAC)-?seq|single[- ]nucle\w* (?:RNA|sequenc\w*)|10x Genomics|Chromium|"
                   r"Drop-?seq|inDrops?(?![a-z])|Smart-?seq|sci-RNA-seq|SPLiT-seq|CEL-seq|Seq-Well",
    "in situ": r"in situ hybridi[sz]ation|(?<![A-Za-z])(?:WISH|HCR|FISH)(?![A-Za-z])|RNAscope",
    "lineage": r"lineage (?:trac\w*|analys\w*|label\w*)|fate[- ]map\w*|photoconver\w*|clonal analys\w*",
    "knockdown": r"morpholino|(?<![A-Za-z])MOs?(?![A-Za-z])|knock-?down",
    "knockout": r"CRISPR|Cas9|TALEN|knock-?out",
    "overexpression": r"overexpress\w*|mRNA (?:was |were )?inject\w*",
}
VERIFY_PAPERS = 100          # at most this many papers checked against their full text
def where_used(where):
    return {"abstract": T("摘要里"), "methods": T("方法部分"), "intro": T("引言最后一段")}[where]


STAGES = (   # ranking only: an AND on a stage would drop most papers, which rarely name it in the abstract
    (r"卵裂|cleavage", "cleavage"), (r"囊胚|blastula", "blastula"), (r"原肠|gastrul", "gastrula"),
    (r"体节期|somitogenesis|segmentation", "somitogenesis"), (r"咽囊期|pharyngula", "pharyngula"),
    (r"孵化|hatching", "hatching"), (r"幼鱼|幼体|仔鱼|larva", "larva"), (r"成鱼|adult", "adult"),
)
EXPRESSION = re.compile(r"express|transcript|in situ|detected|restricted|marker|enriched|localized|domain|"
                        r"up-?regulat|down-?regulat|reporter|labell?ed", re.I)
SYNONYMS = {     # ZMAP names → what papers write
    "neurons": ("neuron*",),
    "tailbud": ('"tail bud"', "tailbud"), "presomitic_meso": ('"presomitic mesoderm"', "PSM"),
    "somites": ("somite*",), "notochord": ("notochord",), "neural_crest": ('"neural crest"',),
    "neural_crest_progenitor": ('"neural crest"',), "forerunner_cells": ('"forerunner cells"', '"Kupffer\'s vesicle"'),
    "adaxial": ('"adaxial cells"',), "hatching_gland": ('"hatching gland"',), "lateral_plate": ('"lateral plate mesoderm"',),
    "lateral_plate_progenitor": ('"lateral plate mesoderm"',), "intermediate_meso": ('"intermediate mesoderm"', "pronephr*"),
    "axial_meso": ('"axial mesoderm"', "notochord", '"prechordal plate"'), "spinal_cord": ('"spinal cord"',),
    "hematopoietic": ("hematopoie*", "haematopoie*", "blood"), "endothelial": ("endotheli*", "vascul*"),
    "heart": ("heart", "cardiac", "myocardi*"), "eye": ("eye", "retina*"), "muscle": ("muscle", "myotome"),
    "epidermis": ("epidermis", "epidermal"), "placodes": ("placode*",), "fin_bud": ('"fin bud"', '"pectoral fin"'),
}
STOPWORDS = {"what", "does", "the", "about", "say", "says", "paper", "papers", "literature", "published", "previous",
             "studies", "study", "work", "reported", "report", "reports", "and", "for", "with", "from", "that", "this",
             "have", "has", "been", "any", "there", "are", "was", "were", "how", "zmap", "gene", "genes", "expression",
             "expressed", "show", "find", "search", "look", "pubmed", "articles", "article", "publication", "publications",
             "prior", "since", "after", "before", "only", "years", "year", "last", "past", "preprints", "preprint",
             "into", "which", "where", "when", "who", "why", "can", "you", "tell", "me", "please", "of", "in", "on",
             "is", "it", "its", "do", "did", "they", "say", "said", "citations", "citation", "zebrafish", "danio",
             "rerio", "compare", "compared", "agree", "with", "versus", "europe", "pmc", "cell", "cells", "type", "types",
             "related", "reference", "references", "research", "researches", "recent", "recently", "latest", "new",
             "want", "know", "like", "would", "could", "existing", "earlier", "findings", "current", "any", "some"}


# ───────────────────────────── 1. the request ─────────────────────────────

def _sep():
    return "、" if language() == "zh" else ", "


def wants_literature(text):
    return bool(WANTS.search(text))


def paper_ref(text, found):
    """The paper the message names in the last search: 「PMID 41438093」「PMC123」「10.1101/…」, else its number
    (「第 3 篇」「paper 2」); None if neither."""
    papers = (found or {}).get("papers") or []
    for pattern, field in ((r"(?<![0-9])(?:pmid[:\s#]*)?(\d{6,9})(?![0-9])", "pmid"), (r"(PMC\d+)", "pmcid"),
                           (r"(10\.\d{4,9}/\S+)", "doi")):
        for match in re.finditer(pattern, text, re.I):
            value = match.group(1).rstrip(".,;)?").casefold()
            for n, paper in enumerate(papers, 1):
                if str(paper.get(field) or "").casefold() == value or (field == "pmid" and str(paper.get("id")) == value):
                    return n
    return paper_number(text)


def paper_number(text):
    match = PAPER_NUMBER.search(text)
    if not match:
        return None
    value = next(group for group in match.groups() if group)
    if value.casefold() in ORDINALS:
        return ORDINALS[value.casefold()]
    return CHINESE_DIGITS.get(value) or int(value)


def _genes(text, genes):
    """Gene symbols named in the text (genes: lower-case token → symbol, as zmap_dialog.load_indexes gives)."""
    from zmap_dialog import SKIP_WORDS

    text = re.sub(r"\b([A-Za-z]{2,7})\s+(\d+)\s*([A-Za-z]?)\b", r"\1\2\3", text)
    found = []
    for token in re.findall(r"[A-Za-z][A-Za-z0-9_.:-]*", text):
        key = token.casefold().rstrip(".:")
        symbol = (genes or {}).get(key)
        if symbol and key not in SKIP_WORDS and key not in STOPWORDS and len(key) >= 2 and symbol not in found \
                and not re.fullmatch(r"RA|ra", token):
            found.append(symbol)
    return found


def _types(text):
    try:
        from zmap_markers import find_types

        return [list(owner) for owner in find_types(text)]
    except Exception:  # noqa: BLE001 — without the marker tables there are no cell-type words
        return []


def _conditions(text):
    return [label for pattern, label, _, _ in CONDITIONS if re.search(pattern, text, re.I)]


def _years(text, now=None):
    year = now or time.localtime().tm_year
    since = until = None
    match = re.search(r"((?:19|20)\d{2})\s*年?\s*(?:以后|之后|以来|后|起|至今)|(?<![a-z])(?:since|after|from)\s+((?:19|20)\d{2})", text, re.I)
    if match:
        since = int(match[1] or match[2]) + (1 if re.search(r"after", match[0], re.I) else 0)
    match = re.search(r"最近\s*(\d{1,2}|[一二三四五六七八九十])\s*年|(?<![a-z])(?:last|past)\s+(\d{1,2})\s+years?", text, re.I)
    if match:
        count = CHINESE_DIGITS.get(match[1]) if match[1] in CHINESE_DIGITS else int(match[1] or match[2])
        since = year - count + 1
    match = re.search(r"((?:19|20)\d{2})\s*年?\s*(?:以前|之前)|(?<![a-z])(?:before|until)\s+((?:19|20)\d{2})", text, re.I)
    if match:
        until = int(match[1] or match[2]) - (1 if re.search(r"before|以前|之前", match[0], re.I) else 0)
    return since, until


def _preprints(text):
    if re.search(r"不要预印本|不含预印本|去掉预印本|只要?正式发表|同行评审|no\s+preprints?|without\s+preprints?|"
                 r"peer[\s-]*reviewed(?:\s+only)?|exclude\s+preprints?", text, re.I):
        return False
    if re.search(r"(?:包括|加上|要|含)预印本|(?:include|with)\s+preprints?", text, re.I):
        return True
    return None


def _size(text):
    match = re.search(r"(\d{1,3})\s*篇|(?<![a-z])(?:top|first)\s+(\d{1,3})(?![0-9])|(\d{1,3})\s+(?:papers|articles|results)", text, re.I)
    if not match:
        return None
    return max(5, min(MAX_SIZE, int(next(g for g in match.groups() if g))))


def _phrases(text):
    found = []
    for groups in re.findall(r"[\"“]([^\"”]{2,60})[\"”]|「([^」]{2,60})」", text):
        phrase = (groups[0] or groups[1]).strip()
        if phrase and phrase.isascii():
            found.append(phrase)
    return found


def _free_words(text, genes, types):
    """English words that are none of the above (「Harmony 的原始文献」 → Harmony); stop words dropped."""
    named = {g.casefold() for g in genes} | {n.replace("_", " ").casefold() for _, n in types}
    words = []
    for word in re.findall(r"[A-Za-z][A-Za-z0-9-]{2,}", re.sub(r"[\"“][^\"”]*[\"”]", " ", text)):
        lower = word.casefold()
        if lower in STOPWORDS or lower in named or any(lower in n.split() for n in named):
            continue
        if any(re.search(pattern, word, re.I) for pattern, *_ in CONDITIONS) or re.fullmatch(r"\d+hpf", lower):
            continue
        if lower not in (w.casefold() for w in words):
            words.append(word)
    return words[:4]


def from_recent(recent, genes):
    """「文献怎么说」 right after another answer: the gene or cell type that answer was about (its question), with the
    genes its reply recommends when the question named only a cell type (「研究 notochord 该关注哪些基因」)."""
    for turn in reversed(recent or []):
        question = str(turn.get("question") or "")
        if wants_literature(question):
            continue
        found_genes, types = _genes(question, genes), _types(question)
        if not (found_genes or types):
            continue
        if not found_genes:
            reply = str(turn.get("reply") or "")
            advised = re.split(r"建议|(?<![a-z])recommend", reply, maxsplit=1, flags=re.I)
            reply = advised[1] if len(advised) > 1 else reply      # the genes it recommends, else those it lists
            found_genes = [g for g in _genes(reply, genes) if not g.startswith("zmp")][:5]
            return found_genes, types[:2], "any"
        return found_genes[:3], types[:2], "all"
    return [], [], "all"


def parse(text, genes, fallback_gene=None):
    """The request in this message. ``fallback_gene``: the gene of the last answer (「文献里怎么说」 after cdx4)."""
    found_genes = _genes(text, genes)
    types = _types(text)
    if not found_genes and fallback_gene and not (types and _conditions(text)):
        found_genes = [fallback_gene]       # 「文献怎么说」 after cdx4; not 「single-cell studies of zebrafish neurons」
    since, until = _years(text)
    request = {"genes": found_genes[:3], "types": types[:4], "conditions": _conditions(text),
               "stages": [label for pattern, label in STAGES if re.search(pattern, text, re.I)],
               "phrases": _phrases(text), "words": [], "since": since, "until": until,
               "preprints": _preprints(text) is not False, "size": _size(text) or DEFAULT_SIZE,
               "zebrafish": True}
    if not (request["genes"] or request["types"] or request["phrases"] or request["conditions"]):
        request["words"] = _free_words(text, found_genes, types)
        request["zebrafish"] = bool(ZEBRAFISH.search(text))
    return request


def empty(request):
    return not any(request.get(key) for key in ("genes", "types", "phrases", "conditions", "words"))


ONLY = re.compile(r"只(?:搜|看|要|查|找|保留|用)(?:一下)?|仅(?:搜|看|查)|(?<![a-z])only(?:\s+(?:search|look\s+for|keep|use))?\s+", re.I)
AMONG = re.compile(r"哪(?:几|两|三|些|一)?篇|哪些(?:论文|文章|文献|研究)|这些(?:论文|文章|文献)(?:里|中)|(?:之前|刚才|上面)(?:搜|找)?(?:到)?的(?:论文|文章|文献)|"
                   r"(?<![a-z])(?:which\s+(?:(?:two|three|four|five|\d+|of\s+the(?:se)?)\s+)?(?:papers?|articles?|studies|ones?)|among\s+(?:these|those|them|the\s+(?:papers|results))|"
                   r"in\s+(?:these|those|the\s+previous)\s+(?:papers|results|articles))(?![a-z])", re.I)
ADD = re.compile(r"^\s*(?:再)?(?:加上|加入|加|添加|还要|也要|也看|再看)\s*|^\s*(?:also|add|plus|include)\s+", re.I)
DROP = re.compile(r"^\s*(?:去掉|删掉|不要|不看|拿掉|去除)\s*|^\s*(?:remove|drop|without|exclude|no)\s+", re.I)


def update(request, text, genes):
    """A change to a request before it is sent (「加上 RA」「只看 2015 年以后」「去掉尾芽」「不要预印本」「50 篇」);
    True if something changed."""
    before = json.dumps(request, sort_keys=True)
    since, until = _years(text)
    if since:
        request["since"] = since
    if until:
        request["until"] = until
    if re.search(r"不限(?:年份|时间)|所有年份|any\s+year|all\s+years", text, re.I):
        request["since"] = request["until"] = None
    preprints = _preprints(text)
    if preprints is not None:
        request["preprints"] = preprints
    size = _size(text)
    if size:
        request["size"] = size
    if re.search(r"(?:去掉|不要|删掉|不限)(?:这个|那个)?基因|任何基因|基因\s*(?:改成|换成|不限|任意)|"
                 r"(?<![a-z])(?:any\s+genes?|no\s+(?:specific\s+)?genes?|(?:remove|drop|without)\s+(?:the\s+)?genes?|"
                 r"genes?\s+(?:changed?\s+to\s+|to\s+|=\s*)?(?:any|none|all))(?![a-z])", text, re.I):
        if len(request["genes"]) > 1 and re.search(r"任一|任意一个|any\s+of|either", text, re.I):
            request["gene_mode"] = "any"     # 「cdx4 或 cdx1 任一」
        else:
            request["genes"] = []            # 「Gene changed to any」: no gene in the query
            request["gene_mode"] = None
        return json.dumps(request, sort_keys=True) != before
    only = ONLY.search(text)
    if only:                                  # 「组织类型只搜 forerunner cells」「only cdx4」: replace what it names
        body = text[only.end():]
        changed = False
        for key, found in (("genes", _genes(body, genes)), ("types", _types(body)), ("conditions", _conditions(body))):
            if found:
                request[key] = found[:3] if key == "genes" else found
                changed = True
        if changed:
            request["gene_mode"] = "all"
            return json.dumps(request, sort_keys=True) != before
    named_genes = _genes(text, genes)
    if named_genes and not ADD.search(text) and not DROP.search(text):
        # 「cdx4 在 forerunner cell 上的表达」 while a search waits: a new request, keeping years, preprints and size
        fresh = parse(text, genes)
        for key in ("genes", "types", "conditions", "stages", "phrases", "words"):
            request[key] = fresh[key]
        request["gene_mode"] = "all"
        return json.dumps(request, sort_keys=True) != before
    drop = DROP.search(text) and not re.search(r"预印本|preprint", text, re.I)
    body = DROP.sub("", ADD.sub("", text)) if (drop or ADD.search(text)) else text
    if drop:
        lowered = body.casefold()
        request["genes"] = [g for g in request["genes"] if g.casefold() not in lowered]
        removed = {tuple(t) for t in _types(body)}
        request["types"] = [t for t in request["types"] if tuple(t) not in removed
                            and t[1].replace("_", " ").casefold() not in lowered]
        removed_conditions = set(_conditions(body))
        request["conditions"] = [c for c in request["conditions"] if c not in removed_conditions and c.casefold() not in lowered]
        request["phrases"] = [p for p in request["phrases"] if p.casefold() not in lowered]
        request["words"] = [w for w in request["words"] if w.casefold() not in lowered]
        request["stages"] = [s for s in request["stages"] if s not in {label for pattern, label in STAGES if re.search(pattern, body, re.I)}]
    elif ADD.search(text) or since is None and until is None and preprints is None and size is None:
        for gene in _genes(body, genes):
            if gene not in request["genes"] and len(request["genes"]) < 3:
                request["genes"].append(gene)
        for owner in _types(body):
            if owner not in request["types"]:
                request["types"].append(owner)
        for condition in _conditions(body):
            if condition not in request["conditions"]:
                request["conditions"].append(condition)
        for label in (label for pattern, label in STAGES if re.search(pattern, body, re.I)):
            if label not in request["stages"]:
                request["stages"].append(label)
        for phrase in _phrases(body):
            if phrase not in request["phrases"]:
                request["phrases"].append(phrase)
        if ADD.search(text) and not (_genes(body, genes) or _types(body) or _conditions(body) or _phrases(body)):
            word = body.strip(" 。.!！,，")
            if re.fullmatch(r"[A-Za-z][A-Za-z0-9 \-]{1,40}", word):
                request["phrases"].append(word)
    return json.dumps(request, sort_keys=True) != before


# ───────────────────────────── 2. the query and the search ─────────────────────────────

def type_terms(name):
    if name in SYNONYMS:
        return SYNONYMS[name]
    words = name.replace("_meso", "_mesoderm").replace("_progenitor", "").replace("_", " ").strip()
    return (f'"{words}"' if " " in words else words,)


def _quote(term):
    return f'"{term}"' if re.search(r"[\s:()]", term) else term


def query(request, source="europepmc"):
    """The search string for Europe PMC (or PubMed)."""
    pubmed = source == "pubmed"
    parts = []
    genes = [f"{gene}[tiab]" if pubmed else _quote(gene) for gene in request["genes"]]
    if request.get("gene_mode") == "any" and len(genes) > 1:
        parts.append("(" + " OR ".join(genes) + ")")
    else:
        parts += genes
    if request["types"]:
        terms = []
        for _, name in request["types"]:
            for term in type_terms(name):
                term = term + "[tiab]" if pubmed else term
                if term not in terms:
                    terms.append(term)
        parts.append(terms[0] if len(terms) == 1 else "(" + " OR ".join(terms) + ")")
    # other topic words (conditions, phrases) must be in the title or abstract: Europe PMC otherwise matches the whole
    # open-access text, where a word said once in passing does not make the paper about it
    # A method (METHOD_USED) is searched in the full text too: each paper is then checked for using it (verify_methods)
    for label in request["conditions"]:
        if label in METHOD_USED:
            term = next(term for _, name, term, _ in CONDITIONS if name == label)
            parts.append(term)
    topics = [next(term for _, name, term, _ in CONDITIONS if name == label) for label in request["conditions"]
              if label not in METHOD_USED]
    topics += [f'"{p}"' for p in request["phrases"]]
    topics += [_quote(w) for w in request.get("words") or []]
    for term in topics:
        if pubmed:
            parts.append(term if term.startswith("(") else f"{term}[tiab]")
        else:
            parts.append(f"(TITLE:{term} OR ABSTRACT:{term})")
    if request.get("zebrafish", True):
        parts.append('(zebrafish[tiab] OR "danio rerio"[tiab])' if pubmed else ORGANISM)
    text = " AND ".join(parts)
    since, until = request.get("since"), request.get("until")
    if since or until:
        low, high = since or 1800, until or 3000
        text += f' AND ("{low}"[dp] : "{high}"[dp])' if pubmed else f" AND PUB_YEAR:[{low} TO {high}]"
    if not request.get("preprints", True):
        text += " NOT preprint[pt]" if pubmed else " NOT SRC:PPR"
    return text


_LAST = {}
_LOCK = threading.Lock()


def _get(url):
    if FETCH is not None:
        return FETCH(url)
    host = urllib.parse.urlsplit(url).netloc
    with _LOCK:
        wait = _LAST.get(host, 0) + MIN_INTERVAL - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _LAST[host] = time.monotonic()
    request = urllib.request.Request(url, headers={"User-Agent": AGENT, "Accept": "application/json, text/xml"})
    for attempt in range(2):
        try:
            with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
                return response.read()
        except urllib.error.HTTPError as exc:
            if exc.code in (429, 500, 502, 503, 504) and attempt == 0:
                time.sleep(1.5)
                continue
            raise LiteratureError(T("文献库返回了错误（HTTP {0}）。", exc.code), exc.code) from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt == 0:
                time.sleep(1.0)
                continue
            raise LiteratureError(T("连不上文献库（{0}）。请检查这台电脑能否上网。", getattr(exc, "reason", exc))) from exc
    raise LiteratureError(T("连不上文献库。"))


def _cached(key, compute):
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / (hashlib.sha256(key.encode()).hexdigest()[:24] + ".json")
    try:
        if time.time() - path.stat().st_mtime < TTL:
            return json.loads(path.read_text(encoding="utf-8")), True
    except (OSError, ValueError):
        pass
    value = compute()
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)
    return value, False


def clean_text(value):
    text = html.unescape(re.sub(r"<[^>]+>", "", str(value or "")))
    return re.sub(r"\s+", " ", text).strip()


def paper_url(paper):
    if paper.get("pmid"):
        return f"https://pubmed.ncbi.nlm.nih.gov/{paper['pmid']}/"
    if paper.get("doi"):
        return "https://doi.org/" + paper["doi"]
    return f"https://europepmc.org/article/{paper.get('source', 'PPR')}/{paper.get('id', '')}"


def link_of(paper):
    """「[PMID 123](https://pubmed…)」: the page draws it as a link (index.html formatMessage)."""
    return f"[{ref_of(paper)}]({paper['url']})"


def ref_of(paper):
    if paper.get("pmid"):
        return f"PMID {paper['pmid']}"
    if paper.get("preprint"):
        return T("预印本 {0}", paper.get("id", ""))
    return f"DOI {paper['doi']}" if paper.get("doi") else str(paper.get("id", ""))


def _europepmc(request):
    params = {"query": query(request), "format": "json", "resultType": "core", "pageSize": request["size"]}
    # (no sort parameter: relevance is the default, and "RELEVANCE" is not a sort field)
    data = json.loads(_get(EPMC + "?" + urllib.parse.urlencode(params)))
    papers = []
    for item in (data.get("resultList") or {}).get("result") or []:
        journal = ((item.get("journalInfo") or {}).get("journal") or {}).get("title") or item.get("journalTitle") \
            or ((item.get("bookOrReportDetails") or {}).get("publisher")) or ""
        source = item.get("source") or ""
        paper = {"id": str(item.get("id") or ""), "source": source, "pmid": str(item.get("pmid") or ""),
                 "pmcid": str(item.get("pmcid") or ""), "doi": str(item.get("doi") or ""),
                 "title": clean_text(item.get("title")), "authors": clean_text(item.get("authorString")),
                 "journal": clean_text(journal), "year": str(item.get("pubYear") or ""),
                 "abstract": clean_text(item.get("abstractText")), "open_access": item.get("isOpenAccess") == "Y",
                 "preprint": source == "PPR"}
        paper["url"] = paper_url(paper)
        papers.append(paper)
    return {"source": "Europe PMC", "query": params["query"], "hits": int(data.get("hitCount") or 0), "papers": papers}


def _pubmed(request):
    term = query(request, "pubmed")
    found = json.loads(_get(ESEARCH + "?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "retmode": "json", "retmax": request["size"], "sort": "relevance",
         "tool": "zmap-agent"})))
    ids = (found.get("esearchresult") or {}).get("idlist") or []
    hits = int((found.get("esearchresult") or {}).get("count") or 0)
    papers = []
    if ids:
        articles = []
        for start in range(0, len(ids), 200):               # efetch takes the ids in the URL: 200 at a time
            root = ElementTree.fromstring(_get(EFETCH + "?" + urllib.parse.urlencode(
                {"db": "pubmed", "id": ",".join(ids[start:start + 200]), "retmode": "xml", "tool": "zmap-agent"})))
            articles += list(root.iter("PubmedArticle"))
        for article in articles:
            pmid = article.findtext(".//PMID") or ""
            abstract = " ".join("".join(node.itertext()) for node in article.iter("AbstractText"))
            authors = [f"{a.findtext('LastName') or ''} {a.findtext('Initials') or ''}".strip()
                       for a in article.iter("Author") if a.findtext("LastName")]
            doi = next((node.text or "" for node in article.iter("ArticleId") if node.get("IdType") == "doi"), "")
            year = article.findtext(".//JournalIssue/PubDate/Year") or \
                (article.findtext(".//JournalIssue/PubDate/MedlineDate") or "")[:4]
            paper = {"id": pmid, "source": "MED", "pmid": pmid, "pmcid": "", "doi": doi,
                     "title": clean_text("".join(article.find(".//ArticleTitle").itertext()) if article.find(".//ArticleTitle") is not None else ""),
                     "authors": ", ".join(authors[:3]) + (" et al." if len(authors) > 3 else ""),
                     "journal": clean_text(article.findtext(".//Journal/ISOAbbreviation") or article.findtext(".//Journal/Title")),
                     "year": year, "abstract": clean_text(abstract), "open_access": False, "preprint": False}
            paper["url"] = paper_url(paper)
            papers.append(paper)
        order = {pmid: i for i, pmid in enumerate(ids)}
        papers.sort(key=lambda p: order.get(p["pmid"], len(order)))
    return {"source": "PubMed", "query": term, "hits": hits, "papers": papers}


def search(request):
    """{"source", "query", "hits", "papers", "cached", "note"}: Europe PMC, else PubMed."""
    errors = []
    for name, run in (("europepmc", _europepmc), ("pubmed", _pubmed)):
        key = json.dumps([name, query(request, name), request["size"]])
        try:
            found, cached = _cached(key, lambda run=run: run(request))
        except (LiteratureError, ValueError, ElementTree.ParseError) as exc:
            errors.append(f"{'Europe PMC' if name == 'europepmc' else 'PubMed'}: {exc}")
            continue
        found = dict(found, cached=cached, note="; ".join(errors))
        return found
    raise LiteratureError("；".join(errors) if errors else T("文献库没有回应。"))


# ───────────────────────────── 3. evidence ─────────────────────────────

ABBREVIATIONS = re.compile(r"\b(?:et al|e\.g|i\.e|approx|Fig|Figs|vs|ca|cf|Ref|Refs|resp|no|Dr|St)\.", re.I)


def sentences(text):
    protected = ABBREVIATIONS.sub(lambda m: m[0].replace(".", "§"), text)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(\[])", protected)
    return [p.replace("§", ".").strip() for p in parts if len(p.strip()) > 20]


def _gene_pattern(gene):
    return re.compile(rf"(?<![A-Za-z0-9]){re.escape(gene)}(?![A-Za-z0-9])", re.I)


def _type_pattern(name):
    words = [t.strip('"') for t in type_terms(name)] + [name.replace("_", " ")]
    alternatives = [re.escape(w.rstrip("*")) + (r"\w*" if w.endswith("*") else "") for w in words]
    return re.compile(r"(?<![a-z])(?:" + "|".join(alternatives) + ")", re.I)


def sources_of(paper, text=None):
    """[(where, [sentences])]: the abstract, and with the paper's open-access full text its Results paragraphs and
    each figure legend (「Fig. 3」)."""
    found = [(T("摘要"), sentences(paper["abstract"]))]
    if text:
        found.append(("Results", [s for paragraph in text.get("results") or [] for s in sentences(paragraph)]))
        for figure in text.get("figures") or []:
            found.append((figure.get("label") or "Fig.", sentences(figure.get("caption") or "")))
    return found


def evidence(papers, request, texts=None):
    """[{"n", "paper", "text", "where", "score"}]: the sentences that bear on the request, best first — from the
    abstracts and, for papers whose full text was read (``texts``: {paper index: fulltext()}), their Results and
    figure legends."""
    texts = texts or {}
    genes = [_gene_pattern(g) for g in request["genes"]]
    types = [_type_pattern(name) for _, name in request["types"]]
    conditions = [re.compile(pattern, re.I) for _, label, _, pattern in CONDITIONS if label in request["conditions"]]
    stages = [re.compile(pattern, re.I) for pattern, label in STAGES if label in request["stages"]]
    others = [re.compile(re.escape(p), re.I) for p in request["phrases"] + list(request.get("words") or [])]
    scored = []
    for index, paper in enumerate(papers):
        position = 0
        for where, found in sources_of(paper, texts.get(index)):
            for sentence in found:
                position += 1
                gene_hits = sum(bool(p.search(sentence)) for p in genes)
                if genes and not gene_hits:
                    continue
                score = 3.0 * gene_hits
                type_hits = sum(bool(p.search(sentence)) for p in types)
                if not genes and types and not type_hits:
                    continue
                score += 2.0 * type_hits + sum(bool(p.search(sentence)) for p in conditions) \
                    + 0.5 * sum(bool(p.search(sentence)) for p in stages) + sum(bool(p.search(sentence)) for p in others)
                if EXPRESSION.search(sentence):
                    score += 1.0
                if not genes and not types and not others and not conditions:
                    continue
                score -= 0.002 * index + 0.0005 * min(position, 400)     # the database's ranking breaks ties
                scored.append({"paper": index, "text": sentence, "where": where, "score": round(score, 3)})
    scored.sort(key=lambda e: -e["score"])
    chosen, per_paper, seen = [], {}, set()
    for item in scored:
        key = item["text"].casefold()
        if per_paper.get(item["paper"], 0) >= PER_PAPER or key in seen:
            continue
        seen.add(key)
        per_paper[item["paper"]] = per_paper.get(item["paper"], 0) + 1
        chosen.append(item)
        if len(chosen) >= MAX_EVIDENCE + (2 if texts else 0):
            break
    for n, item in enumerate(chosen, 1):
        item["n"] = n
    return chosen


# ───────────────────────────── 3b. open-access full text and figures ─────────────────────────────

FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{0}/fullTextXML"
NCBI_OAI = "https://www.ncbi.nlm.nih.gov/pmc/oai/oai.cgi?verb=GetRecord&metadataPrefix=pmc&identifier=oai:pubmedcentral.nih.gov:{0}"
FAILURES = []                # full texts that could not be read in this search (the reply says how many, and why)
FULLTEXT_PAPERS = 8          # the open-access papers, most relevant first, whose full text is read after a search
XLINK = "{http://www.w3.org/1999/xlink}href"
ALI = "{http://www.niso.org/schemas/ali/1.0/}license_ref"
FIGURE_HOSTS = ("europepmc.org", "www.ebi.ac.uk", "www.ncbi.nlm.nih.gov", "pmc.ncbi.nlm.nih.gov")
FIGURE_CACHE = CACHE / "figures"
FIGURE_MAX = 12_000_000
FETCH_IMAGE = None           # tests: FETCH_IMAGE(url) -> (bytes, content type)


def parse_jats(raw):
    """{"results": [paragraph], "figures": [{"id", "label", "caption", "href"}], "license": text} from JATS XML
    (namespaces stripped, so NCBI's OAI copy reads the same as Europe PMC's)."""
    try:
        root = ElementTree.fromstring(raw)
    except ElementTree.ParseError:
        # HTML entities (&nbsp; &ndash; …) that XML does not define, and a DOCTYPE that would declare them
        text = raw.decode("utf-8", "replace") if isinstance(raw, bytes) else str(raw)
        text = re.sub(r"<!DOCTYPE[^>\[]*(?:\[[^\]]*\])?\s*>", "", text, count=1)
        text = re.sub(r"&(?!(?:amp|lt|gt|quot|apos|#\d+|#x[0-9a-fA-F]+);)([A-Za-z][A-Za-z0-9]*);",
                      lambda m: html.escape(html.unescape(m.group(0)), quote=False) if html.unescape(m.group(0)) != m.group(0) else "",
                      text)
        root = ElementTree.fromstring(text.encode("utf-8"))
    for node in root.iter():
        if isinstance(node.tag, str) and node.tag.startswith("{") and not node.tag.startswith("{http://www.w3.org/1999/xlink"):
            node.tag = node.tag.split("}", 1)[1]
    articles = list(root.iter("article"))
    if articles and root.tag != "article":
        root = articles[0]                          # the article inside an OAI-PMH envelope

    def text(node):
        return clean_text(" ".join(node.itertext())) if node is not None else ""

    in_floats = {id(p) for holder in list(root.iter("fig")) + list(root.iter("table-wrap")) for p in holder.iter("p")}
    results, seen = [], set()
    for sec in root.iter("sec"):
        title = sec.findtext("title") or ""
        if re.search(r"result", title, re.I) or "result" in (sec.get("sec-type") or "").casefold():
            for paragraph in sec.iter("p"):
                if id(paragraph) in in_floats or id(paragraph) in seen:
                    continue
                seen.add(id(paragraph))
                value = text(paragraph)
                if len(value) > 30:
                    results.append(value[:4000])
    methods, seen = [], set()
    for sec in root.iter("sec"):
        title = sec.findtext("title") or ""
        if re.search(r"method|materials|experimental procedure", title, re.I) or \
                re.search(r"method|materials", sec.get("sec-type") or "", re.I):
            for paragraph in sec.iter("p"):
                if id(paragraph) not in in_floats and id(paragraph) not in seen:
                    seen.add(id(paragraph))
                    value = text(paragraph)
                    if len(value) > 30:
                        methods.append(value[:4000])
    intro = []
    body = root.find("body")
    for sec in root.iter("sec"):
        if re.search(r"introduction|background", sec.findtext("title") or "", re.I) or \
                "intro" in (sec.get("sec-type") or "").casefold():
            intro = [text(p) for p in sec.iter("p") if id(p) not in in_floats]
            break
    if not intro and body is not None:            # no titled Introduction: the paragraphs before the first section
        intro = [text(p) for p in body.findall("p")]
    intro = [p for p in intro if len(p) > 30]
    figures = []
    for fig in root.iter("fig"):
        graphic = fig.find(".//graphic")
        href = graphic.get(XLINK) if graphic is not None else None
        figures.append({"id": fig.get("id") or "", "label": clean_text(fig.findtext("label") or ""),
                        "caption": text(fig.find("caption"))[:4000],
                        "href": href if href and re.fullmatch(r"[\w.\-]+", href) else None})
    license_text = ""
    licence = root.find(".//permissions/license")
    if licence is not None:
        ref = licence.find(ALI)
        words = text(licence)
        license_text = words if 0 < len(words) <= 80 else (licence.get(XLINK) or (ref.text if ref is not None else "") or words[:200])
    return {"results": results[:400], "figures": figures[:40], "license": license_text.strip(),
            "methods": methods[:300], "intro_last": intro[-1][:4000] if intro else ""}


def fulltext(paper):
    """The open-access full text of a paper (parse_jats), cached; None when it has none or it cannot be read."""
    pmcid = paper.get("pmcid") or ""
    if not re.fullmatch(r"PMC\d+", pmcid) or not paper.get("open_access"):
        return None

    def fetch():
        missing = 0
        for url in (FULLTEXT.format(pmcid), NCBI_OAI.format(pmcid[3:])):    # Europe PMC, then NCBI PMC's OAI copy
            try:
                text = parse_jats(_get(url))
            except LiteratureError as exc:
                if exc.code in (404, 410):
                    missing += 1
                    continue
                raise
            if text["results"] or text["figures"] or text["methods"]:
                return text
            missing += 1
        return {"missing": True}                  # remembered: no full text for this one

    try:
        value, _ = _cached(json.dumps(["fulltext2", pmcid]), fetch)     # 2: with Methods and the Introduction
    except (LiteratureError, ElementTree.ParseError, ValueError) as exc:
        FAILURES.append(f"{pmcid}: {exc}")
        return None
    return None if value.get("missing") else value


def read_fulltexts(papers, limit=FULLTEXT_PAPERS, clear=True):
    """{paper index: fulltext} for the first ``limit`` open-access papers that have one. Failures are kept in
    FAILURES; after three in a row the rest are not tried (the service is down or unreachable)."""
    if clear:
        FAILURES.clear()
    texts = {}
    for index, paper in enumerate(papers):
        if len(texts) >= limit:
            break
        if len(FAILURES) >= 3 and not texts:
            break
        if paper.get("pmcid") and paper.get("open_access"):
            text = fulltext(paper)
            if text:
                texts[index] = text
                paper["figures"] = sum(1 for f in text["figures"] if f.get("href"))
    return texts


def method_use(paper, label, text=None):
    """Where the paper says it used the method: "abstract", "methods", "intro"; "mentioned" when its full text
    has it nowhere there; None when that cannot be told (no open-access full text)."""
    pattern = re.compile(METHOD_USED[label], re.I)
    if pattern.search(f"{paper.get('title', '')} {paper.get('abstract', '')}"):
        return "abstract"
    if text is None:
        return None
    if any(pattern.search(p) for p in text.get("methods") or ()):
        return "methods"
    if pattern.search(text.get("intro_last") or ""):
        return "intro"
    return "mentioned"


def method_sentence(paper, label, text=None):
    """(where, sentence) that says the paper used the method, or None (method_use, with the sentence to show)."""
    pattern = re.compile(METHOD_USED[label], re.I)
    places = [(T("标题"), [paper.get("title") or ""]), (T("摘要"), sentences(paper.get("abstract") or ""))]
    if text:
        places += [(T("方法部分"), [s for p in text.get("methods") or () for s in sentences(p)]),
                   (T("引言最后一段"), sentences(text.get("intro_last") or ""))]
    for where, group in places:
        for sentence in group:
            if pattern.search(sentence):
                return where, sentence[:400]
    return None


def verify_methods(found, request, limit=VERIFY_PAPERS):
    """The papers that used the methods asked for (METHOD_USED), checked in each paper; the others are left out.
    found is returned unchanged when no such method was asked for; otherwise a copy with "papers" filtered and
    "checked" = {"labels", "read", "kept", "by": {where: n}, "mentioned", "unknown"}."""
    labels = [label for label in request.get("conditions") or () if label in METHOD_USED]
    if not labels:
        return found
    FAILURES.clear()
    kept, by, mentioned, unknown, tried = [], {}, 0, 0, 0
    for paper in found["papers"]:
        where_all, text, fetched = [], None, False
        for label in labels:
            where = method_use(paper, label)
            if where is None and not fetched and tried < limit and paper.get("pmcid") and paper.get("open_access") \
                    and not (len(FAILURES) >= 3 and tried <= len(FAILURES)):
                fetched, tried = True, tried + 1
                text = fulltext(paper)
            if where is None and text is not None:
                where = method_use(paper, label, text)
            where_all.append(where)
        if all(w in ("abstract", "methods", "intro") for w in where_all):
            paper = dict(paper, method_note=T("用了 {0}：{1}", "、".join(T(l) for l in labels),
                                                "、".join(sorted({where_used(w) for w in where_all}))))
            kept.append(paper)
            for w in set(where_all):
                by[w] = by.get(w, 0) + 1
        elif "mentioned" in where_all:
            mentioned += 1
        else:
            unknown += 1
    return dict(found, papers=kept, checked={"labels": labels, "read": len(found["papers"]), "kept": len(kept),
                                             "by": by, "mentioned": mentioned, "unknown": unknown})


def checked_line(found):
    """「检查了方法」: how many papers used the method, and how many were left out."""
    checked = found.get("checked")
    if not checked:
        return ""
    names = "、".join(T(l) for l in checked["labels"])
    where = _sep().join(T("{0} {1} 篇", where_used(w), n) for w, n in sorted(checked["by"].items(), key=lambda kv: -kv[1]))
    return T("逐篇确认是否用了 {0}（看摘要，再看全文的方法和引言最后一段）：{1} 篇里 {2} 篇用了（{3}）；"
             "{4} 篇只是提到、方法里没有用，{5} 篇没有开放全文、摘要也没说，没法确认，都没有算进来。",
             names, checked["read"], checked["kept"], where or "—", checked["mentioned"], checked["unknown"])


def figure_candidates(pmcid, href):
    name = href if re.search(r"\.(?:jpe?g|png|gif)$", href, re.I) else re.sub(r"\.(?:tiff?|eps)$", "", href, flags=re.I) + ".jpg"
    return [f"https://europepmc.org/articles/{pmcid}/bin/{name}",
            f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/bin/{name}"]


def figure_image(pmcid, href):
    """(bytes, content type) of a figure, tried at Europe PMC then NCBI PMC, cached on disk; LiteratureError if none."""
    if not re.fullmatch(r"PMC\d+", pmcid or "") or not re.fullmatch(r"[\w.\-]+", href or ""):
        raise LiteratureError(T("图片请求无效。"))
    FIGURE_CACHE.mkdir(parents=True, exist_ok=True)
    stem = FIGURE_CACHE / hashlib.sha256(f"{pmcid}/{href}".encode()).hexdigest()[:24]
    for suffix, kind in ((".jpg", "image/jpeg"), (".png", "image/png"), (".gif", "image/gif")):
        if stem.with_suffix(suffix).is_file():
            return stem.with_suffix(suffix).read_bytes(), kind
    for url in figure_candidates(pmcid, href):
        try:
            data, kind = FETCH_IMAGE(url) if FETCH_IMAGE else _get_image(url)
        except (LiteratureError, OSError, ValueError):
            continue
        suffix = {"image/png": ".png", "image/gif": ".gif"}.get(kind, ".jpg")
        stem.with_suffix(suffix).write_bytes(data)
        return data, kind
    raise LiteratureError(T("取不到这张图。"))


def _get_image(url):
    request = urllib.request.Request(url, headers={"User-Agent": AGENT, "Accept": "image/*"})
    with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
        host = urllib.parse.urlsplit(response.geturl()).netloc
        kind = (response.headers.get("Content-Type") or "").split(";")[0].strip().lower()
        if not any(host == h or host.endswith("." + h) for h in FIGURE_HOSTS + ("ncbi.nlm.nih.gov", "ebi.ac.uk")):
            raise LiteratureError("redirected away")
        if kind not in ("image/jpeg", "image/png", "image/gif"):
            raise LiteratureError("not an image")
        data = response.read(FIGURE_MAX + 1)
        if len(data) > FIGURE_MAX:
            raise LiteratureError("too large")
        return data, kind


FIGURE_WORDS = re.compile(r"(?:看|显示|给我|有没有|哪些|相关的?|的|里的)\s*(?:原位杂交)?(?:图|图片|图表|插图|figures?)|原位杂交图|"
                          r"(?<![a-z])(?:figures?|figs?\.?|images?|pictures?)(?![a-z])", re.I)


FIGURE_NUMBER = re.compile(r"(?<![a-z])(?:figure|fig\.?)\s*(\d{1,2})(?![0-9])|图\s*(\d{1,2})(?![0-9])", re.I)
THIS_PAPER = re.compile(r"这篇|那篇|该文|这个研究|(?<![a-z])(?:this|that|the\s+same)\s+(?:paper|article|study|one)(?![a-z])", re.I)


def figure_number(text):
    match = FIGURE_NUMBER.search(text)
    return int(match.group(1) or match.group(2)) if match else None


def figure_story(found, texts, number, figure_no):
    """(shown, intro) for 「Fig. 1 讲了什么」 of paper ``number``: the figure with its legend, and the Results
    sentences that cite it (the paper's own words on what the figure shows)."""
    shown, intro = figures_for(found, texts, {"genes": [], "types": []}, "", {}, number)
    index = number - 1
    if not shown:
        return [], intro
    label = re.compile(rf"(?<![a-z])fig(?:ure)?s?\.?\s*{figure_no}(?![0-9])", re.I)
    picked = [(i, f) for i, f in shown if label.search(f.get("label") or "") or f.get("label", "").strip() == str(figure_no)]
    if not picked:
        return [], T("第 {0} 篇的全文里找不到图 {1}；它有 {2} 张图，说「第 {0} 篇的图」可以全部看。", number, figure_no, len(shown))
    text_of = texts.get(index) or {}
    cites = [s for p in text_of.get("results") or () for s in sentences(p) if label.search(s)][:5]
    paper = found["papers"][index]
    lines = [T("### 第 {0} 篇的图 {1} — {2}", number, figure_no, link_of(paper)), paper["title"]]
    if cites:
        lines.append(T("结果部分引用这张图的原句（作者自己对这张图的结论）："))
        lines += [f"· “{s[:400]}”" for s in cites]
    else:
        lines.append(T("结果部分没有找到引用这张图的句子；图注在图下面。"))
    return picked, "\n".join(lines)


def wants_figures(text):
    return bool(FIGURE_WORDS.search(text))


def figures_for(found, texts, request, text, genes, number=None, limit=8):
    """[(paper index, figure)] to show: every figure of paper ``number``, or the figures whose legends name what the
    message (else the search) is about, best first."""
    papers = found.get("papers") or []
    if number is not None:
        index = number - 1
        if not 0 <= index < len(papers):
            return [], T("这次检索只有 {0} 篇论文。", len(papers))
        text_of = texts.get(index) or fulltext(papers[index])
        if text_of:
            texts[index] = text_of
        if not text_of:
            return [], T("第 {0} 篇不是开放获取，或者 Europe PMC 没有它的全文，所以看不到图；可以点链接看原文：{1}",
                         number, link_of(papers[index]))
        shown = [(index, f) for f in text_of["figures"] if f.get("href")]
        return shown, T("第 {0} 篇有 {1} 张图：", number, len(shown)) if shown else T("第 {0} 篇的全文里没有图。", number)
    asked_genes = _genes(text, genes) or request["genes"]
    asked_types = _types(text) or request["types"]
    gene_patterns = [_gene_pattern(g) for g in asked_genes]
    type_patterns = [_type_pattern(name) for _, name in asked_types]
    scored = []
    for index, text_of in texts.items():
        for figure in text_of["figures"]:
            caption = figure.get("caption") or ""
            if not figure.get("href") or (gene_patterns and not any(p.search(caption) for p in gene_patterns)):
                continue
            score = sum(bool(p.search(caption)) for p in gene_patterns) * 3 + sum(bool(p.search(caption)) for p in type_patterns) * 2 \
                + (1 if re.search(r"in situ|WISH|hybridi[sz]ation|expression", caption, re.I) else 0) - 0.01 * index
            scored.append((score, index, figure))
    scored.sort(key=lambda item: -item[0])
    shown = [(index, figure) for _, index, figure in scored[:limit]]
    focus = " + ".join(asked_genes + [n for _, n in asked_types]) or "—"
    if not texts:
        return [], T("这次检索里没有读到开放获取的全文，所以没有图可看。")
    if not shown:
        return [], T("读到全文的 {0} 篇论文里，没有图注提到 {1} 的图。可以说「第 1 篇的图」看某一篇的全部图。", len(texts), focus)
    return shown, T("读到全文的 {0} 篇论文里，图注提到 {1} 的图（最相关的在前）：", len(texts), focus)


def figure_cards(found, texts, shown):
    """What the page draws for each figure: the image (served by this computer, /literature/figure), its label and
    legend, and the paper with its link and licence."""
    cards = []
    for index, figure in shown:
        paper = found["papers"][index]
        pmcid = paper.get("pmcid") or ""
        caption = figure.get("caption") or ""
        cards.append({"src": "/literature/figure?" + urllib.parse.urlencode({"pmcid": pmcid, "href": figure["href"]}),
                      "label": figure.get("label") or "", "caption": caption if len(caption) <= 900 else caption[:898] + "…",
                      "paper": paper["title"], "number": index + 1, "year": paper.get("year") or "",
                      "ref": ref_of(paper), "url": paper["url"],
                      "figure_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/figure/{figure['id']}/" if figure.get("id") else paper["url"],
                      "license": (texts.get(index) or {}).get("license", "")})
    return cards


# ───────────────────────────── 4. the summary ─────────────────────────────

SUMMARY_SCHEMA = {
    "type": "object",
    "properties": {"lines": {"type": "array", "maxItems": 5, "items": {
        "type": "object",
        "properties": {"text": {"type": "string", "maxLength": 260},
                       "cites": {"type": "array", "maxItems": 4, "items": {"type": "integer"}}},
        "required": ["text", "cites"]}}},
    "required": ["lines"],
}

SUMMARY_SYSTEM = """You summarize what published abstracts say about a zebrafish question. You are given numbered
sentences copied from abstracts. Use ONLY those sentences: no outside knowledge, no new genes, numbers, tissues or
stages. Each line states one finding and lists in "cites" the numbers of the sentences it relies on. If sentences
disagree, say so in a line. Do not judge whether the papers are right. 2 to 5 lines."""


def summarize(question, request, papers, items, decide, vocabulary=None):
    """[(text, [n, …])] from the local model, checked against the sentences each line cites; [] without a model."""
    if decide is None or not items:
        return []
    lang = "Chinese (简体中文)" if language() == "zh" else "English"
    listed = "\n".join(f"[{e['n']}] ({ref_of(papers[e['paper']])}, {papers[e['paper']]['year']}, {e.get('where') or 'abstract'}) {e['text']}"
                       for e in items)
    focus = ", ".join(request["genes"] + [n for _, n in request["types"]] + request["conditions"])
    messages = [{"role": "system", "content": SUMMARY_SYSTEM},
                {"role": "user", "content": f"Question: {question}\nFocus: {focus}\n\nSentences:\n{listed}\n\n"
                                            f"Write the lines in {lang}. Return {{\"lines\": [{{\"text\": ..., \"cites\": [...]}}]}}."}]
    try:
        try:
            out = decide(messages, SUMMARY_SCHEMA, max_tokens=520)
        except TypeError:
            out = decide(messages, SUMMARY_SCHEMA)
    except Exception:  # noqa: BLE001 — the model is optional: the sentences themselves are shown anyway
        return []
    return check_lines(out, items, vocabulary)


def check_lines(out, items, vocabulary=None):
    from zmap_judge import _numbers

    by_n = {e["n"]: e["text"] for e in items}
    kept = []
    for line in (out.get("lines") or []) if isinstance(out, dict) else []:
        if not isinstance(line, dict):
            continue
        text = re.sub(r"\s*[\[（(【]\s*\d+(?:\s*[,，、]\s*\d+)*\s*[\]）)】]\s*", " ", str(line.get("text") or "")).strip()
        cites = sorted({int(c) for c in line.get("cites") or [] if isinstance(c, int) or str(c).isdigit()} & set(by_n))
        if not text or not cites:
            continue                                    # a line without a source is not shown
        source = " ".join(by_n[c] for c in cites)
        if not _numbers(text) <= _numbers(source) | {str(n) for n in range(11)}:
            continue                                    # a number the cited sentences do not have
        if vocabulary:
            named = {t.casefold() for t in re.findall(r"[A-Za-z][A-Za-z0-9-]*[0-9][A-Za-z0-9-]*", text)
                     if t.casefold() in vocabulary}
            if any(not _gene_pattern(gene).search(source) for gene in named):
                continue                                # a gene the cited sentences do not name
        if not _types_grounded(text, source):
            continue                                    # a tissue or cell type the cited sentences do not name
        kept.append((text, cites))
    return kept


def _types_grounded(text, source):
    """Every ZMAP cell type / tissue the line names (Chinese names too) is in the cited sentences, or is the tissue
    of one there (「中胚层」 for 「presomitic mesoderm」) or one of its cell types."""
    try:
        from zmap_markers import find_types
    except Exception:  # noqa: BLE001
        return True
    named = {name for _, name in find_types(text)}
    if not named:
        return True
    there = {name for _, name in find_types(source)}
    try:
        members = tissue_members()
    except Exception:  # noqa: BLE001
        members = {}
    related = set(there)
    for tissue, cells in members.items():
        if tissue in there:
            related.update(cells)
        if there & set(cells):
            related.add(tissue)
    return all(name in related or _type_pattern(name).search(source) for name in named)


# ───────────────────────────── 5. ZMAP next to the papers ─────────────────────────────

@lru_cache(maxsize=1)
def tissue_members():
    """ZMAP tissue → its cell types (each cell type under the tissue most of its cells belong to)."""
    import numpy as np
    from zmap_portal import reference

    descriptor, _, type_ids, _, tissue_ids = reference()
    members = {}
    if tissue_ids is None:
        return members
    types, tissues = descriptor["cell_types"], descriptor["tissues"]
    counts = np.zeros((len(types), len(tissues)), dtype=np.int64)
    np.add.at(counts, (np.asarray(type_ids, dtype=np.int64), np.asarray(tissue_ids, dtype=np.int64)), 1)
    for index, name in enumerate(types):
        if counts[index].sum():
            members.setdefault(tissues[int(counts[index].argmax())], []).append(name)
    return members


NEGATIVE = re.compile(r"(?<![a-z])(?:not|never)\s+(?:be\s+|been\s+)?(?:detected|detectable|expressed|found|present|observed|seen)|"
                      r"(?<![a-z])absent|(?<![a-z])no\s+(?:detectable\s+)?(?:expression|signal|transcripts?)|excluded\s+from|"
                      r"undetectable|(?<![a-z])lacks?\s+(?:\w+\s+)?expression", re.I)


# 「expressed in」「expression in / was」「transcripts are restricted to」「detected in」: where it is, not that it
# was measured (「expression profiling」, 「gene expression analysis」, 「transcription factor」)
EXPRESSED = re.compile(
    r"(?<![a-z])(?:express(?:ed|es|ing)?(?:\s+\w+){0,3}?\s+(?:in|within|throughout|at|by)|"
    r"expression(?:\s+\w+){0,3}?\s+(?:in|within|throughout|was|is|were|are|domains?|pattern|persists)|"
    r"transcripts?(?:\s+\w+){0,3}?\s+(?:in|are|were|is|was)|mRNAs?\s+(?:in|is|was|are|were)|in\s+situ|"
    r"detect(?:ed|able)\s+(?:in|within|throughout|at)|(?:restricted|locali[sz]ed|confined|limited)\s+to|enriched\s+in|"
    r"(?:marks|labels)\s+the)(?![a-z])", re.I)
ZEBRAFISH_PAPER = re.compile(r"zebrafish|danio|(?<![a-z])fish(?![a-z])", re.I)
OTHER_SPECIES = re.compile(r"(?<![a-z])(?:human|humans|mouse|mice|murine|patients?|leuka?emi\w*|xenopus|chick(?:en)?|"
                           r"drosophila|medaka|rat|rats)(?![a-z])", re.I)


@lru_cache(maxsize=1)
def _zmap_names():
    """[(level, name, pattern)] for every ZMAP cell type and tissue, with the words papers use."""
    try:
        from zmap_portal import reference

        descriptor = reference()[0]
    except Exception:  # noqa: BLE001 — without the portal index only zmap_markers' names are used
        return []
    return [(level, name, _type_pattern(name)) for level, key in (("CellType", "cell_types"), ("Tissue", "tissues"))
            for name in descriptor.get(key, []) if name and name != "未注释"]


def places_in(text):
    """The ZMAP cell types and tissues a text names: zmap_markers' names (Chinese too) and the words papers use
    (「tail bud」→ tailbud, 「Kupffer's vesicle」→ forerunner_cells); the longest match wins, so 「presomitic
    mesoderm」 is not also 「mesoderm」."""
    # stages are not places: 「the 6-somite stage」「10-somite」「somitogenesis」「somite stages」
    text = re.sub(r"\b\d+\s*[-–]?\s*somites?(?:\s+stages?)?|somites?\s+stages?|somitogenesis", " ", text, flags=re.I)
    try:
        from zmap_markers import find_types

        owners = set(find_types(text))
    except Exception:  # noqa: BLE001
        owners = set()
    spans = [((level, name), match.span()) for level, name, pattern in _zmap_names() for match in [pattern.search(text)] if match]
    for owner, (start, end) in spans:
        if not any(s0 <= start and end <= e0 and (e0 - s0) > (end - start) for _, (s0, e0) in spans):
            owners.add(owner)
    return owners
CLAUSES = re.compile(r"\s*(?:;|,?\s+(?:but|whereas|while|although|and\s+not)\s+)")
NEAR = 40          # characters between the gene and the expression word: 「cdx4 transcripts are restricted to …」


GENE_LIST = re.compile(r"(?<![A-Za-z0-9])[a-z]{2,7}\d+[a-z]{0,2}(?![A-Za-z0-9])")
NOT_GENE = r"(?<![a-z])(?:but\s+)?not\s+(?:the\s+)?"
STRENGTH = {"pos": 3, "role": 2, "neg": 1}      # a paper that says several things counts by the strongest


def expression_mentions(papers, request, texts=None):
    """[{"paper", "where", "sentence", "owner", "kind"}]: a ZMAP cell type or tissue named in the same clause as the
    gene. kind "pos": the clause says the gene is expressed there (the expression word near the gene: 「cdx4 is
    expressed in」「transcripts are restricted to」「the forerunner cells express cdx4」); "neg": it says it is not
    (「not detected in the notochord」); "role": the gene is studied there without a word on its expression
    (「Cdx4 regulates neural crest cell specification」). Left out: papers about another species (human leukaemia,
    mouse), 「Cdx1 and Cdx2, but not Cdx4」, and gene lists (「tbxta, eve1, hoxd12a, lef1, cdx4」)."""
    genes = [_gene_pattern(g) for g in request["genes"]]
    # 「the forerunner cells express cdx4」: the place is the subject
    subject = [re.compile(rf"(?<![a-z])express(?:es|ing)?\s+(?:the\s+)?{re.escape(g)}(?![A-Za-z0-9])", re.I) for g in request["genes"]]
    negated = [re.compile(NOT_GENE + re.escape(g) + r"(?![A-Za-z0-9])", re.I) for g in request["genes"]]
    found = []
    for index, paper in enumerate(papers):
        words = paper["title"] + " " + paper["abstract"]
        if OTHER_SPECIES.search(words) and not ZEBRAFISH_PAPER.search(words):
            continue                                  # a paper about another species (it names zebrafish only in the body)
        for where, group in [(T("标题"), sentences(paper["title"] + ". "))] + sources_of(paper, (texts or {}).get(index)):
            for sentence in group:
                for clause in CLAUSES.split(sentence):
                    gene_at = [m.start() for p in genes for m in p.finditer(clause)]
                    if genes and not gene_at:
                        continue
                    if any(p.search(clause) for p in negated) or len(GENE_LIST.findall(clause)) >= 4:
                        continue
                    places = places_in(clause)
                    if not places:
                        continue
                    if any(abs(m.start() - g) <= NEAR for m in EXPRESSED.finditer(clause) for g in (gene_at or [0])) \
                            or any(p.search(clause) for p in subject):
                        kind = "neg" if NEGATIVE.search(clause) else "pos"
                    else:
                        kind = "role"
                    for owner in places:
                        found.append({"paper": index, "where": where, "sentence": sentence, "owner": owner, "kind": kind})
    return found


def named_types(papers, request, texts=None, mentions=None):
    """{(level, name): {"pos": papers, "neg": papers, "role": papers}} from expression_mentions; each paper counts
    once per place, by the strongest thing it says (expressed > studied there > not expressed)."""
    per_paper = {}
    for item in mentions if mentions is not None else expression_mentions(papers, request, texts):
        key = (item["paper"], item["owner"])
        if STRENGTH[item["kind"]] > STRENGTH.get(per_paper.get(key), 0):
            per_paper[key] = item["kind"]
    counted = {}
    for (_, owner), kind in per_paper.items():
        counted.setdefault(owner, {"pos": 0, "neg": 0, "role": 0})[kind] += 1
    return counted


def same_place(owner):
    """The ZMAP names that stand for the same place: a cell type with its tissue, a tissue with its cell types."""
    level, name = owner
    names = {name}
    try:
        members = tissue_members()
    except Exception:  # noqa: BLE001
        members = {}
    for tissue, cells in members.items():
        if level == "Tissue" and tissue == name:
            names.update(cells)
        if level == "CellType" and name in cells:
            names.add(tissue)
    return names


def marker_support(gene):
    """({cell type: [studies in which the gene is a marker of it]}, {cell type: studies that have that cell type})
    from the ZMAP consensus marker table (zmap-tools): the per-study view the atlas itself keeps. ({}, {}) without it."""
    try:
        from zmap_markers import _studies_total, table

        by_type = table("CellType")
    except Exception:  # noqa: BLE001 — the marker table is optional here
        return {}, {}
    totals = {name: _studies_total(rows[0]) for name, rows in by_type.items() if rows}
    support = {name: row["studies"] for name, rows in by_type.items() for row in rows if row["gene"] == gene}
    totals[None] = len({study for rows in by_type.values() for row in rows for study in row["studies"]})
    return support, totals


def compare(gene, papers, request, distribution, texts=None, zfin=None):  # noqa: C901
    """ZMAP's dot plot for ``gene`` against the cell types the abstracts say do or do not express it, in three parts:
    agree / expressed in ZMAP but not found in the abstracts / in the abstracts but not expressed in ZMAP. A cell
    type counts as expressing in ZMAP when ≥30% of its cells do (the dot plot's dot size)."""
    from zmap_portal import MODERATE

    if not distribution:
        return [], {}
    row_of = {row["cell_type"]: row for row in distribution}

    def share(name):
        return row_of[name].get("fraction_expressing", 0.0)

    expressing = sorted((n for n in row_of if share(n) >= MODERATE and row_of[n]["n_cells"] >= 20),
                        key=lambda n: (-share(n), -row_of[n]["mean_display_log_tpm"]))
    mentions = expression_mentions(papers, request, texts)
    named = named_types(papers, request, texts, mentions)
    zfin_named = {}
    from zmap_zfin import zmap_cells

    if zfin:                                      # ZFIN's curated annotations count as the literature saying "expressed"
        zfin_named = zmap_cells(zfin)
        for owner, pubs in zfin_named.items():
            named.setdefault(owner, {"pos": 0, "neg": 0, "role": 0})
    try:
        members = tissue_members()
    except Exception:  # noqa: BLE001 — without the portal index only exact cell-type names are compared
        members = {}

    def best_cell(level, name):
        """The ZMAP cell type a named cell type or tissue stands for: itself, or the tissue's most expressing one."""
        cells = [name] if level == "CellType" else (members.get(name) or [name])
        cells = [c for c in cells if c in row_of]
        return max(cells, key=share) if cells else None

    agree, zmap_only, papers_only, seen = [], [], [], set()
    for (level, name), counts in sorted(named.items(), key=lambda item: (-item[1]["pos"], -item[1]["role"], item[0][1])):
        cell = best_cell(level, name)
        if cell is None or cell in seen:
            continue
        seen.add(cell)
        expressed = share(cell) >= MODERATE
        if counts["pos"] or counts.get("role") or (level, name) in zfin_named:
            if expressed:
                agree.append(T("· {0} — {1:.0%} 的细胞表达，文献里也提到这里", cell, share(cell)))
            else:
                papers_only.append(T("· {0} — ZMAP 里只有 {1:.0%} 的细胞表达，文献里提到这里", cell, share(cell)))
        elif expressed:                                  # 「not detected in the notochord」 but expressed in ZMAP
            zmap_only.append(T("· {0} — {1:.0%} 的细胞表达，但文献里说这里没有表达", cell, share(cell)))
        else:
            agree.append(T("· {0} — ZMAP 和文献都说这里不表达", cell))
    for cell in expressing:
        if cell not in seen:
            zmap_only.append(T("· {0} — {1:.0%} 的细胞表达", cell, share(cell)))
    none = T("· 没有")
    titles = {"agree": T("ZMAP 和文献一致"), "zmap_only": T("ZMAP 有表达，但文献里没有找到"),
              "papers_only": T("文献里有，但 ZMAP 里没有表达")}
    lines = [f"## {titles['agree']}：", *(agree or [none]), f"## {titles['zmap_only']}：", *(zmap_only or [none]),
             f"## {titles['papers_only']}：", *(papers_only or [none])]
    facts = {"agree": [line.split(" — ")[0].lstrip("· ") for line in agree],
             "zmap_only": [line.split(" — ")[0].lstrip("· ") for line in zmap_only],
             "papers_only": [line.split(" — ")[0].lstrip("· ") for line in papers_only]}
    counts, cited = {}, {}           # per ZMAP cell type: papers saying expressed / not, and what each says
    for item in mentions:
        cell = best_cell(*item["owner"])
        if cell is None:
            continue
        papers_here = cited.setdefault(cell, {})
        entry = papers_here.setdefault(item["paper"], {"kind": item["kind"], "where": item["where"], "sentence": item["sentence"],
                                                       "legends": []})
        entry["legends"].append(item["where"])           # a figure legend about this place brings its figure
        if STRENGTH[item["kind"]] > STRENGTH[entry["kind"]]:
            entry.update(kind=item["kind"], where=item["where"], sentence=item["sentence"])
    for cell, papers_here in cited.items():
        counts[cell] = {kind: sum(1 for e in papers_here.values() if e["kind"] == kind) for kind in ("pos", "neg", "role")}
    zfin_pubs, zfin_rows = {}, {}
    for row in zfin or []:
        for (level, name) in zmap_cells([row]):
            cell = best_cell(level, name)
            if cell is not None:
                zfin_pubs.setdefault(cell, set()).add(row["publication"])
                zfin_rows.setdefault(cell, []).append(row)

    def paper_refs(cell):
        out = []
        for index, entry in sorted((cited.get(cell) or {}).items(), key=lambda item: -STRENGTH[item[1]["kind"]]):
            paper = papers[index]
            item = {"ref": ref_of(paper), "url": paper["url"], "title": paper["title"], "year": paper.get("year", ""),
                    "number": index + 1, "kind": entry["kind"], "where": entry["where"], "sentence": entry["sentence"][:400]}
            # a sentence from a figure legend brings its figure (open-access full texts only)
            figure = next((f for f in ((texts or {}).get(index) or {}).get("figures") or ()
                           if f.get("href") and f.get("label") and f["label"] in entry["legends"]), None)
            if figure:
                card = figure_cards({"papers": papers}, texts, [(index, figure)])[0]
                item["figure"] = {key: card[key] for key in ("src", "label", "figure_url", "license")}
            out.append(item)
        return out[:10]

    def zfin_refs(cell):
        from zmap_zfin import anatomy

        out, seen = [], set()
        for row in zfin_rows.get(cell, []):
            key = (anatomy(row), row["start"], row["end"], row["publication"])
            if key not in seen:
                seen.add(key)
                out.append({"anatomy": anatomy(row), "stages": f"{row['start']} → {row['end']}", "assay": row["assay"],
                            "pub": row["publication"], "url": f"https://zfin.org/{row['publication']}"})
        return out[:12]

    support, totals = marker_support(gene)
    total_cells = sum(row["n_cells"] for row in distribution)
    total_expressing = sum(row["n_cells"] * row.get("fraction_expressing", 0.0) for row in distribution)

    def outside(cell):
        """The share of all other ZMAP cells that express the gene: the start of the cell type's lollipop."""
        rest = total_cells - row_of[cell]["n_cells"]
        return (total_expressing - row_of[cell]["n_cells"] * share(cell)) / rest if rest > 0 else 0.0

    total_mean = sum(row["n_cells"] * row.get("mean_display_log_tpm", 0.0) for row in distribution)

    def outside_mean(cell):
        """The mean expression over all other ZMAP cells (each cell type weighted by its cells): the grey dot's size."""
        rest = total_cells - row_of[cell]["n_cells"]
        return (total_mean - row_of[cell]["n_cells"] * row_of[cell]["mean_display_log_tpm"]) / rest if rest > 0 else 0.0

    rows = [{"cell_type": cell, "category": category, "share": round(share(cell), 4), "outside": round(outside(cell), 4),
             "mean": round(row_of[cell]["mean_display_log_tpm"], 2), "outside_mean": round(outside_mean(cell), 2),
             "studies": len(support.get(cell, [])), "studies_total": totals.get(cell),
             "study_names": support.get(cell, []),
             "positive": counts.get(cell, {}).get("pos", 0), "negative": counts.get(cell, {}).get("neg", 0),
             "role": counts.get(cell, {}).get("role", 0),
             "zfin": len(zfin_pubs.get(cell, ())), "paper_refs": paper_refs(cell), "zfin_refs": zfin_refs(cell)}
            for category in ("agree", "zmap_only", "papers_only") for cell in sorted(facts[category], key=lambda c: -share(c))]
    facts["chart"] = {"kind": "literature_compare", "title": T("{0} · ZMAP 和文献", gene), "gene": gene,
                      "source": T("ZMAP 参考图谱（官网 2D Portal）") + " · Europe PMC / PubMed",
                      "scope": T("{0} 篇论文", len(papers)),
                      "rows": rows, "categories": titles, "studies_all": totals.get(None), "zfin": bool(zfin), "threshold": MODERATE, "papers": len(papers),
                      "reading": T("左：ZMAP 里表达 {0} 的细胞比例，灰点是其他所有细胞，彩色点是这个细胞类型，点的大小是平均表达量，虚线是 30%。"
                                   "中：文献里提到这里的论文数，来自摘要和读到的全文。", gene)
                      + (T("右：ZFIN 注释里这个部位有表达的来源论文数。") if zfin else "") + T("颜色是分组；点击任一个点，可以看是哪几篇论文或哪些注释。")}
    return lines, facts


# ───────────────────────────── 6. how the studies connect ─────────────────────────────

REFERENCES = "https://www.ebi.ac.uk/europepmc/webservices/rest/{0}/{1}/references?format=json&pageSize=1000&page=1"
MAP_PAPERS = 15              # papers in a study map: more is unreadable
STUDY_MAP = re.compile(r"研究(?:的)?(?:逻辑|脉络|关系|思路)|逻辑图|脉络图|关系图|引用关系|谁引用|互相引用|workflow|"
                       r"互相支持|相互支持|相互矛盾|互相矛盾|是否一致|结论(?:之间)?(?:的)?关系|"
                       r"(?:研究|论文|文章|文献)(?:之间|间)(?:是)?(?:什么|啥|有什么|有啥)?(?:样的)?关系|"
                       r"study\s*map|citation\s*(?:map|graph|network)|how\s+(?:do\s+)?(?:the|these|they)\s+(?:studies|papers)?\s*(?:connect|relate)|"
                       r"relation(?:ship)?s?\s+(?:between|among|about|of|in)|(?:support|contradict|agree\s+with|disagree\s+with)\s+each\s+other|"
                       r"consistent\s+with\s+each\s+other|(?:do|does)\s+(?:they|these|those)\s+(?:agree|disagree|conflict)",
                       re.I)
RELATIONS = ("opposite", "follows_up", "same", "cites")


def wants_study_map(text):
    return bool(STUDY_MAP.search(text))


def _key(paper):
    return f"{paper.get('source') or 'MED'}:{paper.get('id') or paper.get('pmid')}"


def references(paper):
    """The ids ("MED:123") a paper cites, from Europe PMC (cached); None when they cannot be had."""
    source, ident = paper.get("source") or ("MED" if paper.get("pmid") else ""), paper.get("id") or paper.get("pmid")
    if not source or not ident or not re.fullmatch(r"[A-Za-z0-9]+", str(ident)):
        return None

    def fetch():
        data = json.loads(_get(REFERENCES.format(source, ident)))
        refs = (data.get("referenceList") or {}).get("reference") or []
        return {"ids": sorted({f"{r.get('source')}:{r.get('id')}" for r in refs if r.get("id") and r.get("source")})}

    try:
        value, _ = _cached(json.dumps(["references", source, str(ident)]), fetch)
    except (LiteratureError, ValueError) as exc:
        FAILURES.append(f"{ref_of(paper)}: {exc}")
        return None
    return set(value["ids"])


def study_map(found, request, text, genes, texts=None, limit=MAP_PAPERS, only=None):
    """(message, chart or None): the papers of the last search that say where the gene is (expression_mentions; with
    a place in the message, only that place and its tissue / cell types), placed by year, with an arrow when a later
    paper cites an earlier one. The arrow says what the two papers say about a place they share: the same thing;
    a role studied where the earlier one found it expressed (a follow-up); or the opposite (also without a citation).
    Only the papers' ids are sent (their reference lists, from Europe PMC)."""
    papers = found.get("papers") or []
    asked_genes = _genes(text, genes) or request["genes"]
    types = _types(text)
    places = set().union(*(same_place(tuple(owner)) for owner in types)) if types else None
    by_paper, legends = {}, {}
    for item in expression_mentions(papers, dict(request, genes=asked_genes), texts):
        place = item["owner"][1]
        if places is not None and place not in places:
            continue
        legends.setdefault((item["paper"], place), []).append(item["where"])     # a figure legend brings its figure
        held = by_paper.setdefault(item["paper"], {})
        if place not in held or STRENGTH[item["kind"]] > STRENGTH[held[place]["kind"]]:
            held[place] = item
    where = ", ".join(name for _, name in types)
    gene = ", ".join(asked_genes)
    if only:                                  # 「Do they support each other?」: the papers just listed, all of them
        by_paper = {i: by_paper.get(i, {}) for i in only if 0 <= i < len(papers)}
        if len(by_paper) < 2:
            return T("刚才只列出了 {0} 篇论文，画不出它们之间的关系。", len(by_paper)), None
    if len(by_paper) < 2:
        return ((T("上一次检索的论文里，说到 {0} 在 {1} 的只有 {2} 篇，画不出研究之间的关系。可以换个更宽的检索再试。",
                   gene, where, len(by_paper)) if where else
                 T("上一次检索的论文里，说到 {0} 在哪里的只有 {1} 篇，画不出研究之间的关系。可以换个更宽的检索再试。",
                   gene, len(by_paper))), None)
    chosen = sorted(by_paper, key=lambda i: (-len(by_paper[i]), papers[i].get("year") or "9999"))[:limit]
    chosen.sort(key=lambda i: (str(papers[i].get("year") or ""), i))
    FAILURES.clear()
    cites = {i: references(papers[i]) for i in chosen}
    keys = {i: {_key(papers[i]), f"MED:{papers[i].get('pmid')}"} for i in chosen}

    def relation(a, b):
        """What b (the later paper) says next to a, at the places both name: (relation, [places])."""
        shared = sorted(set(by_paper[a]) & set(by_paper[b]))
        kinds = [(by_paper[a][p]["kind"], by_paper[b][p]["kind"]) for p in shared]
        opposite = [p for p, (x, y) in zip(shared, kinds) if {x, y} == {"pos", "neg"}]
        if opposite:
            return "opposite", opposite
        follow = [p for p, (x, y) in zip(shared, kinds) if x in ("pos", "neg") and y == "role"]
        if follow:
            return "follows_up", follow
        same = [p for p, (x, y) in zip(shared, kinds) if x == y]
        if same:
            return "same", same
        return "cites", shared

    edges = []
    for n, a in enumerate(chosen):
        for b in chosen[n + 1:]:
            cited = None
            if cites.get(b) and keys[a] & cites[b]:
                cited = (a, b)
            elif cites.get(a) and keys[b] & cites[a]:
                cited = (b, a)                   # same year, listed the other way
            if cited:
                kind, shared = relation(*cited)
                edges.append({"from": cited[0] + 1, "to": cited[1] + 1, "relation": kind, "places": shared, "cites": True})
            else:
                kind, shared = relation(a, b)
                if kind == "opposite":           # a contradiction is shown even without a citation
                    edges.append({"from": a + 1, "to": b + 1, "relation": kind, "places": shared, "cites": False})
    nodes = []
    for i in chosen:
        paper = papers[i]
        first = (paper.get("authors") or "").split(",")[0].strip()
        found_here = sorted(by_paper[i].values(), key=lambda item: -STRENGTH[item["kind"]])
        refs, by_sentence, owners = [], {}, {}
        for item in found_here:
            same = by_sentence.get((item["sentence"], item["kind"]))
            if same is not None:                 # one sentence naming two places: listed once, with both
                same["place"] += ", " + item["owner"][1]
                owners[id(same)].append(item["owner"][1])
                continue
            if len(refs) >= 6:
                continue
            entry = {"place": item["owner"][1], "kind": item["kind"], "where": item["where"], "sentence": item["sentence"][:400]}
            by_sentence[(item["sentence"], item["kind"])] = entry
            owners[id(entry)] = [item["owner"][1]]
            refs.append(entry)
        for entry in refs:                       # a figure legend about any of the entry's places brings its figure
            named = [label for place in owners[id(entry)] for label in legends.get((i, place), [])]
            figure = next((f for f in ((texts or {}).get(i) or {}).get("figures") or ()
                           if f.get("href") and f.get("label") and f["label"] in named), None)
            if figure:
                card = figure_cards(found, texts, [(i, figure)])[0]
                entry["figure"] = {key: card[key] for key in ("src", "label", "figure_url", "license")}
        nodes.append({"number": i + 1, "year": paper.get("year") or "", "author": first, "title": paper["title"],
                      "ref": ref_of(paper), "url": paper["url"], "cites_known": cites.get(i) is not None, "findings": refs})
    unknown = sum(1 for i in chosen if cites.get(i) is None)
    counts = {kind: sum(1 for e in edges if e["relation"] == kind) for kind in RELATIONS}
    lines = [T("## {0} 在 {1} 的研究关系图", gene, where) if where else T("## {0} 的研究关系图", gene),
             T("刚才列出的 {0} 篇论文，按年份排；箭头 = 后一篇引用了前一篇。", len(chosen)) if only else
             T("上一次检索里说到 {0} 在 {1} 的 {2} 篇论文，按年份排；箭头 = 后一篇引用了前一篇。", gene, where, len(chosen)) if where else
             T("上一次检索里说到 {0} 在哪里的 {1} 篇论文，按年份排；箭头 = 后一篇引用了前一篇。", gene, len(chosen))]
    lines.append(T("箭头的颜色看两篇在同一个部位说了什么：相同的发现 {0} 处，在前一篇发现表达的地方研究作用（递进）{1} 处，"
                   "说法相反 {2} 处（虚线，没有互相引用也画），只是引用 {3} 处。",
                   counts["same"], counts["follows_up"], counts["opposite"], counts["cites"]))
    if unknown:
        lines.append(T("有 {0} 篇查不到参考文献（多半是预印本或没有收录），它们的引用箭头可能缺。", unknown))
    if FAILURES:
        lines.append(T("（查参考文献时出错：{0}）", FAILURES[0]))
    lines.append(T("关系是按规则从原句判断的，不是模型写的；点一个点可以看那篇的原句和图。只发送了论文编号去查参考文献。"))
    chart = {"kind": "study_map", "title": T("{0} · 研究关系", gene), "gene": gene, "nodes": nodes, "edges": edges,
             "source": "Europe PMC", "scope": T("{0} 篇论文", len(nodes))}
    return "\n".join(lines), chart


# ───────────────────────────── the texts ─────────────────────────────

def _none():
    return T("不限")


def describe(request):
    """The request as the user confirms it."""
    years = _none()
    if request.get("since") or request.get("until"):
        years = f"{request.get('since') or '…'}–{request.get('until') or T('至今')}"
    lines = [T("要在文献库里搜这些（只发送下面的检索词，不会发送你的数据）：")]
    if request["genes"]:
        lines.append(T("· 基因（任一）：{0}", _sep().join(request["genes"])) if request.get("gene_mode") == "any"
                     and len(request["genes"]) > 1 else T("· 基因：{0}", _sep().join(request["genes"])))
    if request["types"]:
        lines.append(T("· 细胞类型 / 组织：{0}", _sep().join(
            T("{0}（{1}）", name, " OR ".join(type_terms(name))) for _, name in request["types"])))
    if request["conditions"]:
        lines.append(T("· 条件 / 方法：{0}", _sep().join(request["conditions"])))
        checked = [label for label in request["conditions"] if label in METHOD_USED]
        if checked:
            lines.append(T("  搜到后逐篇确认是否真的用了 {0}：摘要里说用了，或全文的方法、引言最后一段里有；只是提到的不算。"
                           "要读开放获取的全文，会慢一些。", "、".join(checked)))
    if request["phrases"] or request.get("words"):
        lines.append(T("· 其他词：{0}", _sep().join(request["phrases"] + list(request.get("words") or []))))
    if request["stages"]:
        lines.append(T("· 发育时期（只用来排序，不作为必须条件）：{0}", _sep().join(request["stages"])))
    lines.append(T("· 年份：{0}　· 预印本：{1}　· 最多 {2} 篇", years, T("包括") if request["preprints"] else T("不包括"),
                   request["size"]))
    lines.append(T("检索式（Europe PMC）：{0}", query(request)))
    lines.append(T("回复「确认」开始搜索；也可以先改，例如「加上 RA」「只看 2015 年以后」「去掉尾芽」「不要预印本」「50 篇」。"))
    return "\n".join(lines)


def need_terms():
    return T("要搜文献，请说要查的基因、细胞类型或条件，例如「cdx4 在尾芽的表达，文献怎么说」「tbx16 突变体的文献」"
             "「what do papers say about tbxta in the notochord」。")


def label(request):
    return " + ".join(request["genes"] + [n for _, n in request["types"]] + request["conditions"]
                      + request["phrases"] + list(request.get("words") or [])) or "—"


def paper_row(n, paper):
    title = paper["title"] if len(paper["title"]) <= 110 else paper["title"][:108] + "…"
    flags = []
    if paper.get("preprint"):
        flags.append(T("预印本"))
    if paper.get("open_access"):
        flags.append(T("开放获取"))
    if paper.get("figures"):
        flags.append(T("全文 · {0} 张图", paper["figures"]))
    if paper.get("method_note"):
        flags.append(paper["method_note"])
    return [str(n), paper["year"], title, paper["journal"] or "—", [{"label": ref_of(paper), "href": paper["url"]}],
            _sep().join(flags) or "—"]


def report(question, request, found, items, lines, comparison, texts=None, zfin_line=""):
    """The reply: what the papers say (summary, then their own sentences), ZMAP next to them, and the list."""
    papers = found["papers"]
    shown = sorted({e["paper"] for e in items})
    read = (found.get("checked") or {}).get("read", len(papers))
    head = [T("文献检索 · {0}：{1}", found["source"], found["query"]),
            (T("共 {0:,} 篇符合，全部 {1} 篇都读了；其中 {2} 篇里有直接相关的句子。", found["hits"], read, len(shown))
             if read >= found["hits"] else
             T("共 {0:,} 篇符合，读了相关度最高的 {1} 篇；其中 {2} 篇里有直接相关的句子。", found["hits"], read, len(shown)))]
    if found.get("checked"):
        head.append(checked_line(found))
    if FAILURES:
        head.append(T("（有 {0} 篇开放获取论文的全文没能读到：{1}）", len(FAILURES), FAILURES[0]))
    if texts:
        figures = sum(1 for t in texts.values() for f in t["figures"] if f.get("href"))
        head.append(T("其中 {0} 篇开放获取的论文读了全文（结果部分和图注），共 {1} 张图；说「看图」或「第 1 篇的图」可以直接看。",
                      len(texts), figures))
    if found.get("cached"):
        head.append(T("（这次检索 30 天内搜过，用的是本机缓存。）"))
    if found.get("note"):
        head.append(T("（Europe PMC 没有回应，改用了 PubMed：{0}）", found["note"]))
    parts = ["\n".join(head)]
    if not papers:
        parts.append(T("没有找到论文。可以去掉一些条件再搜，例如「去掉尾芽」，或换个说法。"))
        return "\n\n".join(parts)
    if not items:
        parts.append(T("找到的论文摘要里没有同时提到这些词的句子，下面只列出论文，可以说「第 1 篇讲了什么」看摘要。"))
    if lines:
        summary = [T("## 文献怎么说：")]
        by_n = {e["n"]: e for e in items}
        for text, cites in lines:
            refs = []
            for c in cites:
                link = link_of(papers[by_n[c]["paper"]])
                if link not in refs:
                    refs.append(link)
            summary.append(f"· {text} — " + _sep().join(refs))
        parts.append("\n".join(summary))
    if items:
        quoted = [T("## 原句：")]
        for e in items:
            paper = papers[e["paper"]]
            first = (paper["authors"].split(",")[0].strip() if paper["authors"] else "")
            who = T("{0} 等", first) if first and "," in paper["authors"] else first
            where = e.get("where") or T("摘要")
            quoted.append(f"· “{e['text']}” — {who}{', ' if who else ''}{paper['year']}"
                          f"{', ' + paper['journal'] if paper['journal'] else ''}, {link_of(paper)} · {where}")
        parts.append("\n".join(quoted))
    if zfin_line:
        parts.append(zfin_line)
    hint = T("想看某一篇的摘要可以说「第 3 篇讲了什么」；也可以改条件再搜，例如「只看 2015 年以后」「加上 RA」。")
    if comparison and len(comparison) == 1:          # only the title: the chart below shows the comparison
        parts += [hint, comparison[0]]
    else:
        parts += (["\n".join(comparison)] if comparison else []) + [hint]
    return "\n\n".join(parts)


def table(found):
    return {"kind": "literature", "sortable": True, "show_first": LIST_FIRST, "headings": ["#", T("年份"), T("标题"), T("期刊"), T("链接"), T("备注")],
            "rows": [paper_row(n, paper) for n, paper in enumerate(found["papers"], 1)]}


def asks_among(text):
    return bool(AMONG.search(text))


def among(found, request, text, genes, texts=None, zfin=None):
    """「哪两篇论文显示 cdx4 在 hindbrain 上有表达」: the papers of the last search that say so. With a cell type or
    tissue in the message, the same reading as the comparison chart (expression_mentions, the place or its
    tissue / cell types), so a count in the chart and this list agree; then ZFIN's annotations of that place."""
    asked_genes = _genes(text, genes) or request["genes"]
    types = _types(text)
    conditions = [label for label in _conditions(text)]
    papers = found.get("papers") or []
    hits = []
    if types:
        places = set().union(*(same_place(tuple(owner)) for owner in types))
        sub_request = dict(request, genes=asked_genes)
        by_paper = {}
        for item in expression_mentions(papers, sub_request, texts):
            if item["owner"][1] in places:
                entry = by_paper.setdefault(item["paper"], [])
                mark = {"pos": T("{0} · 说有表达", item["where"]), "neg": T("{0} · 说没有表达", item["where"]),
                        "role": T("{0} · 研究了它在这里的作用", item["where"])}[item["kind"]]
                if (mark, item["sentence"]) not in entry:
                    entry.append((mark, item["sentence"]))
        hits = [(index, matched[:3]) for index, matched in sorted(by_paper.items())]
    elif any(label in METHOD_USED for label in conditions):
        # 「Which studies use scRNA-seq?」: the papers that used it (title / abstract, or the Methods or the last
        # paragraph of the Introduction of the full texts read), whatever gene their sentences name
        labels = [label for label in conditions if label in METHOD_USED]
        for index, paper in enumerate(papers):
            found_in = [method_sentence(paper, label, (texts or {}).get(index)) for label in labels]
            if all(found_in):
                hits.append((index, list(dict.fromkeys(found_in))[:3]))
        method = "、".join(labels)
        read = len(texts or {})
        head = T("在上一次检索的 {0} 篇论文里，用了 {1} 的有 {2} 篇（看了标题、摘要，以及读到全文的 {3} 篇的方法和引言最后一段；只是提到的不算）：",
                 len(papers), method, len(hits), read)
        lines = [head]
        for index, matched in hits:
            paper = papers[index]
            lines.append(f"### {paper['title'].rstrip('.')} — {link_of(paper)}")
            first = paper["authors"].split(",")[0].strip().rstrip(".") if paper["authors"] else ""
            who = T("{0} 等", first) if first and "," in paper["authors"] else first
            lines.append(" · ".join(x for x in (who, paper["journal"], paper["year"]) if x))
            lines += [f"· “{sentence}” [[{where}]]" for where, sentence in matched]
        if not (found.get("checked") or {}).get("labels"):
            lines.append(T("没有全文的论文只看了摘要。想逐篇确认，可以重新搜，例如「用 {0} 研究 {1} 的论文」，会读全文的方法部分。",
                           method, " ".join(request["genes"]) or T("这个问题")))
        return "\n".join(lines), [index for index, _ in hits]
    else:
        gene_patterns = [_gene_pattern(g) for g in asked_genes]
        condition_patterns = [re.compile(pattern, re.I) for _, label, _, pattern in CONDITIONS if label in conditions]
        for index, paper in enumerate(papers):
            candidates = [(T("标题"), s) for s in sentences(paper["title"] + ". ")] + \
                [(where, s) for where, group in sources_of(paper, (texts or {}).get(index)) for s in group]
            matched = [(where, sentence) for where, sentence in candidates
                       if (not gene_patterns or any(p.search(sentence) for p in gene_patterns))
                       and all(p.search(sentence) for p in condition_patterns)]
            if matched:
                hits.append((index, matched[:3]))
    focus = " + ".join(asked_genes + [n for _, n in types] + conditions)
    head = (T("在上一次检索的 {0} 篇论文里，提到 {1} 和 {2} 的有 {3} 篇（和对照图里的「文献」是同一套判断）：", len(papers),
              " + ".join(asked_genes), _sep().join(n for _, n in types), len(hits)) if types else
            T("在上一次检索的 {0} 篇论文里，有句子同时提到 {1} 的有 {2} 篇：", len(papers), focus, len(hits)))
    lines = [head]
    for index, matched in hits:
        paper = papers[index]
        # the paper's title as a bold heading with its link, then what it says underneath
        lines.append(f"### {paper['title'].rstrip('.')} — {link_of(paper)}")
        first = paper["authors"].split(",")[0].strip().rstrip(".") if paper["authors"] else ""
        who = T("{0} 等", first) if first and "," in paper["authors"] else first
        lines.append(" · ".join(x for x in (who, paper["journal"], paper["year"]) if x))
        lines += [f"· “{sentence}” [[{where}]]" for where, sentence in matched]
    if not hits:
        lines.append(T("这次检索的论文里没有。看了标题、摘要和读到的全文。"))
    if types and zfin:                             # ZFIN's curated annotations of the same place
        from zmap_zfin import anatomy, zmap_cells

        places = set().union(*(same_place(tuple(owner)) for owner in types))
        rows = [row for row in zfin if any(name in places for _, name in zmap_cells([row]))]
        if rows:
            lines.append(T("### ZFIN 的注释（{0} 条，来自 {1} 篇论文）", len(rows), len({r["publication"] for r in rows})))
            seen = set()
            for row in rows:
                key = (anatomy(row), row["start"], row["end"], row["publication"])
                if key in seen:
                    continue
                seen.add(key)
                lines.append(f"· {anatomy(row)} — {row['start']} → {row['end']}, {row['assay']}, "
                             f"[{row['publication']}](https://zfin.org/{row['publication']})")
    return "\n".join(lines), [index for index, _ in hits]


def paper_detail(found, n):
    papers = found.get("papers") or []
    if not 1 <= n <= len(papers):
        return T("这次检索只有 {0} 篇论文。", len(papers))
    paper = papers[n - 1]
    lines = [T("第 {0} 篇：{1}", n, paper["title"]),
             " · ".join(x for x in (paper["authors"], paper["journal"], paper["year"]) if x),
             link_of(paper) + (T("（开放获取，可读全文）") if paper.get("open_access") else ""),
             ""]
    if paper.get("preprint"):
        lines.insert(1, T("（预印本，还没有经过同行评审）"))
    lines.append(T("摘要：{0}", paper["abstract"]) if paper["abstract"] else T("这篇在文献库里没有摘要，请点链接看原文。"))
    if paper.get("open_access") and paper.get("pmcid"):
        lines.append(T("可以接着问「这篇的图」，或「图 1 讲了什么」（图和结果部分引用它的原句）。"))
    return "\n".join(lines)


def topic(request, found, comparison_facts, turn=0):
    from zmap_topics import Topic

    papers = found["papers"]
    reading = [T("这些是摘要里的原句和本机模型的概括，只覆盖检索到的 {0} 篇；没提到的不代表没有研究过。", len(papers))]
    if comparison_facts.get("agree"):
        reading.append(T("ZMAP 和文献一致的地方：{0}。", _sep().join(comparison_facts["agree"])))
    if comparison_facts.get("papers_only"):
        reading.append(T("文献摘要里有、但 ZMAP 里没有表达的：{0}，值得看原文的发育时间和实验条件。", _sep().join(comparison_facts["papers_only"][:3])))
    steps = [T("看某一篇的摘要：「第 1 篇讲了什么」。"), T("缩小范围：「只看 2015 年以后」「加上 RA」「去掉尾芽」。"),
             T("对照你的数据：选中上传文件后问「{0} 在我的数据里哪些细胞类型高」。", request["genes"][0] if request["genes"] else "cdx4")]
    return Topic("literature", T("文献检索：{0}", label(request)),
                 params=((T("检索式"), found["query"], found["source"]), (T("篇数"), str(len(papers)), "")),
                 terms=((r"预印本|preprint", T("预印本：还没有经过同行评审就公开的论文（如 bioRxiv），结论可能在正式发表时改变。")),
                        (r"开放获取|open\s+access", T("开放获取：全文免费公开，可以直接点链接读全文。")),
                        (r"pmid", T("PMID：PubMed 给每篇论文的编号，点链接可以在 PubMed 打开。"))),
                 reading=tuple(reading), steps=tuple(steps), turn=turn,
                 extra={"request": copy.deepcopy(request), "found": found})
