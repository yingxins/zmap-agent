"""Local embedding retrieval for read-only ZMAP query intents."""

from contextlib import contextmanager
from dataclasses import dataclass
from hashlib import sha256
from http.client import HTTPException
import json
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from threading import Lock
from zipfile import BadZipFile

import numpy as np

from zmap_metadata import (
    ANALYSIS, COUNT_SCOPE, EXTERNAL_DATA, FILE_COUNT_WORDS, GENE_REFERENCE, GENE_SET_FLAGS, JOINT_FLAGS,
    MT_SET_TERM, MetadataInput, NEGATED_FLAG, TABLE_NAME, ZMAP_NAME, current_upload, gene_set_keys, normalized,
)
from zmap_react_model import LocalModelError, RUNTIME, request_json, shared_server
from zmap_uploads import UploadError
from zmap_i18n import T


EMBEDDING_MODEL = RUNTIME / "Qwen3-Embedding-0.6B-Q8_0.gguf"
EMBEDDING_OPTIONS = ("--embedding", "--pooling", "last", "--ctx-size", "2048")
MODEL_SHA256 = "06507c7b42688469c4e7298b0a1e16deff06caf291cf0a5b278c308249c3e439"
INDEX_PATH = Path(__file__).resolve().parent / "cache" / "intent_vectors.npz"
INSTRUCTION = "Identify the read-only AnnData query intent. Distinguish the operation, counted entity, and scope."
DIMENSIONS = 1024
MIN_SIMILARITY = 0.85
MIN_MARGIN = 0.04
MODEL_LOCK = Lock()


@dataclass(frozen=True)
class Intent:
    label: str
    request: tuple[str, str] | None
    examples: tuple[str, ...]


INTENTS = {
    "cells": Intent("文件细胞数", ("cell_total", "现在有多少细胞"), (
        "这个文件一共有多少细胞", "这批数据的细胞总量", "这个表达矩阵的细胞规模有多大",
        "看看当前数据包含几颗细胞", "How many cells are in the uploaded dataset?", "total observations in this file",
    )),
    "genes": Intent("文件基因数", ("gene_total", "现在有多少基因"), (
        "这个文件一共有多少基因", "测序文件里面的基因总量", "这个基因面板的规模有多大",
        "这份数据的基因维度是多少", "how large is the gene panel in this file", "number of genes in the uploaded data",
    )),
    "features": Intent("文件特征数", ("feature_total", "现在有多少特征"), (
        "整个数据的特征维度多大", "一共有多少个特征条目", "特征轴的大小",
        "total feature count in the uploaded file", "how many feature records are stored in var",
    )),
    "samples": Intent("样本标签数", ("values", "obs 中样本的唯一值"), (
        "这份文件包括多少个不同样本", "这些细胞总共来自几份样本", "数据集中包含几种样本标签",
        "上传文件的样本标识有多少个", "样本标签的数量规模", "整份数据的样本标识总量",
        "number of distinct sample identifiers in this dataset",
        "how many samples were collected in total",
    )),
    "treatments": Intent("处理组数", ("values", "obs 中处理组的唯一值"), (
        "当前文件有多少个处理组", "这份数据包含几种实验处理", "样本共分成几个实验条件",
        "number of distinct treatments in the dataset", "how many different treatment groups are in this file",
    )),
    "species": Intent("物种", ("species", "物种是什么"), (
        "这份样本来自哪种生物", "查一下这些细胞的物种", "上传数据中动物的学名是什么",
        "which species are the cells from", "identify the annotated organism in the uploaded dataset",
    )),
    "hvg": Intent("高变基因数", ("metadata_count", "一共有多少高变基因"), (
        "一共有多少 hvg", "这个文件的高变基因集合的规模", "有多少基因被标记为高变",
        "the size of the highly variable gene list", "how many genes are tagged as HVG in var",
    )),
    "mt": Intent("线粒体基因数", ("metadata_count", "一共有多少线粒体基因"), (
        "var里标注了多少线粒体基因", "文件里面属于mt的基因总数", "这个线粒体基因集合的大小",
        "the number of mitochondrial genes in the dataset", "total features flagged as mitochondrial in var",
    )),
    "joint": Intent("MT 与 HVG 交集", ("flag_intersection", "同时是 mt 和 hvg 的基因"), (
        "有没有哪些基因又是mt又是hvg", "高变基因里找出线粒体基因", "线粒体基因当中哪些也被标记为高变",
        "把 MT 和 HVG 的共同成员列出来", "which genes belong to both mitochondrial and highly variable gene sets",
    )),
    "overlap": Intent("ZMAP 基因重叠", None, (
        "和zmap重叠多少", "这些基因在 ZMAP 里能对上几个", "拿当前的基因列表和ZMAP参考比一下有多少相同",
        "有多少个能在 ZMAP 的基因名录中找到", "how many genes match the ZMAP reference gene catalog",
    )),
    "normalized": Intent("上一字段的归一化值", ("gene_annotation", "norm"), (
        "刚才那个指标归一化后的数值给我看看", "标准化版本那个数字是多少", "我想看上一列的标准化版本",
        "可以也显示那个值的归一化版本吗", "give me the normalized version of the previous value",
    )),
}
EXAMPLES = tuple((key, text) for key, intent in INTENTS.items() for text in intent.examples)
INDEX_KEY = sha256(json.dumps((MODEL_SHA256, INSTRUCTION, EXAMPLES), ensure_ascii=False).encode()).hexdigest()

UNSUPPORTED = re.compile(
    r"提交|作业|报告|差异表达|启动子|轨迹|映射|投影|聚类|亚群|画图|绘图|气泡图|导出|"
    r"(?<![a-z0-9_])(?:c4|slurm|umap|zebrahub|plot|chart|report|cluster|pseudobulk)(?![a-z0-9_])"
)
RESTRICTED_SCOPE = re.compile(
    r"每(?:个|组|种)|各(?:组|类)|按|分组|分别|仅|只(?:看|数|要|算|统计)|排除|除外|去掉|筛选|过滤|质控|检出|"
    r"细胞类型|细胞群|阶段|批次|\d+\s*hpf|(?:组|样本)\s*(?:里|中|内)|"
    r"(?<![a-z0-9_])(?:wt|ra|only|each|per|where|by|excluding|within|among|filtered|expressed|detected)(?![a-z0-9_])"
)
MATRIX_SCOPE = re.compile(r"(?:这(?:个|份|张)|当前|该)\s*(?:表达)?矩阵(?:里(?:面)?|中|的)?|\bin (?:this|the) (?:expression )?matrix\b")
COUNT_LANGUAGE = re.compile(r"多少|多大|几(?:个|类|颗|条|份|种)|数量|总[量数]|规模|维[度数]|大小|\b(?:counts?|number|how many|how large|size|total|dimensions?)\b")
GLOBAL_SCOPE = re.compile(r"(?:全部|全量|所有)\s*基因|全文件|全数据集|整(?:个|份)\s*(?:文件|数据(?:集)?)|\b(?:all genes|(?:whole|entire) (?:file|dataset))\b")
REFERENCED_SET = re.compile(r"刚才(?:那|的|筛出)|上(?:一轮|一组|面)|(?:这|那)(?:一)?组|这些基因|它们|\b(?:these genes|that set|that list|same subset)\b")
NORMALIZE_TERM = re.compile(r"归一|标准化|(?<![a-z0-9_])norm(?:ali[sz](?:ed|ation|e))?(?![a-z0-9_])")
NORM_QUESTION = re.compile(r"(?:^(?:norm(?:ali[sz]ed)?|归一化|标准化)[\s?？。!！]*$|刚才|上(?:一|个)|那个|它的?|多少|(?:数|原始)值|版本|字段|\b(?:it|its|previous|last|value|version)\b)")
OVERLAP_TERM = re.compile(r"对上|配上|匹配|重叠|重合|覆盖|交集|找得到|找到|收录|能在|\b(?:overlap|match|shared|intersection|present|found)\b")
NESTED_FLAGS = re.compile(r"基因(?:当?中|里面?|内)|共同|都属于|\b(?:also|in common)\b")
SCOPE_QUALIFIER = re.compile(
    r"(?<![a-z0-9_])(?:in|from)\s+(?!(?:the\s+(?:current\s+)?(?:file|dataset)|(?:this|our|my)\s+(?:file|dataset)|"
    r"(?:var|obs|zmap))\b)[a-z0-9_]+|[\w-]+组(?:\s*的)?\s*(?:细胞|基因|样本)|非\s*(?:hvg|mt)"
)
UNIQUE_FEATURE = re.compile(r"不同|去重|不重复|(?<![a-z0-9_])(?:unique|distinct)(?![a-z0-9_])")
COUNT_ENTITIES = {
    "cells": re.compile(r"细胞|观测(?:值|行|记录)|(?<![a-z0-9_])(?:(?:cellular )?observations?|cells?)(?![a-z0-9_])"),
    "genes": re.compile(r"基因|(?<![a-z0-9_])genes?(?![a-z0-9_])"),
    "features": re.compile(r"特征|(?<![a-z0-9_])features?(?![a-z0-9_])"),
    "samples": re.compile(r"样本|(?<![a-z0-9_])samples?(?![a-z0-9_])"),
    "treatments": re.compile(r"处理组|实验条件|实验处理|(?:不同|各种)处理|\btreatments?\b|\bconditions?\b"),
}
COUNT_FILLER = re.compile(
    r"想(?:知道|了解|看看?|查)|告诉我|请|帮我|看看|查查|(?:这(?:个|份|张|批)|现有|上传(?:的)?|原始|整个|整份)|"
    r"数据(?:集)?|文件|输入|矩阵|面板|轴|列表|集合|(?:被)?标(?:记|注)|标签|标识|编号|分成|包含|包括|种类|条目|记录|(?:呢|吗)|"
    r"(?<![a-z0-9_])(?:file|dataset|data|uploaded|input|expression matrix|matrix|panel|features axis|axis|list|set|entries|"
    r"records?|all|in|of|for|from|this|current|my|our|stored|tagged|flagged|marked|as|different|distinct|unique|groups?|"
    r"identifiers?|labels?|please|can|you|tell|me|show|give|h5ad|var|obs)(?![a-z0-9_])"
)


@dataclass(frozen=True)
class Match:
    key: str
    request: tuple[str, str]
    context: dict
    similarity: float
    margin: float


@contextmanager
def embedding_model(instruction=INSTRUCTION):
    """encode(texts) → unit vectors. instruction=None sends the texts as they are (the caller built the prompt)."""
    with shared_server(EMBEDDING_MODEL, label=T("向量匹配"), options=EMBEDDING_OPTIONS) as (port, key, alias):
        def encode(texts):
            result = request_json(port, key, "/v1/embeddings", 8, {
                "model": alias,
                "input": [f"Instruct: {instruction}\nQuery: {text}" if instruction else text for text in texts]
            })
            rows = sorted(result["data"], key=lambda row: row["index"])
            vectors = np.asarray([row["embedding"] for row in rows], dtype=np.float32)
            if vectors.shape != (len(texts), DIMENSIONS) or not np.isfinite(vectors).all():
                raise LocalModelError(T("嵌入模型返回了不可用的向量。"))
            lengths = np.linalg.norm(vectors, axis=1, keepdims=True)
            if not np.isfinite(lengths).all() or (lengths <= 0).any():
                raise LocalModelError(T("嵌入模型返回了不可用的向量长度。"))
            return vectors / lengths

        yield encode


def example_index(encode):
    try:
        with np.load(INDEX_PATH, allow_pickle=False) as cached:
            vectors = cached["vectors"]
            if (cached["key"].item() == INDEX_KEY and vectors.shape == (len(EXAMPLES), DIMENSIONS)
                    and np.isfinite(vectors).all()):
                return vectors
    except (OSError, TypeError, KeyError, ValueError, BadZipFile, EOFError):
        pass
    phrases = [text for _, text in EXAMPLES]
    vectors = np.concatenate([encode(phrases[i:i + 4]) for i in range(0, len(phrases), 4)])
    INDEX_PATH.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=INDEX_PATH.parent, delete=False) as stream:
        staged = Path(stream.name)
        try:
            np.savez_compressed(stream, key=INDEX_KEY, vectors=vectors)
            stream.close()
            staged.replace(INDEX_PATH)
        finally:
            staged.unlink(missing_ok=True)
    return vectors


def ranked_intents(vectors, query_vector):
    best = dict.fromkeys(INTENTS, -1.0)
    for (key, _), score in zip(EXAMPLES, vectors @ query_vector):
        best[key] = max(best[key], float(score))
    return sorted(best.items(), key=lambda item: item[1], reverse=True)


def unqualified_count(question, entity):
    remainder = entity.sub(" ", question)
    for pattern in (COUNT_SCOPE, MATRIX_SCOPE, COUNT_LANGUAGE, COUNT_FILLER, FILE_COUNT_WORDS):
        remainder = pattern.sub(" ", remainder)
    return not remainder.strip()


def semantic_request(intent, question, context):
    """Keep a similar example from silently choosing a different scope or quantity."""
    candidate = INTENTS[intent].request
    table = "obs" if intent in {"cells", "samples", "treatments", "species"} else "var"
    if set(TABLE_NAME.findall(question)) - {table}:
        return None
    if intent == "overlap":
        if not ZMAP_NAME.search(question) or not OVERLAP_TERM.search(question) or not COUNT_LANGUAGE.search(question):
            return None
        keys = gene_set_keys(question)
        if REFERENCED_SET.search(question) and not keys and not isinstance(context.get("gene_set"), list):
            return None
        if GLOBAL_SCOPE.search(question):
            question += " 整份数据"          # input for the metadata router, not shown to the user
        return "gene_overlap", question
    if intent == "normalized":
        if (context.get("table") == "var" and isinstance(context.get("gene"), str) and isinstance(context.get("column"), str)
                and NORMALIZE_TERM.search(question) and NORM_QUESTION.search(question)
                and not re.search(r"怎么|如何|为什么|方法|\b(?:how to|why)\b", question)):
            tokens = set(re.findall(r"[a-z][a-z0-9_.-]*", question))
            allowed = {"the", "it", "its", "can", "you", "give", "tell", "me", "norm", "normalization", "normalize",
                       "normalized", "normalised", "version", "value", "of", "what", "is", "that", "previous", "last", "var",
                       normalized(context["gene"]), normalized(context["column"])}
            if tokens <= allowed:
                return candidate
        return None

    if intent == "joint":
        if (not ZMAP_NAME.search(question) and set(gene_set_keys(question)) == {"mt", "hvg"}
                and (JOINT_FLAGS.search(question) or NESTED_FLAGS.search(question))):
            return candidate
        return None
    if ZMAP_NAME.search(question) or (REFERENCED_SET.search(question) and not GLOBAL_SCOPE.search(question)):
        return None
    if intent == "species":
        if not COUNT_ENTITIES["genes"].search(question) and re.search(r"物种|学名|种属|哪种生物|哪种动物|鱼种|\b(?:organism|species|scientific name)\b", question):
            return candidate
        return None
    if not COUNT_LANGUAGE.search(question):
        return None
    keys = gene_set_keys(question)
    if keys:
        if keys != [intent]:
            return None
        if intent == "mt":
            question = MT_SET_TERM.sub(" ", question) if not GENE_SET_FLAGS[intent][0].search(question) else question
        return candidate if unqualified_count(question, GENE_SET_FLAGS[intent][0]) else None
    entity = COUNT_ENTITIES.get(intent)
    if entity is None or not entity.search(question) or not unqualified_count(question, entity):
        return None
    if intent in {"cells", "genes", "features"} and UNIQUE_FEATURE.search(question):
        return None
    return candidate


def route(root, question, context):
    context = context if isinstance(context, dict) else {}
    question = normalized(question).replace("`", "")
    if not question or len(question) > 500 or UNSUPPORTED.search(question):
        return None
    try:
        _, file = current_upload(root, question, context)
    except (MetadataInput, OSError, UploadError):
        return None
    context = {**context, **file} if context.get("upload_id") == file["upload_id"] else file
    question = question.replace(normalized(file["name"]), " ")
    unqualified = MATRIX_SCOPE.sub(" ", COUNT_SCOPE.sub(" ", question))
    unqualified = re.sub(r"表达矩阵|\bexpression matrix\b", " ", unqualified)
    if (NEGATED_FLAG.search(unqualified) or RESTRICTED_SCOPE.search(unqualified) or SCOPE_QUALIFIER.search(unqualified)
            or re.search(r"\bcell\s+types?\b", unqualified) or ANALYSIS.search(unqualified)
            or (EXTERNAL_DATA.search(unqualified) and not ZMAP_NAME.search(unqualified))):
        return None
    candidates = {key: request for key in INTENTS if (request := semantic_request(key, question, context))}
    if not candidates:
        return None
    text = question
    if NORMALIZE_TERM.search(question) and context.get("column") and (GENE_REFERENCE.search(question) or NORM_QUESTION.search(question)):
        text += f"\n当前基因 {context.get('gene', '')}，上一字段 var.{context['column']}。"   # embedding input
    if not MODEL_LOCK.acquire(timeout=2):
        return None
    try:
        with embedding_model() as encode:
            ranking = ranked_intents(example_index(encode), encode([text])[0])
    except (LocalModelError, OSError, HTTPException, ValueError, KeyError, TypeError, IndexError):
        return None
    finally:
        MODEL_LOCK.release()
    key, score = ranking[0]
    margin = score - ranking[1][1]
    if score < MIN_SIMILARITY or margin < MIN_MARGIN:
        return None
    return Match(key, candidates[key], context, score, margin) if key in candidates else None


def warm_embedding():
    """Start the embedding server and make sure the intent index is cached."""
    with MODEL_LOCK, embedding_model() as encode:
        example_index(encode)


if __name__ == "__main__":
    with embedding_model() as encode:
        index = example_index(encode)
    print(f"Prepared {len(index)} local intent vectors.")
