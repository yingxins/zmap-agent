#!/usr/bin/env python3
"""Local conversational entrance to the installed C4 ZMAP workflows."""
import argparse
from collections import Counter
from contextlib import closing
import copy
import csv
from dataclasses import dataclass
import errno
from functools import lru_cache
import gzip
from hashlib import sha256
from http.client import HTTPConnection, HTTPException
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import shlex
import signal
import shutil
import subprocess
import sys
import tempfile
import time
from threading import Lock, Thread
import unicodedata
from urllib.parse import unquote
import webbrowser

from zmap_config import CONFIG
from zmap_metadata import (GENE_REFERENCE, MetadataInput, MetadataRouteMissing, answer_metadata, current_upload, metadata_request,
                           normalized, read_unique_table)
from zmap_uploads import UploadError, describe_dataset, list_saved_datasets, receive_dataset, saved_dataset
from zmap_i18n import T, current, detect, polish, set_language

HERE = Path(__file__).resolve().parent
UPLOADS = HERE / "uploads"
REGISTRY = Path(CONFIG["registry_dir"])
C4_DIR = CONFIG["c4_dir"]
DEFAULT_PORT = CONFIG["port"]
LOG_PATH = HERE / "logs" / "dialog_log.jsonl"
LOG_LOCK = Lock()
FEEDBACK_PATH = HERE / "logs" / "feedback.jsonl"


def earlier_questions(recent, question, limit=5):
    """The questions asked just before ``question`` in this conversation (newest last)."""
    asked = [entry.get("question") for entry in recent if entry.get("question")]
    for index in range(len(asked) - 1, -1, -1):
        if asked[index] == question:
            return asked[max(0, index - limit):index]
    return asked[-limit:]
RUN_ID = re.compile(r"\b(?:atlas-)?[0-9a-f]{24}\b", re.I)
REMOTE_PYTHON = CONFIG["remote_python"]

CELL_ALIASES = {
    "neural_crest": ("神经嵴", "神经脊"),
    "spinal_cord": ("脊髓",),
    "somites": ("体节",),
    "hindbrain": ("后脑", "菱脑"),
    "endoderm": ("内胚层",),
    "epidermis": ("表皮",),
    "notochord": ("脊索",),
    "floor_plate": ("底板",),
}
HOURS = {"十": 10, "十二": 12, "十四": 14, "十六": 16, "十九": 19, "二十四": 24}
SKIP_WORDS = {
    "rna", "atac", "p32", "p33", "pdf", "zmap", "atlas", "hpf",
    "gene", "report", "trajectory", "expression", "in", "for", "at",
    "show", "plot", "of", "stage", "please", "the", "and", "compare",
    "yes", "no", "what", "does", "that", "mean", "all", "rna-atac", "umap", "c4", "dotplot",
}
WORKFLOWS = {
    "submit": "RNA–ATAC 轨迹",
    "gene-report": "基因报告",
    "project": "参考映射",
}
EXPRESSION = re.compile(r"表达(?!\s*矩阵)|\bexpress(?:es|ed|ion|ing)?\b(?!\s+matrix)|\brna levels?\b|\btpm\b", re.I)
ATLAS_SOURCE = re.compile(r"(?<![a-z0-9_])zmap(?![a-z0-9_])|reference atlas|参考图谱", re.I)
P32_SOURCE = re.compile(r"zebrahub|(?<![a-z0-9])p32(?![a-z0-9])", re.I)
PROMOTER = re.compile(r"启动子|可及性|峰值|峰坐标|\b(?:promoters?|accessibility|peaks?)\b", re.I)
PLOT = re.compile(r"画\s*(?:成?图|一下)|绘图|作图|\b(?:plot|graph|chart|visualize)\b", re.I)
SNAPSHOT = re.compile(r"\bc4\b|注册快照|原始\s*umi", re.I)
# 「把当前数据映射到 ZMAP」/ "project my dataset into ZMAP": the selected upload, sent to C4 if needed.
MAPPING = re.compile(
    r"映射|投影|(?:对齐|比对|整合|放|投|定位|锚定|嵌入|叠加)(?:一下)?(?:到|进|在|至|上).{0,12}(?:zmap|参考)|"
    r"(?:和|与|跟|把).{0,20}(?:zmap|参考图谱).{0,6}(?:对齐|整合)|"
    r"(?<![a-z])(?:reference|query)\s+(?:mapping|projection|alignment)|"
    r"(?<![a-z])(?:project(?:ion|ing|ed)?|map(?:ping|ped)?|align(?:ing|ment|ed)?|integrat(?:e|ion|ing)|anchor(?:ing)?|"
    r"overlay(?:ing)?|place|placing|embed(?:ding)?|register(?:ing)?|position(?:ing)?|put)\b.{0,40}?"
    r"\b(?:into|onto|to|on|with|against|in)\b.{0,20}?(?:zmap|reference|atlas)", re.I)
PORTAL = re.compile(r"官网|网站|网页|zmap\.pages\.dev", re.I)
QUANTITATIVE = re.compile(r"表达量|检出率|检出比例|(?:rna|表达)\s*均值|哪些细胞|哪种细胞|\bwhich cell\s*types?\b", re.I)
DISTRIBUTION = re.compile(r"分布|在哪(?:里|儿)|\bdistribution\b", re.I)
UPLOADED_SCOPE = re.compile(
    r"(?<![a-z0-9_])(?:obs|var|h5ad|rds)(?![a-z0-9_])|"
    r"上传(?:的)?\s*(?:数据|文件)|(?:当前|这份|我的|本地)(?:的)?\s*(?:数据|文件)|"
    r"\b(?:uploaded|my|our|current|this)\s+(?:data(?:set)?|file)\b", re.I
)
GROUPED_EXPRESSION = re.compile(r"细胞类型|(?:哪些|哪种|每种)细胞|组织|发育阶段|\d+\s*hpf|\b(?:which cells?|cell types?|tissues?)\b", re.I)
VIEWS = {
    "umap": re.compile(r"umap|feature\s*plot|在\s*zmap.{0,24}表达图", re.I),
    "official": re.compile(r"(?:官网|网站|原版).{0,10}(?:气泡图|dotplot)|(?:气泡图|dotplot).{0,10}(?:官网|原版)", re.I),
    "groups": re.compile(r"气泡图|分组图|按细胞类型画|\bdot\s*plot\b", re.I),
}
PUBLIC_FILES = {
    "/visualizations.css": ("visualizations.css", "text/css; charset=utf-8"),
    "/visualizations.js": ("visualizations.js", "text/javascript; charset=utf-8"),
    "/ui_i18n.js": ("ui_i18n.js", "text/javascript; charset=utf-8"),
    "/plotly.js": ("plotly-strict.min.js", "text/javascript; charset=utf-8"),
    "/cdx4_zmap_explorer.html": ("cdx4_zmap_explorer.html", "text/html; charset=utf-8"),
    "/tent5ba_zmap_explorer.html": ("tent5ba_zmap_explorer.html", "text/html; charset=utf-8"),
}


class InputNeeded(Exception):
    pass


class NoMatchingWorkflow(InputNeeded):
    pass


class GeneNeeded(InputNeeded):
    """The reference router would ask which gene — a sign the rules did not understand the request."""


SENT = object()   # a fallback that already sent its own reply


class C4Error(Exception):
    pass


@lru_cache(maxsize=1)
def load_indexes():
    # The ZMAP registry tables are not part of the repository: without them the agent still answers questions
    # about uploaded files, it just doesn't know the reference's gene and cell-type names.
    genes, cell_types = {}, set()
    gene_table = REGISTRY / "derived/genes.GRCz11.Ensembl99.tsv.gz"
    if gene_table.is_file():
        with gzip.open(gene_table, "rt", encoding="utf-8") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                for key in ("gene_symbol", "gene_id", "gene_id_versioned"):
                    name = row[key]
                    if name:
                        genes.setdefault(name.casefold(), name)
    else:
        print(f"note: {gene_table} not found; ZMAP gene names are unknown", file=sys.stderr)
    groups = REGISTRY / "derived/p6_cis_2238817/groups.tsv"
    if groups.is_file():
        with groups.open(encoding="utf-8") as stream:
            cell_types = {row["cell_type"] for row in csv.DictReader(stream, delimiter="\t")}
    aliases = {}
    for cell_type in sorted(cell_types):
        aliases[cell_type.casefold()] = cell_type
        aliases[cell_type.casefold().replace("_", " ")] = cell_type
    for cell_type, names in CELL_ALIASES.items():
        aliases.update((name, cell_type) for name in names)
    cache = HERE / "cache" / "portal"
    if (cache / "reference.json").is_file():
        reference = json.loads((cache / "reference.json").read_text(encoding="utf-8"))
        for label in reference["cell_types"]:
            aliases.setdefault(label.casefold(), label)
            aliases.setdefault(label.casefold().replace("_", " "), label)
    if (cache / "tracks.json").is_file():
        tracks = json.loads((cache / "tracks.json").read_text(encoding="utf-8"))
        for symbol, path in tracks.items():
            if path.startswith("genes/"):
                genes.setdefault(symbol.casefold(), symbol)
    return genes, sorted(aliases.items(), key=lambda entry: -len(entry[0]))


def extract_cell_type(text, aliases):
    found = set()
    for name, cell_type in aliases:
        pattern = rf"(?<![A-Za-z0-9_]){re.escape(name)}(?![A-Za-z0-9_])"
        text, matches = re.subn(pattern, " ", text, flags=re.I)
        if matches:
            found.add(cell_type)
    if len(found) > 1:
        raise InputNeeded(T("请先指定一个细胞类型。"))
    return next(iter(found), None), text


def extract_gene(text, genes):
    text = re.sub(r"\b([A-Za-z]{2,7})\s+(\d+)\s*([A-Za-z]?)\b", r"\1\2\3", text)
    tokens = [token.casefold().rstrip(".:") for token in re.findall(r"[A-Za-z][A-Za-z0-9_.:-]*", text)]
    found = {genes[token] for token in tokens if token in genes and token not in SKIP_WORDS}
    if len(found) > 1:
        raise InputNeeded(T("这句话里识别出了多个基因，请先说一个基因。"))
    return next(iter(found), None)


def extract_stages(text):
    stages = []
    for match in re.finditer(r"(\d+(?:\.\d+)?|[一二三四五六七八九十]+)\s*(?:hpf|小时)", text, re.I):
        hour = match[1]
        if hour in HOURS:
            hour = str(HOURS[hour])
        if re.fullmatch(r"\d+(?:\.\d+)?", hour):
            stage = f"{float(hour):g}hpf"
            if stage not in stages:
                stages.append(stage)
    return stages


def extract_input(text):
    path = re.search(r'"(/c4/[^"]+\.(?:h5ad|rds(?:\.gz)?))"|(/c4/[^\s，。；"<>]+\.(?:h5ad|rds(?:\.gz)?))',
                     text, re.I)
    if path:
        parsed = PurePosixPath(path[1] or path[2])
        if ".." in parsed.parts:
            raise InputNeeded(T("请使用 C4 上的完整文件路径，路径中无需使用 ..。"))
        return str(parsed)


def use_assay_route(message, metadata, uploaded_gene_followup=False):
    text = unicodedata.normalize("NFKC", message)
    if metadata and metadata[0] in {"gene_overlap", "flag_intersection"}:
        return False
    reference = ATLAS_SOURCE.search(text) or PORTAL.search(text) or P32_SOURCE.search(text)
    assay = EXPRESSION.search(text) or PROMOTER.search(text) or any(view.search(text) for view in VIEWS.values())
    if UPLOADED_SCOPE.search(text):
        local_operation = metadata and metadata[0] not in {"gene", "gene_annotation", "gene_expression"}
        return bool(reference and not local_operation and (assay or DISTRIBUTION.search(text)))
    if (not reference and uploaded_gene_followup and metadata and metadata[0] == "gene_expression"
            and GENE_REFERENCE.search(text.casefold())):
        return False
    return bool(reference or assay)


class Dialog:
    def __init__(self):
        self.lock = Lock()               # this conversation's C4 calls (other conversations never wait on it)
        self.background = {}             # run id → {"state": "submitting" | "done", "answer", "status"} (zmap_dialog.submit_in_background)
        self.genes, self.aliases = load_indexes()
        self.draft = {}
        self.plan = None
        self.run_id = None
        self.plots = {}
        self.plot_summary = ""
        self.plot_run_id = None
        self.atlas_request = None
        self.language = None             # reply language of this dialog (zh / en), from its questions
        self.pending_source = None       # question waiting for 「上传数据还是 ZMAP」
        self.topic_turns = 0             # questions in this dialog that passed the scope gate
        self.pending_batch = None        # (context, question) waiting for the scIB metric menu answer
        self.pending_batch_label = None  # {context, text, groups, spec} waiting for 「用哪一列当细胞类型」
        self.pending_batch_keep = 0      # how many unrelated messages the scIB menu stays open for
        self.batch_plan = None           # the last scIB plan: {context, text, groups, overrides, spec, turn}
        self.pending_batch_amend = None  # (plan, column) waiting for 「当批次列还是细胞类型列」
        self.recent = []                 # the last few answered questions here: {question, route, reply}
        self.turn_no = 0                 # zmap_memory: questions asked in the last turns, reopened by a late answer
        self.asked_questions = []
        self.pending_which = None        # (candidates, message) waiting for 「是在回答哪个问题」
        self.recalled = None
        self.before_turn = None
        self.last_batch = None           # the last scIB result here: {data, spec, name}, for 「还需要做什么」
        self.topic = None                # zmap_topics.Topic: what the last answer was about, for follow-ups
        self.topics = []                 # earlier topics, for 「回到刚才的…」 (zmap_segment)
        self.segment = ("unsure", "")    # this message: answer / follow / new / unsure (zmap_segment)
        self.last_at = time.time()
        self.pending_label_column = None # {question, label, columns} waiting for 「你指的是哪一列」
        self.source_pref = None          # the answer, remembered for this dialog
        self.annotations = {}            # annot-… / dbl-… run id → {path, file, args, uploaded} (C4 jobs on an upload)
        self.pending_doublets = None     # upload waiting for 「用哪种方法算双细胞」
        self.pending_embedding = None    # (upload, plan) waiting for 「已有 X_pca，要重新生成吗」
        self.pending_plot = None         # (upload, question, plan) waiting for 「画现有的，还是重新生成」
        self.pending_params = None       # (upload, plan) waiting for 「确认参数」 before computing PCA/UMAP
        self.pending_harmony = None      # (upload, plan) waiting for 「确认」 before Harmony (zmap_harmony)
        self.pending_save = None         # {upload_id, name, original}: a computed file waiting for 「保存/不保存」
        self.pending_differential = None  # (context, plan) waiting for 「确认」 before DE / DA (zmap_differential)
        self.pending_preprocess = None   # (context, plan) waiting for 「确认」 before preprocessing (zmap_preprocess)
        self.pending_enrichment = None   # an enrichment plan waiting for 「确认」 (zmap_enrich)
        self.last_de = None              # the last DE table: {csv, label, method, file}, the input of 「做 KEGG 富集」
        self.pending_literature = None   # a literature request waiting for 「确认」 before it is sent (zmap_literature)
        self.literature_last = None      # the last literature search: {request, found}, for 「第 3 篇讲了什么」
        self.plot_preference = {}        # upload id → "existing" once the user chose to plot what the file has
        self.recent_plot_choice = None   # the 「画现有的」 choice just made, so a following 「2」 can switch to recomputing
        self.pending_intent = None       # (card keys, question) waiting for 「你是想……吗」

    def has_pending(self):
        """A question of ours is waiting for its answer (「1」「是」 …): the next message is that answer."""
        from zmap_questions import blocking

        return blocking(self)

    def waiting_for(self, text):
        """This message answers (or may answer) a question we asked (zmap_questions): never refuse it."""
        from zmap_questions import waiting_for

        if waiting_for(self, text) or self.amends_batch_plan(text):
            return True
        from zmap_topics import current as current_topic, may_follow

        topic = current_topic(self)
        if topic is not None and self.segment[0] == "follow":
            return True                                               # zmap_segment: a follow-up on it
        return may_follow(topic, normalized(text))                    # perhaps about the last answer

    def amends_batch_plan(self, text):
        """Right after a scIB plan, 「1 2 3」 picks other metrics and a column name changes a column of the plan."""
        return self.batch_amendment(text) is not None

    def batch_amendment(self, text):
        """('metrics', numbers) / ('column', column) when this message changes the last scIB plan, else None."""
        plan = self.batch_plan
        if not plan or self.turn_no - plan["turn"] > 5 or len(text.strip()) > 30 or self.has_pending():
            return None
        from zmap_batch import EXPLAIN, choice_in, label_answer

        if EXPLAIN.search(normalized(text)):
            return None                      # 「cLISI 是什么意思」 asks about the plan, it does not change it
        numbers = choice_in(text) if re.fullmatch(r"[\d\s,，、+和and]+|推荐|全选|all|recommended", text.strip(), re.I) else None
        if numbers:
            return "metrics", numbers
        if re.fullmatch(r"[\d\s,，、+]+", text.strip()):
            return None
        answer = label_answer(text, plan["spec"])
        return ("column", answer[1]) if answer and answer[0] in ("batch", "label") else None

    def interpret(self, raw_text, view=None, gene_hint=None):
        text = unicodedata.normalize("NFKC", raw_text).strip()
        lower = text.casefold()
        if re.search(r"差异表达|富集|因果|调控|pseudobulk|differential expression", lower):
            raise InputNeeded(T("这个入口可以运行轨迹、基因报告和参考映射。这个研究问题需要另一个分析流程。"))
        job = RUN_ID.search(lower)
        if job or re.search(r"查.*(状态|任务|结果)|作业状态|^(结果|状态)$", lower):
            self.run_id = job[0].lower() if job else self.run_id
            if not self.run_id:
                raise InputNeeded(T("请说出要查的任务编号。"))
            kind = "result" if "结果" in text or "result" in lower else "status"
            return kind, [kind, self.run_id]
        if view is None and re.search(r"发育曲线|时间曲线|\btime[ -]+(?:series|trend)\b", lower):
            raise InputNeeded(T("ZMAP 表达可以通过「表达 UMAP」或「官网气泡图」查看。"))

        draft = dict(self.draft)
        path = extract_input(text)
        mapping = path or re.search(r"映射|投影|reference mapping|\bproject\b", lower)
        if mapping:
            draft = draft if draft.get("workflow") == "project" else {}
            draft["workflow"] = "project"
            if path:
                draft["input"] = path
            self.draft = draft
            if not draft.get("input"):
                raise InputNeeded(T("请给出数据文件在 C4 上的完整路径，例如 /c4/.../query.h5ad。"))
            argv = ["project", "--input", draft["input"]]
            if re.search(r"(?:原始计数(?:在|是)|counts(?:-source)?\s*[:=]?)\s*x\b", lower):
                argv += ["--counts-source", "X"]
            spatial = re.search(r"\b(50p|75p|6somite)\b", lower)
            if spatial:
                argv += ["--spatial-stage", spatial[1]]
            return "preview", argv

        stages = extract_stages(lower)
        gene_text = re.sub(r"(\d+(?:\.\d+)?|[一二三四五六七八九十]+)\s*(?:hpf|小时)", " ", text, flags=re.I)
        cell_type, gene_text = extract_cell_type(gene_text, self.aliases)
        gene = extract_gene(gene_text, self.genes)
        known_hint = self.genes.get(gene_hint.casefold()) if isinstance(gene_hint, str) else None
        all_stages = re.search(r"所有阶段|全部阶段|all stages", lower)
        all_types = re.search(r"所有细胞类型|全部细胞类型|all cell\s*types", lower)
        previous = draft.get("workflow")
        chosen = self.table_route(lower, view, gene, cell_type, stages, all_stages, all_types, known_hint, draft,
                                  previous)
        if chosen[0] == "plot":
            return "plot", []
        if chosen[0] == "input":
            raise InputNeeded(chosen[1])
        workflow = chosen[1]

        if not (workflow or gene or cell_type or stages or all_stages or all_types):
            if view or PLOT.search(lower) or (self.plots and lower.strip("。.!！ ") in {"好", "可以", "要", "yes", "sure"}):
                return "plot", []
            if draft.get("gene"):
                raise NoMatchingWorkflow(T("可以接着说「画图」「只看 14 hpf」或「查启动子峰」。"))
            raise NoMatchingWorkflow(T("可以说「cdx4 在哪些细胞类型表达」，或「看 elavl3 在神经嵴的轨迹」。"))
        if previous == "project":
            draft = {}
            previous = None
        workflow = workflow or previous or "portal"
        if workflow == "portal" and not gene:
            gene = known_hint
        if workflow != previous and workflow in {"atlas", "portal", "expression", "promoter"}:
            draft.pop("cell_type", None)
        bare_gene = gene and len(re.sub(re.escape(gene), "", lower, flags=re.I).strip(" ，,。.?？呢吧")) <= 2
        if gene and gene != draft.get("gene") and not cell_type and (draft.get("gene") or not bare_gene):
            # 「cdx4 在 ZMAP 上的表达」 after a question about another gene, or about none: that question's cell type
            # is not this one's. A bare 「cdx4」 answering 「查哪个基因」 keeps it.
            draft.pop("stages", None)
            draft.pop("cell_type", None)
        if all_stages:
            draft.pop("stages", None)
        if all_types:
            draft.pop("cell_type", None)
        draft["workflow"] = workflow
        if gene:
            draft["gene"] = gene
        if cell_type:
            draft["cell_type"] = cell_type
        if stages:
            draft["stages"] = stages
        self.draft = draft

        if workflow in {"atlas", "portal", "expression", "promoter"}:
            if not draft.get("gene"):
                scope = T("在 ZMAP 参考图谱里") if workflow == "portal" else ""
                raise GeneNeeded(T("请告诉我想{0}查哪个基因，例如 cdx4。", scope))
            argv = ["--gene", draft["gene"]]
            if draft.get("cell_type"):
                argv += ["--cell-type", draft["cell_type"]]
            for stage in draft.get("stages", []):
                argv += ["--stage", stage]
            return workflow, argv

        missing = [label for field, label in (("gene", T("基因")), ("cell_type", T("细胞类型"))) if not draft.get(field)]
        if missing:
            raise InputNeeded(T("还需要") + T("和").join(missing) + T("。例如「elavl3 在神经嵴」。"))
        argv = [draft["workflow"], "--gene", draft["gene"], "--cell-type", draft["cell_type"]]
        if draft["workflow"] == "submit":
            for stage in draft.get("stages", []):
                argv += ["--stage", stage]
        elif stages:
            raise InputNeeded(T("基因报告覆盖预设阶段。要指定阶段，请说「查基因轨迹」，再说阶段。"))
        elif "pdf" in lower:
            argv += ["--pdf"]
        return "preview", argv

    def table_route(self, lower, view, gene, cell_type, stages, all_stages, all_types, known_hint, draft, previous):
        """Vocabulary + decision table (zmap_router); asks when cues conflict instead of taking the first match."""
        from zmap_router import read_cues, route_workflow

        slots = gene or cell_type or stages or all_stages or all_types
        if (view in {"umap", "official"} and previous == "portal" and view in self.plots and not slots
                and known_hint in (None, draft.get("gene"))):
            return ("plot",)
        cues = read_cues(lower, view, bool(gene))
        changed = bool(gene) or known_hint not in (None, draft.get("gene"))
        return route_workflow(cues, previous, gene_changed=changed)

    def ask(self, message, gene_hint=None):
        previous_workflow = self.draft.get("workflow")
        view = next((name for name, pattern in VIEWS.items() if pattern.search(message)), None)
        if view == "groups" and not (P32_SOURCE.search(message) or PROMOTER.search(message)):
            if previous_workflow not in {"expression", "promoter"} or ATLAS_SOURCE.search(message):
                view = "official"
        mode, args = self.interpret(message, view, gene_hint)
        if mode == "plot":
            return self.plot(view)
        if mode in {"status", "result"}:
            if self.run_id != self.plot_run_id:
                self.plots = {}
            return self.lookup(mode)
        self.plan = None
        self.plots = {}
        self.atlas_request = None
        preview_only = bool(re.search(r"(?:只|先)\s*预览|\bpreview\b", message, re.I))
        if mode in {"expression", "promoter"}:
            self.run_id = None
            return self.assay_reply(query_p32(args, mode), view)
        if mode == "portal":
            self.run_id = None
            return self.assay_reply(query_portal(assay_scope(args), include_umap=view == "umap"), view)
        if mode == "atlas":
            self.run_id = None
            data = call_atlas(args[:2] if preview_only else args[:2] + ["--submit"])
            self.run_id = data.get("run_id")
            self.atlas_request = (self.run_id, args, view)
            if data.get("state") == "planned":
                if not self.run_id or not re.fullmatch(r"atlas-[0-9a-f]{24}", self.run_id):
                    raise C4Error(T("C4 没有返回有效的 ZMAP RNA 作业编号。"))
                token = secrets.token_urlsafe(18)
                self.plan = (token, args, self.run_id)
                return {"message": T("已找到 ZMAP reference 中的基因。点击「运行此计划」计算 RNA 表达。")
                                   + describe(args), "data": data, "run_id": self.run_id, "submit_token": token}
            reply = self.atlas_reply(data)
            if previous_workflow == "promoter" and ATLAS_SOURCE.search(message):
                reply["message"] = T("启动子 ATAC 来自 Zebrahub 配对多组学。") + reply["message"]
            return reply
        result = call_c4(args + ["--dry-run"])
        self.run_id = result.get("run_id") or self.run_id
        label = WORKFLOWS[args[0]]
        if result.get("state") == "blocked":
            return {"message": result.get("message", T("C4 返回了缺少输入的提示。")),
                    "data": result, "run_id": self.run_id}
        if result.get("state") != "planned" or not RUN_ID.fullmatch(result.get("run_id", "")):
            raise C4Error(T("C4 没有返回可提交的运行计划。"))
        token = secrets.token_urlsafe(18)
        self.plan = (token, args, self.run_id)
        if not preview_only:
            return self.submit(token)
        selected = describe(args)
        return {"message": T("已验证{0}计划。{1}", label, selected), "data": result,
                "run_id": self.run_id, "submit_token": token}

    def submit(self, token):
        if not self.plan or not token.isascii() or not secrets.compare_digest(token, self.plan[0]):
            raise InputNeeded(T("请先预览要运行的任务。"))
        _, args, run_id = self.plan
        self.plan = None
        self.run_id = run_id
        try:
            if run_id.startswith(("annot-", "dbl-", "emb-", "bat-", "dif-", "pre-")):
                return self.annotation_submit(run_id, args)
            if run_id.startswith("atlas-"):
                return self.atlas_reply(call_atlas(args[:2] + ["--submit"]))
            result = call_c4(args)
        except C4Error as exc:
            raise C4Error(T("{0} 可先查任务状态 {1}。", exc, run_id)) from exc
        self.run_id = result.get("run_id") or run_id
        return {"message": T("已收到 C4 返回的作业状态。"), "data": result, "run_id": self.run_id}

    def lookup(self, kind, view=None):
        if not self.run_id:
            raise InputNeeded(T("请先输入任务编号。"))
        if self.run_id.startswith(("annot-", "dbl-", "emb-", "bat-", "dif-", "pre-")):
            if self.plan and self.plan[2] == self.run_id:
                return {"message": T("点击「运行此计划」后才会把文件传到 C4 并提交作业。"),
                        "run_id": self.run_id, "submit_token": self.plan[0]}
            return self.annotation_reply(call_annotate(["--fetch", self.run_id]))
        if self.run_id.startswith("atlas-"):
            if self.plan and self.plan[2] == self.run_id:
                return {"message": T("点击「运行此计划」后即可计算 ZMAP RNA 表达。"),
                        "run_id": self.run_id, "submit_token": self.plan[0]}
            return self.atlas_reply(call_atlas(["--run-id", self.run_id]), view)
        data = call_c4([kind, self.run_id])
        state = data.get("state", T("已返回"))
        reply = {"message": T("任务 {0} 的状态为 {1}。", self.run_id, state), "data": data, "run_id": self.run_id}
        if kind == "result" and state == "completed":
            try:
                reply["preview"] = read_result_preview(data, self.run_id)
            except C4Error as exc:
                reply["message"] += T(" 文本预览暂未读取：{0}", exc)
        return reply

    # ── 「用 ZMAP 注释这份数据」: zmap-tools label transfer on C4 ──
    def annotate(self, context, projection=False):
        from zmap_annotate import count_layer, plan_arguments

        try:
            path, file = current_upload(UPLOADS, "", context if isinstance(context, dict) else {})
        except MetadataInput as exc:
            raise InputNeeded(str(exc)) from exc
        if not file["name"].casefold().endswith(".h5ad"):
            raise InputNeeded(T("ZMAP 注释需要 H5AD 文件。"))
        layer, n_cells = count_layer(path)
        if layer is None:
            raise InputNeeded(T("ZMAP 注释需要原始计数（例如 layers/counts 或 layers/raw_nolog），这份文件里没有找到整数计数矩阵。"))
        args = plan_arguments(path, file, layer, CONFIG["zmap_tools_python"], CONFIG.get("annotate_partition") or "",
                              projection=projection)
        data = call_annotate(["--plan"] + args, timeout=150)
        self.plan, self.plots, self.atlas_request = None, {}, None
        self.run_id = data.get("run_id")
        if data.get("state") == "blocked" or not self.run_id or not re.fullmatch(r"annot-[0-9a-f]{24}", self.run_id):
            return {"message": data.get("message") or T("C4 没有返回可提交的注释计划。"), "data": data, "run_id": self.run_id}
        info = {"path": path, "file": file, "args": args, "uploaded": bool(data.get("uploaded")), "n_cells": n_cells,
                "layer": layer or "X", "projection": projection}
        info = self.annotations.setdefault(self.run_id, info)       # keep an earlier result of the same run
        if data.get("state") != "planned":
            return self.annotation_reply(data)
        token = secrets.token_urlsafe(18)
        self.plan = (token, info, self.run_id)
        size = path.stat().st_size / 1024 ** 2
        step = T("先把文件（{0:,.1f} MB）传到 C4，再", size) if not info["uploaded"] else ""
        intro = T("已准备好把 {0} 映射到 ZMAP（{1:,} 个细胞，计数来自 {2}）。点击「运行此计划」后会{3}在 C4 上提交 SLURM 作业：用 zmap-tools 自带的编码器和 ZMAP UMAP 模型算出每个细胞在 ZMAP UMAP 上的位置，同时用 baseline2 预测细胞类型、组织和发育时间。之后点「取结果」，结果会写进一份新的 h5ad，原文件不变。",
                  file["name"], n_cells, info["layer"], step) if projection else \
            T("已准备好用 ZMAP 注释 {0}（{1:,} 个细胞，计数来自 {2}）。点击「运行此计划」后会{3}在 C4 上提交 SLURM 作业：zmap-tools 的 baseline2 细胞类型和组织分类器，同时预测发育时间。之后点「取结果」，预测会写进一份新的 h5ad，原文件不变。",
              file["name"], n_cells, info["layer"], step)
        return {"message": intro,
                "data": data, "run_id": self.run_id, "submit_token": token}

    def annotation_submit(self, run_id, info):
        if not info["uploaded"]:
            seconds = 120 + info["path"].stat().st_size / (256 * 1024)        # allows ~0.25 MB/s
            received = call_annotate(["--receive", run_id], upload=info["path"], timeout=seconds)
            if received.get("sha256") != info["args"][1]:
                raise C4Error(T("C4 收到的文件校验值和本机不一致，请重试。"))
            info["uploaded"] = True
        return self.annotation_reply(call_annotate(["--submit", run_id] + info["args"], timeout=150))

    # ── 「算一下双细胞分数」: Scrublet / scDblFinder on C4, chosen by the user ──
    def doublets(self, context, methods):
        from zmap_annotate import plan_arguments
        from zmap_doublets import MIN_GENES, file_facts, plan_arguments as doublet_arguments

        try:
            path, file = current_upload(UPLOADS, "", context if isinstance(context, dict) else {})
        except MetadataInput as exc:
            raise InputNeeded(str(exc)) from exc
        if not file["name"].casefold().endswith(".h5ad"):
            raise InputNeeded(T("双细胞检测需要 H5AD 文件。"))
        layer, n_cells, n_genes, sample_key = file_facts(path)
        if n_genes < MIN_GENES:
            return {"message": T("{0} 只有 {1:,} 个基因，像是靶向测序或空间转录组（如 MERFISH）。Scrublet 和 scDblFinder 都是为全转录组单细胞数据设计的，在这么少的基因上结果不可靠；空间数据里的“双细胞”主要来自细胞分割错误，更适合用分割质量指标（细胞面积、转录本数等）来筛。",
                                  file["name"], n_genes)}
        if layer is None:
            raise InputNeeded(T("双细胞检测需要原始计数（例如 layers/counts 或 layers/raw_nolog），这份文件里没有找到整数计数矩阵。"))
        base = plan_arguments(path, file, layer, CONFIG["zmap_tools_python"], CONFIG.get("annotate_partition") or "")
        args = doublet_arguments(base, methods, sample_key, CONFIG["doublet_rscript"])
        data = call_annotate(["--plan"] + args, timeout=200)
        self.plan, self.plots, self.atlas_request = None, {}, None
        self.run_id = data.get("run_id")
        if data.get("state") == "blocked" or not self.run_id or not re.fullmatch(r"dbl-[0-9a-f]{24}", self.run_id):
            return {"message": data.get("message") or T("C4 没有返回可提交的计划。"), "data": data, "run_id": self.run_id}
        info = self.annotations.setdefault(self.run_id, {"path": path, "file": file, "args": args,
                                                         "uploaded": bool(data.get("uploaded")), "n_cells": n_cells,
                                                         "layer": layer or "X", "sample_key": sample_key})
        if data.get("state") != "planned":
            return self.annotation_reply(data)
        token = secrets.token_urlsafe(18)
        self.plan = (token, info, self.run_id)
        names = T(" 和 ").join({"scrublet": "Scrublet", "scdblfinder": "scDblFinder"}[m] for m in methods)
        step = T("先把文件（{0:,.1f} MB）传到 C4，再", path.stat().st_size / 1024 ** 2) if not info["uploaded"] else ""
        by = T("按 obs.{0} 分样本计算", sample_key) if sample_key else T("文件里没有样本列，整份数据一起计算")
        from zmap_pitfalls import block, doublets as doublet_pitfalls

        warnings = block(doublet_pitfalls(sample_key))
        return {"message": T("已准备好用 {0} 计算 {1} 的双细胞分数（{2:,} 个细胞，计数来自 {3}，{4}）。点击「运行此计划」后会{5}在 C4 上提交作业。之后点「取结果」，分数会写进一份新的 h5ad，原文件不变。",
                              names, file["name"], n_cells, info["layer"], by, step) + ("\n" + warnings if warnings else ""),
                "data": data, "run_id": self.run_id, "submit_token": token}

    def batch_job(self, context, text, groups=None, overrides=None):
        """scIB metrics with scib-metrics on C4 for the selected upload."""
        from zmap_annotate import plan_arguments
        from zmap_batch import choose, plan_text

        try:
            path, file = current_upload(UPLOADS, "", context if isinstance(context, dict) else {})
        except MetadataInput as exc:
            raise InputNeeded(str(exc)) from exc
        if not file["name"].casefold().endswith(".h5ad"):
            raise InputNeeded(T("批次效应评估需要 H5AD 文件。"))
        try:
            spec = choose(path, text, overrides)
        except ValueError as exc:
            raise InputNeeded(str(exc)) from exc
        if not spec["batch_key"]:
            raise InputNeeded(T("没有找到批次列（batch 或 sample 一类的列）。请说明用哪一列，例如「批次用 {0}」。可选的分类列：{1}",
                                (spec["categories"] or ["sample"])[0], "、".join(spec["categories"][:12]) or T("无")))
        if spec["batches"] < 2:
            raise InputNeeded(T("obs.{0} 只有一个取值，无法评估批次效应。", spec["batch_key"]))
        groups = list(groups or ["ilisi", "kbet", "scib_batch", "bio", "aggregate", "pcr"])
        if not spec["label_key"] and set(groups) & {"scib_batch", "bio", "aggregate"}:
            from zmap_batch import label_prompt

            # Ask, and keep the question open: the next message is the column (or 「0」 to skip those metrics).
            self.pending_batch_label = {"context": context, "text": text, "groups": groups, "spec": spec}
            return {"message": label_prompt(spec, groups), "routing": {"method": "batch_label"}}
        job = {key: spec.get(key) for key in ("batch_key", "label_key", "embeddings", "reference", "matrix_kind")}
        job["label_key"] = job["label_key"] or ""
        job["max_cells"] = 100_000
        job["metrics"] = sorted(groups)
        base = plan_arguments(path, file, spec["count_layer"], CONFIG["scib_python"], CONFIG.get("annotate_partition") or "")
        args = base + ["--analysis", "batch", "--batch", json.dumps(job, sort_keys=True)]
        # Remembered before C4 answers: 「1 2 3」 or a column name right after this still changes the plan, and
        # 「参数是什么」「PCR comparison 是什么」 are answered from it.
        self.batch_plan = {"context": context, "text": text, "groups": groups, "overrides": dict(overrides or {}),
                           "spec": spec, "turn": self.turn_no}
        from zmap_topics import batch_plan as batch_plan_topic

        topic = self.topic = batch_plan_topic(spec, groups, file["name"], self.turn_no)   # even if C4 then fails
        data = call_annotate(["--plan"] + args, timeout=200)
        self.plan, self.plots, self.atlas_request = None, {}, None
        self.run_id = data.get("run_id")
        if data.get("state") == "blocked" or not self.run_id or not re.fullmatch(r"bat-[0-9a-f]{24}", self.run_id):
            message = data.get("message") or T("C4 没有返回可提交的计划。")
            if CONFIG["scib_python"] in message or "无法加载" in message:
                # The environment simply isn't there yet: say only that, in the user's language, with the one command.
                message = T("C4 上还没有装 scib-metrics 的环境（{0}）。在终端运行下面这条命令装一个（只需一次，几分钟，不影响现有环境），"
                            "装好后再说一次「评估批次效应」：\n{1}", CONFIG["scib_python"],
                            scib_install_command())
            return {"message": message, "data": data, "run_id": self.run_id, "_topic": topic}
        info = self.annotations.setdefault(self.run_id, {"path": path, "file": file, "args": args, "n_cells": spec["n_cells"],
                                                         "uploaded": bool(data.get("uploaded")), "layer": spec["matrix"],
                                                         "spec": spec})
        if data.get("state") != "planned":
            return self.annotation_reply(data)
        token = secrets.token_urlsafe(18)
        self.plan = (token, info, self.run_id)
        return {"_topic": topic,
                "message": plan_text(spec, file["name"], info["uploaded"], path.stat().st_size / 1024 ** 2, groups),
                "data": data, "run_id": self.run_id, "submit_token": token}

    def preprocess_job(self, context, plan):
        """Normalize / log1p / HVG / scale statistics on C4 (scanpy, ZMAP-cpu); the new file is written here."""
        from zmap_annotate import plan_arguments
        from zmap_preprocess import NotPreprocess, count_layer_argument, job_spec

        try:
            path, file = current_upload(UPLOADS, "", context if isinstance(context, dict) else {})
            layer = count_layer_argument(plan)
        except (MetadataInput, NotPreprocess) as exc:
            raise InputNeeded(str(exc)) from exc
        base = plan_arguments(path, file, layer, CONFIG["zmap_tools_python"], CONFIG.get("annotate_partition") or "")
        args = base + ["--analysis", "preprocess", "--preprocess", json.dumps(job_spec(plan), sort_keys=True)]
        data = call_annotate(["--plan"] + args, timeout=200)
        self.plan, self.plots, self.atlas_request = None, {}, None
        self.run_id = data.get("run_id")
        if data.get("state") == "blocked" or not self.run_id or not re.fullmatch(r"pre-[0-9a-f]{24}", self.run_id):
            return {"message": data.get("message") or T("C4 没有返回可提交的计划。"), "data": data, "run_id": self.run_id}
        info = self.annotations.setdefault(self.run_id, {"path": path, "file": file, "args": args,
                                                         "n_cells": plan["state"]["n_cells"],
                                                         "uploaded": bool(data.get("uploaded")),
                                                         "layer": plan["counts_source"], "preprocess": plan})
        if data.get("state") != "planned":
            return self.annotation_reply(data)
        token = secrets.token_urlsafe(18)
        self.plan = (token, info, self.run_id)
        step = T("先把文件（{0:,.1f} MB）传到 C4，再", path.stat().st_size / 1024 ** 2) if not info["uploaded"] else ""
        return {"message": T("已准备好预处理 {0}（{1:,} 个细胞，原始计数 {2}）。点击「运行此计划」后会{3}在 C4 上提交作业，之后点「取结果」。",
                              file["name"], plan["state"]["n_cells"], plan["counts_source"], step),
                "data": data, "run_id": self.run_id, "submit_token": token}

    def preprocess_reply(self, data, run_id):
        """A finished preprocessing job: the new file (waiting for 「保存」), what is in it, the HVG plot."""
        import base64
        import io as _io

        import numpy as np
        from zmap_preprocess import NotPreprocess, hvg_chart, reply_lines, write_preprocessed

        info = self.annotations.get(run_id) or {}
        plan = info.get("preprocess")
        if not plan or not info.get("path"):
            raise InputNeeded(T("本机找不到这次预处理对应的上传文件或计划，请重新发起。"))
        done = info.get("result")
        if done is None:
            try:
                with np.load(_io.BytesIO(base64.b64decode(data["preprocess_npz_b64"])), allow_pickle=False) as npz:
                    arrays = {key: npz[key] for key in npz.files}
                upload_id, name, summary = write_preprocessed(UPLOADS, info["path"], arrays, data, plan, pending=True)
            except (NotPreprocess, OSError, ValueError, KeyError) as exc:
                raise InputNeeded(T("保存预处理结果失败：{0}。原文件没有改动。", exc)) from exc
            done = info["result"] = {"upload_id": upload_id, "name": name, "summary": summary,
                                     "chart": hvg_chart(name, arrays, [str(g) for g in arrays["gene_ids"]])
                                     if "hvg__means" in arrays else None}
        lines = reply_lines(done["name"], plan, data, done["summary"])
        from zmap_topics import preprocess as preprocess_topic, summary_block

        topic = preprocess_topic(plan, data, done["summary"], done["name"], self.turn_no)
        lines += summary_block(topic, readings=1, steps=2)
        from zmap_uploads import is_pending

        if is_pending(UPLOADS, done["upload_id"]):
            self.pending_save = {"upload_id": done["upload_id"], "name": done["name"],
                                 "original": {"upload_id": info["path"].parent.name, "name": info["path"].name}}
            lines += [T("要保存这个结果吗？"), T("· 保存：存为 {0}，之后在「已上传的数据」里能找到", done["name"]),
                      T("· 保存到原文件：直接写进 {0}，不另建新文件", info["path"].name),
                      T("· 不保存：丢掉，回到原来的 {0}", info["path"].name)]
        lines.append(T("来源 C4 · scanpy {0} · 作业 {1}", data.get("scanpy", "?"), run_id))
        reply = {"message": "\n".join(lines), "run_id": run_id, "routing": {"method": "c4", "workflow": "preprocess"},
                 "dataset_context": {"upload_id": done["upload_id"], "name": done["name"], "table": "var"},
                 "_topic": topic}
        if done.get("chart"):
            reply["chart"] = done["chart"]
        return reply

    def differential_job(self, context, plan):
        """Pseudobulk DE (PyDESeq2, edgeR) or DA (Milo, scCODA) on C4 for the selected upload."""
        from zmap_annotate import plan_arguments
        from zmap_differential import LABELS, job_spec

        try:
            path, file = current_upload(UPLOADS, "", context if isinstance(context, dict) else {})
        except MetadataInput as exc:
            raise InputNeeded(str(exc)) from exc
        if plan.get("kind") == "de":
            from zmap_de import job_spec as de_job_spec

            spec = de_job_spec(plan)
        else:
            spec = job_spec(plan)
        python = CONFIG.get("diff_python") or CONFIG["integrate_python"]
        base = plan_arguments(path, file, plan.get("count_layer") or "", python, CONFIG.get("annotate_partition") or "")
        args = base + ["--analysis", "differential", "--differential", json.dumps(spec, sort_keys=True)]
        if plan["method"] == "edger":
            args += ["--rscript", CONFIG.get("edger_rscript") or CONFIG["doublet_rscript"]]
        data = call_annotate(["--plan"] + args, timeout=200)
        self.plan, self.plots, self.atlas_request = None, {}, None
        self.run_id = data.get("run_id")
        if data.get("state") == "blocked" or not self.run_id or not re.fullmatch(r"dif-[0-9a-f]{24}", self.run_id):
            return {"message": data.get("message") or T("C4 没有返回可提交的计划。"), "data": data, "run_id": self.run_id}
        info = self.annotations.setdefault(self.run_id, {"path": path, "file": file, "args": args, "n_cells": plan["n_cells"],
                                                         "uploaded": bool(data.get("uploaded")),
                                                         "layer": plan.get("matrix") or "X", "differential": plan})
        if data.get("state") != "planned":
            return self.annotation_reply(data)
        token = secrets.token_urlsafe(18)
        self.plan = (token, info, self.run_id)
        step = T("先把文件（{0:,.1f} MB）传到 C4，再", path.stat().st_size / 1024 ** 2) if not info["uploaded"] else ""
        reference, test = plan["groups"]
        return {"message": T("已准备好用 {0} 比较 {1} 中 {2} 相对 {3}（{4:,} 个细胞）。点击「运行此计划」后会{5}在 C4 上提交作业，之后点「取结果」。",
                              LABELS[plan["method"]], file["name"], test, reference, plan["n_cells"], step),
                "data": data, "run_id": self.run_id, "submit_token": token}

    def differential_reply(self, data, run_id):
        """A finished C4 differential job: summary, chart, full table saved under exports/."""
        from zmap_differential import c4_reply, de_volcano, read_table

        info = self.annotations.get(run_id) or {}
        plan = info.get("differential")
        file = info.get("file") or {"name": data.get("name", "")}
        if not plan:
            return {"message": T("找不到这次差异分析的计划，请重新发起。"), "data": data, "run_id": run_id}
        message, chart = c4_reply(file["name"], plan, data)
        reply = {"message": message, "run_id": run_id, "routing": {"method": "c4", "workflow": "differential"}}
        if data.get("differential_csv_gzip_b64"):
            rows, text = read_table(data["differential_csv_gzip_b64"])
            exports = HERE / "exports"
            exports.mkdir(exist_ok=True)
            target = exports / f"{run_id}_{plan['method']}_{plan['groups'][1]}_vs_{plan['groups'][0]}.csv"
            target = target.with_name(re.sub(r"[^\w.\-]+", "_", target.name))
            target.write_text(text, encoding="utf-8")
            reply["message"] += "\n" + T("完整结果表：{0}", target.relative_to(HERE))
            if plan.get("kind") == "de":
                self.last_de = {"csv": str(target), "label": T("{0} 相对 {1}", plan["groups"][1], plan["groups"][0]),
                                "method": plan["method"], "file": file["name"]}
            if plan.get("kind") == "de":
                from zmap_de import pseudobulk_charts

                options = pseudobulk_charts(file["name"], plan, rows, data.get("summaries") or [])
            else:
                summaries = sorted(data.get("summaries") or [], key=lambda s: -(s["up"] + s["down"]))
                options = [{"label": s["cell_type"], "chart": de_volcano(file["name"], plan, rows, s["cell_type"])}
                           for s in summaries[:8]]
            if len(options) == 1:
                reply["chart"] = options[0]["chart"]
            elif options:
                reply["plot_options"], reply["plot_start"] = options, 0
        elif chart:
            reply["chart"] = chart
        from zmap_topics import differential as differential_topic

        reply["_topic"] = differential_topic(plan, data, file["name"], self.turn_no)
        return reply

    def embedding_job(self, context, spec):
        """PCA / UMAP with scanpy on C4 (ZMAP-cpu); the coordinates go into a new upload."""
        import h5py
        from zmap_analysis import choose_matrix
        from zmap_annotate import plan_arguments
        from zmap_h5ad import child, frame_info

        try:
            path, file = current_upload(UPLOADS, "", context if isinstance(context, dict) else {})
        except MetadataInput as exc:
            raise InputNeeded(str(exc)) from exc
        with h5py.File(path, "r") as dataset:
            n_cells, _, _ = frame_info(child(dataset, "obs"))
            n_genes, _, _ = frame_info(child(dataset, "var"))
            try:
                kind, matrix, _ = choose_matrix(dataset, n_cells, n_genes)
            except Exception as exc:
                raise InputNeeded(T("没有找到可以用来计算 PCA 的表达矩阵：{0}", exc)) from exc
        from zmap_embedding import build_grid

        layer = matrix.split("/", 1)[1] if matrix.startswith("layers/") else ""
        grid = build_grid(spec)
        job = {"grid": grid, "pca_source": spec["pca_source"], "matrix_kind": kind}
        if spec.get("harmony"):
            job["harmony"] = {k: v for k, v in spec["harmony"].items() if k != "batches"}
        python = CONFIG["zmap_tools_python"]
        if spec.get("harmony"):
            from zmap_harmony import METHODS, method_of

            python = CONFIG[METHODS[method_of(spec["harmony"])]["python"]]   # Scanorama / scVI: their own environment
        base = plan_arguments(path, file, layer, python, CONFIG.get("annotate_partition") or "")
        args = base + ["--analysis", "embedding", "--embedding", json.dumps(job, sort_keys=True)]
        data = call_annotate(["--plan"] + args, timeout=200)
        self.plan, self.plots, self.atlas_request = None, {}, None
        self.run_id = data.get("run_id")
        if data.get("state") == "blocked" or not self.run_id or not re.fullmatch(r"emb-[0-9a-f]{24}", self.run_id):
            return {"message": data.get("message") or T("C4 没有返回可提交的计划。"), "data": data, "run_id": self.run_id}
        info = self.annotations.setdefault(self.run_id, {"path": path, "file": file, "args": args, "n_cells": n_cells,
                                                         "uploaded": bool(data.get("uploaded")), "layer": matrix})
        if spec.get("chain"):
            info["chain"] = list(spec["chain"])         # 「三种都试」: the methods to offer after this one
        if data.get("state") != "planned":
            return self.annotation_reply(data)
        token = secrets.token_urlsafe(18)
        self.plan = (token, info, self.run_id)
        steps = {"counts": T("每万计数归一化 + log1p"), "tpm": T("log1p(TPM/100)"), "log": T("直接用文件里的对数值")}[kind]
        keys = "、".join(dict.fromkeys(k for e in grid for k in (e.get("pca_key"), e.get("harmony_key"), e.get("umap_key")) if k))
        if spec.get("harmony"):
            from zmap_harmony import describe, label_of, method_of

            if method_of(spec["harmony"]) == "scvi":
                how = T("scVI 用 {0} 的原始计数", matrix)
            else:
                how = T("{0} 从现有的 {1} 出发", label_of(spec["harmony"]), spec["pca_source"]) if spec["pca_source"] \
                    else T("{0}，{1}", matrix, steps)
        else:
            how = T("UMAP 用现有的 {0}", spec["pca_source"]) if spec["pca_source"] else T("{0}，{1}", matrix, steps)
        how += T("；{0} 组参数", len(grid)) if len(grid) > 1 else ""
        if spec.get("harmony"):
            how += "；" + describe(spec["harmony"], versions=False)
        step = T("先把文件（{0:,.1f} MB）传到 C4，再", path.stat().st_size / 1024 ** 2) if not info["uploaded"] else ""
        return {"message": T("已准备好为 {0} 计算 {1}（{2:,} 个细胞；{3}）。点击「运行此计划」后会{4}在 C4 上用 scanpy 计算，结果另存为新文件，原文件不变。",
                              file["name"], keys, n_cells, how, step),
                "data": data, "run_id": self.run_id, "submit_token": token}

    def embedding_reply(self, data, run_id):
        import base64
        import io as _io

        import h5py
        import numpy as np
        from zmap_embedding import NotEmbedding, embedding_plot, write_embedding
        from zmap_lexicon import lexicon_for
        from zmap_uploads import saved_dataset

        info = self.annotations.get(run_id) or find_annotation_source(data)
        if info is None:
            raise InputNeeded(T("本机找不到这次计算对应的原始上传文件（{0}），无法保存结果。", data.get("name", "")))
        done = info.get("result")
        if done is None:
            try:
                with np.load(_io.BytesIO(base64.b64decode(data["embedding_npz_b64"])), allow_pickle=False) as npz:
                    arrays = {key: npz[key] for key in npz.files}
                upload_id, name, keys = write_embedding(UPLOADS, info["path"], arrays, data, pending=True)
            except (NotEmbedding, OSError, ValueError, KeyError) as exc:
                raise InputNeeded(T("保存 PCA/UMAP 结果失败：{0}。原文件没有改动。", exc)) from exc
            done = info["result"] = {"upload_id": upload_id, "name": name, "keys": keys}
        path = saved_dataset(UPLOADS, done["upload_id"])
        file = {"upload_id": done["upload_id"], "name": done["name"]}
        options = []
        params = data.get("embedding_params") or {}
        labels = {e.get("umap_key") or e.get("pca_key"): e for e in params.get("grid", [])}
        with h5py.File(path, "r") as dataset:
            lexicon = lexicon_for(path, dataset)
            planned = [e.get(f) for f in ("umap_key", "pca_key") for e in params.get("grid", [])]
            rank = {key: i for i, key in enumerate(dict.fromkeys(k for k in planned if k))}
            ordered = sorted(done["keys"], key=lambda k: ("pca" in k.casefold(), rank.get(k, len(rank)), k))   # UMAPs first, in grid order
            charts, before = [], None
            from zmap_harmony import describe, label_of

            harmony_run = next((e for e in params.get("grid", []) if e.get("harmony")), None)
            batch_key = (harmony_run or {}).get("harmony", {}).get("batch_key")
            if harmony_run and harmony_run.get("umap_key") in done["keys"]:
                # Harmony: the UMAP before and after, both coloured by the corrected batch. The corrected components
                # themselves (X_pca_harmony) are not plotted: PC1/PC2 of them says little.
                ordered = [harmony_run["umap_key"]]
                before = next((k for k in ("X_umap",) if k in dataset.get("obsm", {})), None)
                if before:
                    plot = embedding_plot(dataset, file, lexicon, f"画 {before.casefold()} 按 {batch_key} 着色")
                    labels[before] = {"title": T("校正前 {0}", before)}
                    labels[harmony_run["umap_key"]] = {"title": T("{0} 校正后 {1}", label_of(harmony_run["harmony"]),
                                                                  harmony_run["umap_key"])}
            for key in ordered:
                # Harmony's UMAP first coloured by the batch it corrected, the thing to look at
                colour = f" 按 {batch_key} 着色" if batch_key and key == (harmony_run or {}).get("umap_key") else ""
                plot = embedding_plot(dataset, file, lexicon, f"画 {key.casefold()}{colour}")
                charts.append((key, plot["chart"]))
                options.append({"label": key, "chart": plot["chart"]})
            umaps = [(key, chart) for key, chart in charts if "pca" not in key.casefold()]
            if harmony_run and len(umaps) == 1 and before:
                options.append({"label": T("校正前 {0}", before), "chart": plot["chart"]})
                umaps = [(before, plot["chart"])] + umaps
                options.insert(0, {"label": T("校正前后对比"), "chart": embedding_grid(
                    umaps, labels, file["name"], T("{0}：{1} 校正前后的 UMAP（按 {2} 着色）", file["name"],
                                                   label_of(harmony_run["harmony"]), batch_key))})
            elif len(umaps) > 1:
                options.insert(0, {"label": T("并排对比"), "chart": embedding_grid(umaps, labels, file["name"])})
        with h5py.File(info["path"], "r") as original:
            had = set(original.get("obsm", {}).keys())
        added, replaced = [k for k in done["keys"] if k not in had], [k for k in done["keys"] if k in had]
        message = T("已计算并另存为 {0}", done["name"]) + "".join(
            ([T("，新增 obsm：{0}", "、".join(added))] if added else []) +
            ([T("，{0} 换成了这次的结果", "、".join(replaced))] if replaced else [])) + T("。")
        if params.get("steps"):
            message += T("（{0}；scanpy {1}）", "；".join(params["steps"]), params.get("scanpy", "?"))
        topic = None
        if harmony_run:
            from zmap_topics import harmony as harmony_topic, summary_block

            h = harmony_run["harmony"]
            message += "\n" + describe(h) + T("。")
            topic = harmony_topic(harmony_run, done["name"], done["keys"], self.turn_no)
            try:                                 # how well the batches mix now, and whether the types stay apart
                from zmap_harmony import assessment

                evidence, reading = assessment(path, harmony_run)
                topic.extra["evidence"] = evidence
                topic.reading = tuple(reading) + tuple(topic.reading)
                message += "\n" + T("校正前后对比：") + "\n" + "\n".join(f"· {line}" for line in evidence)
            except Exception:  # noqa: BLE001 — the result is saved either way; the check is a bonus
                pass
            message += "\n" + "\n".join(summary_block(topic, readings=3, steps=2))
        message += "\n" + T("可以在图上方换颜色；也可以说「画 {0} 按 {1} 着色」。",
                             (harmony_run or {}).get("umap_key") or done["keys"][-1], batch_key or "sample")
        from zmap_uploads import is_pending

        if is_pending(UPLOADS, done["upload_id"]):
            # Nothing is added to the list of uploads until the user says so: every run used to leave a file behind.
            self.pending_save = {"upload_id": done["upload_id"], "name": done["name"],
                                 "original": {"upload_id": info["path"].parent.name, "name": info["path"].name}}
            message += "\n" + T("要保存这个结果吗？") + "\n" + "\n".join([
                T("· 保存：存为 {0}，之后在「已上传的数据」里能找到", done["name"]),
                T("· 保存到原文件：直接写进 {0}，不另建新文件", info["path"].name),
                T("· 不保存：丢掉，回到原来的 {0}", info["path"].name)]) + "\n" + \
                T("不回答也可以先接着问（比如「效果好吗」「评估批次效应」）；没保存的结果一天后会自动删除。")
        chain = info.get("chain") or []
        if chain and harmony_run:
            # 「三种都试」: the next method on this result file, so every result ends up in one file
            from zmap_harmony import METHODS, NotHarmony, harmony_plan, notes as harmony_notes, question as harmony_question

            try:
                with h5py.File(path, "r") as dataset:
                    following = harmony_plan(path, dataset, f"用 {METHODS[chain[0]]['label']} 批次用 {batch_key}")
                following["chain"] = chain[1:]
                following["notes"] = harmony_notes(path, following)
                self.pending_harmony = ({**file, "table": "obs"}, following)
                message += "\n\n" + T("接着用 {0}，在这个结果文件上算（几种结果会在同一个文件里）：", METHODS[chain[0]]["label"]) + \
                    "\n" + harmony_question(following)
            except (NotHarmony, OSError, KeyError) as exc:
                message += "\n" + T("没能接着准备 {0}：{1}", METHODS[chain[0]]["label"], exc)
        message += "\n" + T("来源 C4 · scanpy · 作业 {0}", run_id)
        reply = {"message": message, "run_id": run_id, "routing": {"method": "c4", "workflow": "embedding"},
                 "dataset_context": {**file, "table": "obs"}}
        if topic is not None:
            reply["_topic"] = topic
        if options:
            reply["plot_options"], reply["plot_start"] = options, 0
        return reply

    def doublet_reply(self, data, run_id):
        from zmap_annotate import AnnotationError, find_annotated, read_predictions
        from zmap_doublets import summarise, write_doublets

        info = self.annotations.get(run_id) or find_annotation_source(data)
        if info is None:
            raise InputNeeded(T("本机找不到这次计算对应的原始上传文件（{0}），无法保存结果。", data.get("name", "")))
        done = info.get("result")
        if done is None:
            try:
                rows = read_predictions(data["predictions_gzip_b64"])
                upload_id, name, columns = write_doublets(UPLOADS, info["path"], rows, data)
            except (AnnotationError, OSError, ValueError, KeyError) as exc:
                raise InputNeeded(T("保存双细胞结果失败：{0}。原文件没有改动。", exc)) from exc
            sample_key = info.get("sample_key") or data.get("sample_key")
            samples = annotation_column(info["path"], sample_key) if sample_key else None
            lines, table, compare = summarise(rows, samples)
            charts = doublet_charts(upload_id, name, columns, compare)
            rates = {}
            if rows and "scrublet_call" in rows[0]:
                rates["Scrublet"] = sum(row["scrublet_call"] == "True" for row in rows) / len(rows)
            if rows and "scdblfinder_class" in rows[0]:
                rates["scDblFinder"] = sum(row["scdblfinder_class"] == "doublet" for row in rows) / len(rows)
            smallest = min(Counter(samples).values()) if samples else len(rows)
            done = info["result"] = {"upload_id": upload_id, "name": name, "lines": lines, "table": table,
                                     "columns": columns, "charts": charts, "rates": rates, "n_cells": len(rows),
                                     "small": smallest < 500}
        problems = [T("{0} 没有完成：{1}", name, detail["error"][-300:]) for name, detail in (data.get("methods_run") or {}).items()
                    if isinstance(detail, dict) and detail.get("error")]
        message = T("双细胞分数已计算，结果另存为 {0}（新增 obs 列：{1}）。", done["name"], "、".join(done["columns"]))
        message += "\n" + "".join(done["lines"]) + ("\n" + " ".join(problems) if problems else "")
        from zmap_topics import doublets as doublet_topic, summary_block

        topic = doublet_topic(done.get("rates") or {}, done.get("n_cells", 0), done.get("small", False), done["name"], self.turn_no)
        message += "\n" + "\n".join(summary_block(topic))
        message += "\n" + T("分布图里可以拖动阈值线，按阈值另存过滤后的文件。")
        message += "\n" + T("来源 C4 · {0} · 作业 {1}", " / ".join(k for k in (data.get("methods_run") or {})), run_id)
        reply = {"message": message, "run_id": run_id, "routing": {"method": "c4", "workflow": "doublets"},
                 "dataset_context": {"upload_id": done["upload_id"], "name": done["name"], "table": "obs"}, "_topic": topic}
        if done.get("table"):
            reply["table"] = {**done["table"], "kind": "metadata_summary", "upload_id": done["upload_id"], "name": done["name"]}
        if done["charts"]:
            reply["plot_options"], reply["plot_start"] = done["charts"], 0
        return reply

    def annotation_reply(self, data):
        from zmap_annotate import AnnotationError, find_annotated, read_predictions, summarise, write_annotated

        state = data.get("state")
        run_id = data.get("run_id") or self.run_id
        if run_id.startswith("bat-") and state == "completed":
            from zmap_batch import reply as batch_reply

            info = self.annotations.get(run_id) or {}
            name = (info.get("file") or {}).get("name") or data.get("name", "")
            self.last_batch = {"data": data, "spec": info.get("spec") or {}, "name": name, "path": info.get("path")}
            from zmap_topics import batch_result, summary_block

            topic = batch_result(self.last_batch, self.turn_no)
            reply = batch_reply(data, run_id, name)
            lines = reply["message"].split("\n")
            # 「怎么看 / 下一步」 before the source line
            reply["message"] = "\n".join(lines[:-1] + summary_block(topic) + lines[-1:])
            return {**reply, "_topic": topic}
        if run_id.startswith("bat-") and state == "blocked":
            return {"message": T("批次效应评估没有完成：{0}", data.get("message", "")), "data": data, "run_id": run_id}
        if run_id.startswith("pre-") and state == "completed":
            if "preprocess_npz_b64" not in data:
                data = call_annotate(["--fetch", run_id], timeout=600)
            return self.preprocess_reply(data, run_id)
        if run_id.startswith("pre-") and state == "blocked":
            text = T("预处理没有完成：{0}", data.get("message", ""))
            if data.get("where"):
                text += "\n" + T("出错位置：{0}", data["where"])
            return {"message": text, "data": data, "run_id": run_id}
        if run_id.startswith("dif-") and state == "completed":
            method = ((self.annotations.get(run_id) or {}).get("differential") or {}).get("method")
            if method in ("pydeseq2", "edger") and "differential_csv_gzip_b64" not in data:
                data = call_annotate(["--fetch", run_id], timeout=300)
            return self.differential_reply(data, run_id)
        if run_id.startswith("dif-") and state == "blocked":
            text = T("差异分析没有完成：{0}", data.get("message", ""))
            if data.get("where"):
                text += "\n" + T("出错位置：{0}", data["where"])
            return {"message": text, "data": data, "run_id": run_id}
        if run_id.startswith("emb-") and state == "completed":
            if "embedding_npz_b64" not in data:
                data = call_annotate(["--fetch", run_id], timeout=300)
            return self.embedding_reply(data, run_id)
        if run_id.startswith("emb-") and state == "blocked":
            correction = (data.get("embedding") or {}).get("harmony")
            if correction:
                from zmap_harmony import label_of

                text = T("去批次（{0}）没有完成：{1}", label_of(correction), data.get("message", ""))
            else:
                text = T("PCA/UMAP 计算没有完成：{0}", data.get("message", ""))
            if data.get("where"):
                text += "\n" + T("出错位置：{0}", data["where"])
            return {"message": text, "data": data, "run_id": run_id}
        if run_id.startswith("dbl-") and state == "completed":
            if "predictions_gzip_b64" not in data:
                data = call_annotate(["--fetch", run_id], timeout=300)
            return self.doublet_reply(data, run_id)
        if run_id.startswith("dbl-") and state == "blocked":
            return {"message": T("双细胞计算没有完成：{0}", data.get("message", "")), "data": data, "run_id": run_id}
        if state == "blocked":
            return {"message": T("ZMAP 注释作业没有完成：{0}", data.get("message", "")), "data": data, "run_id": run_id}
        if state != "completed":
            label = {"queued": T("已排队"), "running": T("正在运行"), "planned": T("尚未提交")}.get(state, state)
            text = T("批次效应评估{0}（{1}）。过几分钟点「取结果」查看。", label, run_id) if run_id.startswith("bat-") else \
                T("双细胞计算{0}（{1}）。过几分钟点「取结果」查看。", label, run_id) if run_id.startswith("dbl-") else \
                T("PCA/UMAP 计算{0}（{1}）。过几分钟点「取结果」查看。", label, run_id) if run_id.startswith("emb-") else \
                T("差异分析{0}（{1}）。过几分钟点「取结果」查看。", label, run_id) if run_id.startswith("dif-") else \
                T("预处理{0}（{1}）。过几分钟点「取结果」查看。", label, run_id) if run_id.startswith("pre-") else \
                T("ZMAP 注释作业{0}（{1}）。过几分钟点「取结果」查看。", label, run_id)
            return {"message": text,
                    "data": {k: v for k, v in data.items() if k != "predictions_gzip_b64"}, "run_id": run_id}
        if "predictions_gzip_b64" not in data:
            data = call_annotate(["--fetch", run_id], timeout=300)
        info = self.annotations.get(run_id) or find_annotation_source(data)
        if info is None:
            raise InputNeeded(T("本机找不到这次注释对应的原始上传文件（{0}），无法保存结果。", data.get("name", "")))
        done = info.get("result")
        if done is None:
            previous = find_annotated(UPLOADS, run_id)              # saved before a restart
            if previous is not None:
                upload_id, name, rows, columns = previous
                source_labels, source_column = annotation_reference_labels(info["path"])
                lines, table = summarise(rows, source_labels, source_column) if rows else ([], {"headings": [], "rows": []})
                done = info["result"] = {"upload_id": upload_id, "name": name, "lines": lines, "table": table,
                                         "columns": columns}
        if done is None:
            try:
                rows = read_predictions(data["predictions_gzip_b64"])
                upload_id, name, columns = write_annotated(UPLOADS, info["path"], rows, data)
            except (AnnotationError, OSError, ValueError, KeyError) as exc:
                raise InputNeeded(T("保存注释结果失败：{0}。原文件没有改动。", exc)) from exc
            source_labels, source_column = annotation_reference_labels(info["path"])
            lines, table = summarise(rows, source_labels, source_column)
            chart = projection_chart(rows, data, name)
            if data.get("background_npz_b64"):        # kept with the file: the threshold view draws it too
                from zmap_threshold import store_background

                try:
                    store_background(saved_dataset(UPLOADS, upload_id), __import__("base64").b64decode(
                        data["background_npz_b64"]), run_id)
                except (OSError, ValueError, KeyError, UploadError):
                    pass
            types = Counter(row.get("celltype_thr") for row in rows)
            done = info["result"] = {"upload_id": upload_id, "name": name, "lines": lines, "table": table, "columns": columns,
                                     "chart": chart, "unassigned": (types.get("unassigned", 0) + types.get("", 0)) / max(len(rows), 1),
                                     "top": [label for label, _ in types.most_common() if label not in ("", "unassigned")][:5],
                                     "own": source_column}
        from zmap_threshold import coverage_text

        genes = coverage_text({"coverage": data.get("coverage") or {}})
        message = T("ZMAP 注释完成，结果已另存为 {0}（新增 obs 列：{1}）。", done["name"], "、".join(done["columns"][:4]) + "…")
        message += "\n" + "".join(done["lines"]) + genes
        problem = (data.get("projection") or {}).get("error")
        if problem:
            message += "\n" + T("投影到 ZMAP UMAP 这一步没有成功（{0}），细胞类型和时间的预测不受影响。", problem[-300:])
        elif done.get("chart"):
            message += "\n" + T("图中灰色是 ZMAP 参考细胞（抽样 {0:,} 个），彩色是你的细胞，按预测的细胞类型着色。", done["chart"]["background_cells"])
        from zmap_topics import annotation as annotation_topic, summary_block

        threshold = ((data.get("coverage") or {}).get("celltype") or {}).get("threshold") or 0.8
        topic = annotation_topic(done.get("unassigned", 0.0), threshold, done.get("top") or [], done["name"], self.turn_no,
                                 done.get("own"))
        message += "\n" + "\n".join(summary_block(topic, readings=2, steps=3))
        if info.get("path") and info["path"].parent.name != done["upload_id"]:
            # already saved as a new upload; 「保存到原文件」 puts it in the original's place instead
            self.pending_save = {"upload_id": done["upload_id"], "name": done["name"], "saved": True,
                                 "original": {"upload_id": info["path"].parent.name, "name": info["path"].name}}
            message += "\n" + T("结果已另存为 {0}。想直接写进原来的 {1}、不另建新文件，可以说「保存到原文件」。",
                                 done["name"], info["path"].name)
        message += "\n" + T("来源 C4 · zmap-tools baseline2 / baseline_tissue · 作业 {0}", run_id)
        table = {**done["table"], "kind": "metadata_summary", "upload_id": done["upload_id"], "name": done["name"]}
        options = [{"label": T("投影到 ZMAP UMAP"), "chart": done["chart"]}] if done.get("chart") else []
        threshold = annotation_threshold_chart(done["upload_id"], done["name"])
        if threshold is not None:
            options.append({"label": T("预测概率和阈值"), "chart": threshold})
            message += "\n" + T("「预测概率和阈值」图里可以拖动阈值，UMAP 会同步变化，也可以只保留达到阈值的细胞另存为新的 h5ad。")
        reply = {"plot_options": options, "plot_start": 0} if options else {}
        return {**reply, "message": message, "table": table, "run_id": run_id, "_topic": topic,
                "dataset_context": {"upload_id": done["upload_id"], "name": done["name"], "table": "obs",
                                    "column": "ZMAP_CellType_predicted"},
                "routing": {"method": "c4", "workflow": "annotate"}}

    def atlas_reply(self, data, view=None):
        state = data.get("state")
        if state == "blocked":
            return {"message": data["message"], "data": data, "run_id": self.run_id}
        if state != "completed":
            state_label = {"queued": T("已排队"), "running": T("正在计算"), "submission_pending": T("提交状态待核对")}
            detail = data.get("message") or T("可点「取结果」查看最新状态。")
            return {"message": T("ZMAP RNA 作业{0}。{1}", state_label.get(state, T('已登记')), detail),
                    "data": data, "run_id": self.run_id}
        aliases = dict(self.aliases)
        for group in data["groups"]:
            cell_type = group["cell_type"]
            aliases[cell_type.casefold()] = cell_type
            aliases[cell_type.casefold().replace("_", " ")] = cell_type
        self.aliases = sorted(aliases.items(), key=lambda entry: -len(entry[0]))
        scope = {"gene": data["gene"]["gene_symbol"], "stages": [], "cell_type": None}
        if self.atlas_request and self.atlas_request[0] == self.run_id:
            _, args, requested_plot = self.atlas_request
            view = view or requested_plot
            scope.update(assay_scope(args), gene=data["gene"]["gene_symbol"])
            stages, cell_type = scope["stages"], scope["cell_type"]
            data = dict(data, groups=[group for group in data["groups"]
                                      if (not stages or group["timepoint"] in stages)
                                      and (not cell_type or group["cell_type"].casefold() == cell_type.casefold())])
        return self.assay_reply(data, view, query_portal(scope, include_distribution=False) if data["groups"] else None)

    def assay_reply(self, data, view, portal=None):
        self.plots = {}
        self.plot_summary = ""
        self.plot_run_id = self.run_id
        if data.get("state") == "blocked":
            return {"message": data["message"], "data": data, "run_id": self.run_id}
        reply, self.plots = summarize_assay(data)
        self.plot_summary = reply["message"]
        if portal and portal.get("state") == "completed":
            self.plots = dict(portal_plots(portal), **self.plots)
        if view in self.plots and "chart" in self.plots[view]:
            reply["chart"] = self.plots[view]["chart"]
        elif self.plots:
            reply["plot_options"] = list(self.plots.values())
        data = {key: value for key, value in data.items() if key != "umap"}
        return dict(reply, data=data, run_id=self.run_id)

    def plot(self, view):
        if view in self.plots:
            option = self.plots[view]
            chart = option["chart"] if "chart" in option else portal_umap(option["request"])
            return {"message": self.plot_summary, "chart": chart, "run_id": self.run_id}
        if self.plots:
            return {"message": self.plot_summary, "plot_options": list(self.plots.values()),
                    "run_id": self.run_id}
        if self.run_id and self.run_id.startswith("atlas-"):
            if self.atlas_request and self.atlas_request[0] == self.run_id:
                run_id, args, _ = self.atlas_request
                self.atlas_request = (run_id, args, view)
            return self.lookup("result", view=view)
        raise InputNeeded(T("请先查一个基因的表达或启动子可及性，结果返回后就可以画图。"))


def describe(args):
    pieces = []
    for flag, label in (("--gene",T("基因")), ("--cell-type",T("细胞类型")), ("--input",T("数据"))):
        if flag in args:
            pieces.append(f"{label} {args[args.index(flag)+1]}")
    stages = [args[i+1] for i, a in enumerate(args) if a == "--stage"]
    if stages:
        pieces.append(T("阶段 ") + "、".join(stages))
    return "，".join(pieces) + "。"


def ssh_command(argv):
    command = f"cd {shlex.quote(C4_DIR)} && " + shlex.join(argv)
    return ["/usr/bin/ssh", "-T", "-o", "BatchMode=yes", "-o", "StrictHostKeyChecking=yes",
            "-o", "UpdateHostKeys=no", "-o", "ControlMaster=no", "-o", "ConnectTimeout=8",
            "-o", "LogLevel=ERROR", CONFIG["c4_host"], command]


def ssh_capture(argv, input_bytes=None, timeout=40):
    try:
        return subprocess.run(ssh_command(argv), input=input_bytes, capture_output=True, timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        raise C4Error(T("等待 C4 响应超时。")) from exc


def ssh_stream(argv, head, path, timeout):
    """Run argv on C4 with `head` and then the bytes of `path` on stdin (large files are never held in memory)."""
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        process = subprocess.Popen(ssh_command(argv), stdin=subprocess.PIPE, stdout=out, stderr=err)
        try:
            process.stdin.write(head)
            with path.open("rb") as source:
                shutil.copyfileobj(source, process.stdin, 1 << 20)
            process.stdin.close()
            process.wait(timeout=timeout)
        except (BrokenPipeError, subprocess.TimeoutExpired) as exc:
            process.kill()
            process.wait()
            raise C4Error(T("把文件传到 C4 时连接中断或超时。")) from exc
        out.seek(0)
        err.seek(0)
        return subprocess.CompletedProcess(process.args, process.returncode, out.read(), err.read())


def call_annotate(args, upload=None, timeout=60):
    """zmap_annotate_c4.py on C4 (base Python, registry directory). `upload` streams that file after the program."""
    from zmap_annotate import LOADER, program_input

    argv = [REMOTE_PYTHON, "-B", "-c", LOADER] + args
    if upload is None:
        result = ssh_capture(argv, program_input(), timeout=timeout)
    else:
        result = ssh_stream(argv, program_input(), upload, timeout)
    return c4_json_result(result)


def call_c4(args):
    if args[0] not in {"submit", "project", "gene-report", "status", "result"}:
        raise C4Error(T("未知的 C4 工具。"))
    return c4_json(["./zmap-agent"] + args)


def c4_json(argv, input_bytes=None):
    return c4_json_result(ssh_capture(argv, input_bytes))


LABEL_FOLLOWUP = (re.compile(r"\s*(?:那|那么|那在|那么在|在)?\s*(.+?)\s*(?:里|组|组里|中)?\s*(?:的)?呢\s*[?？]?\s*"),
                  re.compile(r"\s*(?:and\s+)?(?:how|what)\s+about\s+(?:the\s+|in\s+(?:the\s+)?)?(.+?)"
                             r"(?:\s+(?:group|cells|ones|condition|samples?))?\s*[?？.!]*\s*", re.I))


def label_followup(dialog, text, context):
    """「how about the WT?」「那 WT 呢」 right after a data question that named another label of the same obs
    column (「asip1 in the RA group」): the same question for the new label. None otherwise."""
    if not (isinstance(context, dict) and context.get("upload_id")) or not dialog.recent:
        return None
    match = next((m for m in (pattern.fullmatch(text) for pattern in LABEL_FOLLOWUP) if m), None)
    if match is None or len(match.group(1)) > 40:
        return None
    label = match.group(1).strip().strip("「」\"'")
    previous = dialog.recent[-1].get("question") or ""
    if not previous or normalized(label) in normalized(previous):
        return None
    import h5py

    from zmap_differential import obs_columns

    try:
        path = current_upload(UPLOADS, "", context)[0]
        with h5py.File(path, "r") as dataset:
            columns, _ = obs_columns(dataset)
    except (MetadataInput, OSError, KeyError):
        return None
    for values in columns.values():
        labels = {str(v) for v in values if v is not None}
        new = next((v for v in labels if normalized(v) == normalized(label)), None)
        if new is None:
            continue
        for old in sorted(labels - {new}, key=len, reverse=True):
            pattern = re.compile(r"(?<![\w])" + re.escape(old) + r"(?![\w])", re.I)
            if pattern.search(previous):
                return pattern.sub(new, previous, count=1)
    return None


def json_safe(value):
    """NaN and infinity become null: the browser's JSON parser rejects them, and the page then says the
    service is not responding."""
    import math

    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    try:
        import numpy as np

        if isinstance(value, np.generic):
            return json_safe(value.item())
    except ImportError:
        pass
    return value


def c4_message(text):
    """C4 speaks Chinese; the messages the user acts on are rewritten here in the reply language."""
    mark = "[[integrate-env]]"
    if text.startswith(mark):
        try:
            need = json.loads(text[len(mark):])
        except json.JSONDecodeError:
            return text
        if need.get("kind") in ("edger", "differential"):
            lead = (T("C4 的 R 环境（{0}）里还没有 edgeR。", need["program"]) if need["kind"] == "edger" else
                    T("C4 的环境（{0}）里缺少差异分析的包（PyDESeq2 / pertpy）。", need["program"]))
            return lead + T("在终端运行下面这条命令（只需一次），装好后再说一次要做的差异分析：") + "\n" + need["command"]
        lead = (T("C4 上还没有 Scanorama / scVI 的环境（{0}）。", need["program"]) if need.get("missing") else
                T("{0} 里的包不全或版本太旧（scVI 需要 scvi-tools 1.2 以上），最省事的是删掉重建。", need["program"]))
        return lead + T("在终端运行下面这条命令（只需一次，约十分钟，不影响其他环境），装好后再说一次「去除批次效应」：") + "\n" + need["command"]
    return text


def c4_json_result(result):
    stdout = result.stdout.decode("utf-8", errors="replace")
    stderr = result.stderr.decode("utf-8", errors="replace")
    try:
        data = json.loads(stdout)
    except json.JSONDecodeError as exc:
        message = stderr.strip() or stdout.strip()
        raise C4Error(message[-1200:] or T("C4 返回的内容没有解析为运行记录。")) from exc
    if not isinstance(data, dict):
        raise C4Error(T("C4 返回的运行记录格式不符合预期。"))
    if isinstance(data.get("message"), str):
        data["message"] = c4_message(data["message"])
    if result.returncode and data.get("state") != "blocked":
        raise C4Error(str(data.get("message") or stderr.strip() or T("C4 命令失败。"))[-1200:])
    return data


def annotation_threshold_chart(upload_id, name):
    """The movable-threshold chart of a freshly annotated upload, or None."""
    import h5py

    from zmap_lexicon import lexicon_for
    from zmap_threshold import threshold_chart

    try:
        path = saved_dataset(UPLOADS, upload_id)
        with h5py.File(path, "r") as dataset:
            chart, *_ = threshold_chart(dataset, {"upload_id": upload_id, "name": name}, lexicon_for(path, dataset))
        return chart
    except (UploadError, OSError, ValueError, KeyError):
        return None


def fetch_reference_background(run_id):
    """The ZMAP reference sample of an earlier projection, from its C4 run (for files projected before the
    sample was kept with the file)."""
    import base64

    if not re.fullmatch(r"annot-[0-9a-f]{24}", run_id or ""):
        return None
    data = call_annotate(["--fetch", run_id], timeout=120)
    encoded = data.get("background_npz_b64")
    return base64.b64decode(encoded) if encoded else None


def projection_chart(rows, data, name):
    """Plot payload: the ZMAP reference sample (background) and the query cells on the same UMAP."""
    from base64 import b64encode
    import io as _io

    import numpy as np

    if not rows or "umap_x" not in rows[0] or "background_npz_b64" not in data:
        return None
    with np.load(_io.BytesIO(__import__("base64").b64decode(data["background_npz_b64"])), allow_pickle=False) as arrays:
        bx, by, codes, names = arrays["x"], arrays["y"], arrays["codes"], [str(v) for v in arrays["names"]]
    encode = lambda values, dtype: b64encode(np.ascontiguousarray(values, dtype=dtype).tobytes()).decode("ascii")
    labels = sorted({row["celltype_thr"] for row in rows})
    lookup = {label: i for i, label in enumerate(labels)}
    return {"kind": "projection", "title": T("{0} 投影到 ZMAP UMAP", name), "source": name,
            "scope": T("{0:,} 个细胞 · ZMAP 参考 {1:,} 个细胞（抽样）", len(rows), len(bx)),
            "reading": T("灰色为 ZMAP 参考细胞；彩色为上传数据的细胞，颜色是预测的 ZMAP 细胞类型。"),
            "background": {"x": encode(bx, np.float32), "y": encode(by, np.float32), "codes": encode(codes, np.int16),
                           "names": names},
            "query": {"x": encode([float(r["umap_x"] or "nan") for r in rows], np.float32),
                      "y": encode([float(r["umap_y"] or "nan") for r in rows], np.float32),
                      "codes": encode([lookup[r["celltype_thr"]] for r in rows], np.int16),
                      "prob": encode([float(r["celltype_prob"] or 0) for r in rows], np.float32),
                      "ids": [r["cell_id"] for r in rows], "names": labels},
            "background_cells": int(len(bx))}


def embedding_grid(umaps, entries, name, title=None):
    """Small multiples: every computed UMAP in one figure with a shared colouring. ``entries`` give each panel's
    parameters (titles are the ones that differ), or a ready ``title``."""
    first = umaps[0][1]
    if all(entries.get(key, {}).get("title") for key, _ in umaps):
        panels = [{"key": key, "title": entries[key]["title"], "x": chart["x"], "y": chart["y"]} for key, chart in umaps]
        return {"kind": "embedding_grid", "title": title or name, "source": name, "scope": first["scope"],
                "reading": "；".join(p["title"] for p in panels), "panels": panels,
                "colourings": first["colourings"], "colour": first["colour"]}
    panels = []
    for key, chart in umaps:
        entry = entries.get(key, {})
        title = " · ".join(f"{label}={entry[field]:g}" for field, label in
                           (("n_neighbors", "knn"), ("min_dist", "min_dist"), ("n_pcs", "n_pcs"),
                            ("n_top_genes", "hvg"), ("n_comps", "comps")) if field in entry) or key
        panels.append({"key": key, "title": title, "x": chart["x"], "y": chart["y"]})
    varying = [label for label in ("knn", "min_dist", "n_pcs", "hvg", "comps")
               if len({p["title"].split(label + "=")[1].split(" ")[0] if label + "=" in p["title"] else None for p in panels}) > 1]
    for panel in panels:   # only the parameters that differ between panels go in the panel titles
        panel["title"] = " · ".join(part for part in panel["title"].split(" · ") if part.split("=")[0] in varying) or panel["key"]
    return {"kind": "embedding_grid", "title": T("{0}：{1} 组参数的 UMAP", name, len(panels)), "source": name,
            "scope": first["scope"],
            "reading": T("{0} 组参数：{1}", len(panels), "；".join(p["title"] for p in panels)), "panels": panels,
            "colourings": first["colourings"], "colour": first["colour"]}


def annotation_column(path, column):
    import h5py
    from zmap_analysis import _cell_labels
    from zmap_h5ad import child, frame_info

    with h5py.File(path, "r") as dataset:
        obs = child(dataset, "obs")
        n, _, _ = frame_info(obs)
        return [str(v) for v in _cell_labels(obs, n, column)]


def doublet_charts(upload_id, name, columns, compare):
    """Plot options: the distribution of each score in the new file (with the threshold tools), then the comparison."""
    import h5py
    from zmap_lexicon import lexicon_for
    from zmap_query import Query, execute
    from zmap_uploads import saved_dataset

    path = saved_dataset(UPLOADS, upload_id)
    file = {"upload_id": upload_id, "name": name}
    options = []
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        for column, label in (("doublet_score_scrublet", "Scrublet"), ("doublet_score_scdblfinder", "scDblFinder")):
            if column in columns:
                chart = execute(dataset, file, Query("obs", "distribution", column, plot="violin"), lexicon)["chart"]
                options.append({"label": T("{0} 得分分布", label), "chart": chart})
    if compare:
        options.append({"label": T("两种方法对照"), "chart": {**compare, "title": T("同一细胞在两种方法中的得分"),
                                                              "source": name, "scope": T("{0:,} 个细胞", len(compare["x"])),
                                                              "reading": T("每个点是一个细胞；颜色表示两种方法的判定是否一致。")}})
    return options


def find_annotation_source(record):
    """After a restart: the saved upload whose bytes match the annotated input."""
    from zmap_annotate import file_sha256
    from zmap_uploads import list_saved_datasets, saved_dataset

    for file in list_saved_datasets(UPLOADS):
        path = saved_dataset(UPLOADS, file["upload_id"])
        if path.stat().st_size == record.get("size") and file_sha256(path) == record.get("input_sha256"):
            return {"path": path, "file": file}
    return None


def annotation_reference_labels(path):
    """(labels per cell, column) of the file's own cell-type column, to show how it maps onto ZMAP."""
    import h5py
    from zmap_analysis import _cell_labels
    from zmap_h5ad import child
    from zmap_lexicon import lexicon_for

    try:
        with h5py.File(path, "r") as dataset:
            lexicon = lexicon_for(path, dataset)
            columns = [c for c in lexicon.resolve_role("celltype") if c.kind == "category"] or \
                [c for c in lexicon.resolve_role("cluster") if c.kind == "category"]
            if not columns:
                return None, None
            labels = _cell_labels(child(dataset, "obs"), lexicon.rows["obs"], columns[0].name)
            return [str(v) for v in labels], columns[0].name
    except (OSError, KeyError, ValueError):
        return None, None


def call_atlas(args):
    program = (HERE / "query_zmap_atlas.py").read_bytes()
    loader = ('import sys; src=sys.stdin.buffer.read(); '
              'exec(compile(src,"zmap_atlas.py","exec"), {"__name__":"__main__", "SCRIPT_SOURCE":src})')
    return c4_json([REMOTE_PYTHON, "-B", "-c", loader] + args, program)


def query_p32(args, mode):
    program = (HERE / "query_p32_expression.py").read_bytes()
    measure = "promoter" if mode == "promoter" else "rna"
    return c4_json([REMOTE_PYTHON, "-B", "-", "--measure", measure] + args, program)


def assay_scope(args):
    return {"gene": args[1], "stages": [args[i + 1] for i, value in enumerate(args) if value == "--stage"],
            "cell_type": args[args.index("--cell-type") + 1] if "--cell-type" in args else None}


def query_portal(scope, include_umap=False, include_distribution=True):
    from zmap_portal import PORTAL as PORTAL_URL, REFERENCE_SOURCE, PortalError, query

    try:
        return query(**scope, include_umap=include_umap, include_distribution=include_distribution)
    except PortalError as exc:
        return {"state": "blocked", "analysis": "portal_expression", "source": T(REFERENCE_SOURCE),
                "source_url": PORTAL_URL, "message": T("ZMAP 参考图谱 · {0}", exc)}


def portal_umap(scope):
    gene, stages, cell_type = scope.get("gene"), scope.get("stages", []), scope.get("cell_type")
    if (not isinstance(gene, str) or not gene.strip() or not isinstance(stages, list)
            or any(not isinstance(stage, str) or not re.fullmatch(r"\d+(?:\.\d+)?hpf", stage) for stage in stages)
            or (cell_type is not None and not isinstance(cell_type, str))):
        raise InputNeeded(T("请提供有效的基因和 UMAP 筛选范围。"))
    result = query_portal({"gene": gene, "stages": stages, "cell_type": cell_type},
                          include_umap=True, include_distribution=False)
    if result["state"] == "blocked":
        raise InputNeeded(result["message"])
    return result["umap"]


def portal_plots(data):
    gene = data["gene"]["gene_symbol"]
    umap = {"label": T("表达 UMAP")}
    if "umap" in data:
        umap["chart"] = data["umap"]
    else:
        umap["request"] = data["umap_request"]
    return {"umap": umap, "official": {"label": T("官网气泡图"), "chart": {
        "kind": "official", "title": T("{0} · ZMAP 参考图谱气泡图", gene), "source": data["source"],
        "source_url": data["portal_reference"]["portal_url"],
        "scope": T("官网完整分组"), "symbol": gene, "image_url": data["official_dotplot"],
        "reading": T("气泡图分别按发育时间和研究汇总表达。颜色表示平均表达量，点大小表示有表达的细胞比例。"),
    }}}


def format_timepoints(hours):
    if len(hours) <= 4:
        return "、".join(f"{hour:g} hpf" for hour in hours)
    return T("{0:g}–{1:g} hpf（{2} 个时间点）", hours[0], hours[-1], len(hours))


def dotplot_summary(distribution, limit=8):
    """Where the gene is expressed, read like the dot plot: by the share of cells expressing (dot size), then by the
    mean (colour) — so a cell type with many expressing cells is named even if a few others have a higher mean."""
    from zmap_portal import dotplot_groups

    if len(distribution) == 1:
        row = distribution[0]
        return [T("· {0}：平均表达显示值约 {1:.1f}，{2:.0%} 的细胞有表达。", row["cell_type"], row["mean_display_log_tpm"],
                  row.get("fraction_expressing", 0))]
    groups = dotplot_groups(distribution)

    def names(rows):
        shown = "、".join(T("{0}（{1:.0%}，{2:.1f}）", r["cell_type"], r.get("fraction_expressing", 0), r["mean_display_log_tpm"])
                         for r in rows[:limit])
        return shown + (T(" 等 {0} 个", len(rows)) if len(rows) > limit else "")
    lines = []
    if groups["strong"]:
        lines.append(T("· 大多数细胞表达（≥60%）：{0}", names(groups["strong"])))
    if groups["moderate"]:
        lines.append(T("· 部分细胞表达（30–60%）：{0}", names(groups["moderate"])))
    if groups["weak"]:
        lines.append(T("· 少数细胞表达（10–30%）：{0}", names(groups["weak"])))
    if not lines:
        lines.append(T("· 没有哪种细胞类型里超过 10% 的细胞有表达。"))
    lines.append(T("（括号里是表达细胞比例和平均表达显示值。）"))
    return lines


def summarize_assay(data):
    gene = data["gene"]["gene_symbol"]
    if data["analysis"] == "portal_expression":
        cell_type = data["umap_request"]["cell_type"]
        cell_scope = T("的 {0}", cell_type) if cell_type else ""
        hours = format_timepoints(data["covered_timepoints"])
        message = (T("ZMAP 参考图谱 · {0} 的 RNA 表达\n查询范围为 {1}{2}，共 {3:,} 个参考细胞。", gene, hours, cell_scope, data['n_cells']))
        distribution = data.get("expression_by_cell_type", [])
        reply = {"message": message}
        if distribution:
            reply["message"] += "\n" + "\n".join(dotplot_summary(distribution))
            reply["message"] += T("\n表达量为从官网着色估算的 log(TPM) 显示值；表达细胞比例是显示值大于 0 的细胞占比，相当于气泡图里点的大小。")
            reply["table"] = {"kind": "metadata_summary",
                              "headings": [T("细胞类型"), T("平均表达显示值（约 log(TPM)）"), T("表达细胞比例"), T("参考细胞数")],
                              "rows": [[row["cell_type"], f"{row['mean_display_log_tpm']:.1f}",
                                        f"{row.get('fraction_expressing', 0):.0%}", f"{row['n_cells']:,}"]
                                       for row in distribution]}
        return reply, portal_plots(data)
    groups = data["groups"]
    atlas = data["analysis"] == "atlas_expression"
    promoter = data["analysis"] == "promoter_accessibility"
    source = T("ZMAP 参考图谱（注册快照）") if atlas else "Zebrahub P32"
    if not groups:
        return {"message": T("{0} 未覆盖所选阶段或细胞类型。", source)}, {}

    by_type = {}
    for row in groups:
        by_type.setdefault(row["cell_type"], []).append(row)
    mean_key = "mean_cell_log1p_atac" if promoter else "mean_cell_log1p_rna"
    hours = sorted({row["hpf"] for row in groups})
    n_cells = sum(row["n_cells"] for row in groups)
    pooled = []
    for cell_type, rows in by_type.items():
        total = sum(row["n_cells"] for row in rows)
        fraction = sum(row["fraction_detected"] * row["n_cells"] for row in rows) / total
        mean = sum(row[mean_key] * row["n_cells"] for row in rows) / total
        pooled.append((cell_type, mean, fraction, total, len(rows)))
    pooled.sort(key=lambda row: (-row[1], -row[2], -row[3], row[0]))

    if promoter:
        peaks = data["promoter_peaks"]
        if not peaks:
            return {"message": T("Zebrahub 的 GRCz11 峰集合中，未找到与 {0} 启动子窗口重叠的峰。", gene)}, {}
        peak_text = "、".join(f"{peak['seqname']}:{peak['start0']}-{peak['end0']}" for peak in peaks)
        highest = max(groups, key=lambda row: row[mean_key])
        message = (T("{0} 在 Zebrahub P32 有 {1} 个启动子重叠峰（GRCz11 BED0）\n{2}\n所选组中，ATAC 平均可及性最高的是 {3} 的 {4}（{5:.3f}，{6:.1%} 的细胞有信号，共 {7:,} 个细胞）。这个分数在每个细胞内先汇总重叠峰，再归一化并计算组均值。", gene, len(peaks), peak_text, highest['timepoint'], highest['cell_type'], highest[mean_key], highest['fraction_detected'], highest['n_cells']))
    else:
        detected = sum(row[2] > 0 for row in pooled)
        message = (T("{0} 在 {1} 共覆盖 {2:,} 个细胞。覆盖的 {3} 种细胞类型里，有 {4} 种检测到 {5}。", source, format_timepoints(hours), n_cells, len(pooled), detected, gene))
        if detected:
            cell_type, mean, fraction, count, _ = pooled[0]
            rank = T("最高，为") if len(pooled) > 1 else T("为")
            message += (T("{0} 的平均 RNA 表达量{1} {2:.3f} log1p(CPM)，检出率为 {3:.1%}（{4:,} 个细胞）。", cell_type, rank, mean, fraction, count))
        if atlas:
            message += (T("\nCPM 按每个细胞的基因 UMI 除以总 UMI 再乘以一百万计算。平均表达量是各细胞的 log1p(CPM) 均值。检出率是至少记录到 1 个 UMI 的细胞比例。"))
    mean_label = T("平均 ATAC 可及性") if promoter else T("平均 RNA 表达量")
    fraction_label = T("检出率")
    headings = [T("细胞类型"), mean_label, fraction_label, T("细胞数"), T("时间点数")]
    records = [[cell_type, f"{mean:.3f}", f"{fraction:.1%}", f"{total:,}", str(n_stages)]
               for cell_type, mean, fraction, total, n_stages in pooled[:8]]
    table_note = T("表中列出排名前 8 的细胞类型。") if len(pooled) > 8 else ""
    if any(row[4] > 1 for row in pooled):
        table_note += T("同一细胞类型的数据按所选时间点合并统计。")

    plots = {}
    if not atlas:
        scope = T("{0:,} 个细胞 · {1} 个时间点", n_cells, len(hours))
        types = [row[0] for row in pooled[:8]]
        values = [[row["hpf"], label, 100 * row["fraction_detected"], row[mean_key], row["n_cells"]]
                  for label in types for row in by_type[label]]
        quantity = T("启动子可及性") if promoter else T("RNA 表达")
        plots["groups"] = {"label": T("分组气泡图"), "chart": {
            "kind": "groups", "title": f"{gene} · {quantity}", "source": source, "scope": scope,
            "symbol": gene, "fraction_label": fraction_label, "mean_label": mean_label,
            "types": types, "values": values,
            "reading": T("每个点对应一种细胞类型在一个发育时间的结果。点大小表示{0}，颜色表示{1}。", fraction_label, mean_label),
        }}
    return {"message": message, "table": {"headings": headings, "rows": records, "note": table_note}}, plots


def read_result_preview(result, run_id):
    analysis = result.get("plan", {}).get("analysis")
    preview_names = {"rna_atac_trajectory": "trajectory.tsv", "gene_report": "answer.md"}
    name = preview_names.get(analysis)
    if not name or result.get("run_id") != run_id:
        return ""
    artifact = next((item for item in result.get("artifacts", []) if item.get("name") == name), None)
    if not artifact or not 0 < artifact.get("size_bytes", 0) <= 32_768:
        return ""
    path = f"runs/{analysis}/{run_id}/{name}"
    fetched = ssh_capture(["head", "-c", "32768", path])
    if fetched.returncode or sha256(fetched.stdout).hexdigest() != artifact.get("sha256"):
        raise C4Error(T("结果文件暂时无法通过校验。"))
    return fetched.stdout.decode("utf-8", errors="replace")


def route_hint(data):
    """Best-effort label of the path a reply took, for the local usage log."""
    routing = data.get("routing") or {}
    details = data.get("data") if isinstance(data.get("data"), dict) else {}
    if routing.get("method") == "vector":
        return f"vector.{routing.get('intent')}"
    if routing.get("method") == "parser" or routing.get("via") == "parser":
        return f"parser.{routing.get('op')}"
    if data.get("local_metadata"):
        return "metadata"
    if details.get("analysis"):
        return str(details["analysis"])
    if data.get("submit_token") or data.get("run_id"):
        return "c4"
    return "reply"


def english_text(data):
    """English replies: tidy leftover Chinese punctuation in the reply's own sentences (never in data rows)."""
    data = dict(data)
    if isinstance(data.get("message"), str):
        data["message"] = polish(data["message"])
    for key in ("table", "chart"):
        part = data.get(key)
        if isinstance(part, dict):
            part = dict(part)
            for field in ("note", "title", "reading", "scope"):
                if isinstance(part.get(field), str):
                    part[field] = polish(part[field])
            data[key] = part
    return data


def query_first(question, context):
    """The structured query layer's answer for the selected upload, or None to fall back to the router."""
    try:
        from zmap_query import try_answer

        return try_answer(UPLOADS, question, context)
    except Exception:  # never let the new layer break a request; the old path still answers
        return None


def query_lookup_first(question, context):
    """The query layer's answer when it must come before the action routes: statistics per group, cells and genes
    together, a gene's detecting cells, and anything about the columns this tool predicted (「ZMAP 预测的发育阶段」).
    Everything else it answers later, after the action and plot routes have had their turn."""
    try:
        from zmap_query import try_preferred

        return try_preferred(UPLOADS, question, context)
    except Exception:
        return None


def plots_existing_projection(text, context):
    """「画映射到 ZMAP 的那张 UMAP」 on a file that was already mapped: plot obsm.X_umap_zmap, do not map again."""
    from zmap_embedding import PLOT_WORD, wants_projection_plot

    if not (PLOT_WORD.search(normalized(text)) or wants_projection_plot(text)):
        return False
    try:
        import h5py

        with h5py.File(saved_dataset(UPLOADS, context["upload_id"]), "r") as dataset:
            return "obsm" in dataset and "X_umap_zmap" in dataset["obsm"]
    except (UploadError, OSError, KeyError):
        return False


def log_turn(record):
    """Append one question to logs/dialog_log.jsonl on this computer. Set ZMAP_DIALOG_LOG=0 to turn it off."""
    if os.environ.get("ZMAP_DIALOG_LOG", "1") == "0" or not CONFIG["log"]:
        return
    try:
        line = json.dumps(record, ensure_ascii=False) + "\n"
        with LOG_LOCK:
            LOG_PATH.parent.mkdir(exist_ok=True)
            with LOG_PATH.open("a", encoding="utf-8") as stream:
                stream.write(line)
    except (OSError, TypeError, ValueError):
        pass


class Handler(BaseHTTPRequestHandler):
    timeout = 10

    def send_json(self, status, data):
        asked = getattr(self, "ask_record", None)
        self.ask_record = None
        if asked is not None and asked.get("_tab") is not None and isinstance(data, dict):
            dialog_now = self.server.dialog_for(asked["_tab"])
            if dialog_now.recalled is not None:          # say which earlier question the message was taken to answer
                from zmap_memory import note

                data = {**data, "message": note(dialog_now.recalled) + "\n" + str(data.get("message", ""))}
                dialog_now.recalled = None
        step = getattr(self, "ask_step", None) if asked is not None else None
        if step and isinstance(data, dict):           # which ASK_STEPS step answered (zmap_cards: Card.step)
            data = {**data, "routing": {**(data.get("routing") or {}), "step": step}}
        intent = getattr(self, "intent_routing", None)
        self.intent_routing = None
        if intent and isinstance(data, dict):
            data = {**data, "routing": {**(data.get("routing") or {}), "intent": intent}}
        pending = data.pop("_pending", None) if isinstance(data, dict) else None
        if pending is not None:          # a question the reply asks (zmap_questions): keep it open on this dialog
            tab = (asked or {}).get("_tab") if asked is not None else getattr(self, "current_tab", None)
            if tab is not None:
                setattr(self.server.dialog_for(tab), pending[0], pending[1])
        if asked is not None and asked.get("_tab") is not None and isinstance(data, dict) and "_topic" not in data \
                and status == 200 and route_hint(data) not in ("scope", "help", "chitchat"):
            from zmap_segment import following

            ongoing = following(self.server.dialog_for(asked["_tab"]))
            if ongoing is not None:      # 「接着：…」 on the page, with 「这是新问题」 to ask again as new
                data = {**data, "following": ongoing.name}
        routing_now = (data.get("routing") or {}) if isinstance(data, dict) else {}
        if routing_now.get("op") == "differential_expression" and data.get("export"):
            tab = (asked or {}).get("_tab") if asked is not None else getattr(self, "current_tab", None)
            if tab is not None:                  # the input of 「做 KEGG 富集」 (zmap_enrich)
                query = routing_now.get("query") or {}
                self.server.dialog_for(tab).last_de = {
                    "csv": str(data["export"]), "label": T("{0} 相对 {1}", query.get("a", "?"), query.get("b", "?")),
                    "method": "wilcoxon", "file": (data.get("dataset_context") or {}).get("name", "")}
        topic = data.pop("_topic", None) if isinstance(data, dict) else None
        if topic is not None:
            tab = (asked or {}).get("_tab") if asked is not None else getattr(self, "current_tab", None)
            holder = self.server.dialog_for(tab) if tab is not None else None
            if holder is not None:
                topic.turn = holder.turn_no
                holder.topic = topic
                from zmap_ledger import note_topic

                note_topic(holder, topic)            # kept beyond the last turns (zmap_ledger)
        if current() == "en":
            data = english_text(data)
        if asked is not None and asked.get("_tab") is not None and isinstance(data, dict):
            # Before the reply leaves: the browser may send the next message as soon as it has this one, and that
            # turn must see which questions this one answered and asked.
            from zmap_memory import end

            tab = asked["_tab"]
            end(self.server.dialog_for(tab), asked.get("_effective", asked.get("_question")), data.get("message", ""))
            if route_hint(data) != "scope" and status == 200:
                from zmap_ledger import note_dropped, note_file

                holder = self.server.dialog_for(tab)
                recent = holder.recent
                recent.append({"question": asked.get("_question"), "route": route_hint(data),
                               "reply": str(data.get("message", ""))[:400]})
                note_file(holder, asked.get("file"))
                note_dropped(holder, recent[:-6])        # leaving the recent turns: the question stays in the ledger
                del recent[:-6]
        content = json.dumps(json_safe(data), ensure_ascii=False, allow_nan=False).encode("utf-8")
        self._replied = True
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(content)
        if asked is not None:  # logged after the reply is on its way
            for key in ("_question", "_context", "_tab", "_effective"):
                asked.pop(key, None)
            asked.update(status=status, seconds=round(time.monotonic() - asked.pop("_started"), 3),
                         route=route_hint(data), reply=str(data.get("message", ""))[:300],
                         step=getattr(self, "ask_step", None))
            log_turn(asked)

    def handle_feedback(self, tab_id, payload):
        """「答得不对」 on one answer → one line in logs/feedback.jsonl (eval/from_log.py --feedback turns them into cases)."""
        question = payload.get("question")
        if not isinstance(question, str) or not question.strip():
            self.send_json(400, {"message": T("请求格式无效。")})
            return
        context = payload.get("dataset_context") if isinstance(payload.get("dataset_context"), dict) else {}
        route = payload.get("route") if isinstance(payload.get("route"), dict) else {}
        dialog = self.server.dialog_for(tab_id) if tab_id else None
        record = {
            "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "dialog": tab_id[:8] if tab_id else None,
            "question": question[:500], "note": str(payload.get("note") or "")[:300],
            "reply": str(payload.get("reply") or "")[:600], "route": route.get("method") or route.get("op"),
            "upload_id": context.get("upload_id"), "file": context.get("name"), "language": current(),
            # the turns just before it, so a follow-up such as 「7」 can be replayed with what it answered
            "before": earlier_questions(dialog.recent if dialog else [], question),
        }
        try:
            line = json.dumps(record, ensure_ascii=False) + "\n"
            with LOG_LOCK:
                FEEDBACK_PATH.parent.mkdir(exist_ok=True)
                with FEEDBACK_PATH.open("a", encoding="utf-8") as stream:
                    stream.write(line)
        except OSError:
            self.send_json(500, {"message": T("没有记下，请再试一次。")})
            return
        self.send_json(200, {"message": T("已记下。")})

    def is_local(self):
        return self.headers.get("Host") == f"127.0.0.1:{self.server.server_port}"

    def do_GET(self):
        if not self.is_local():
            self.send_error(404)
            return
        if self.path == "/session":
            self.send_json(200, {"session_key": self.server.session_key})
            return
        if self.path.startswith("/literature/figure?"):   # a paper's figure, fetched and cached by this computer
            import zmap_literature as lit
            from urllib.parse import parse_qs, urlsplit

            query = parse_qs(urlsplit(self.path).query)
            try:
                data, kind = lit.figure_image((query.get("pmcid") or [""])[0], (query.get("href") or [""])[0])
            except lit.LiteratureError:
                self.send_error(404)
                return
            self.send_response(200)
            self.send_header("Content-Type", kind)
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "private, max-age=86400")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.end_headers()
            self.wfile.write(data)
            return
        if self.path == "/":
            content = self.server.page
            content_type = "text/html; charset=utf-8"
        elif self.path in PUBLIC_FILES:
            name, content_type = PUBLIC_FILES[self.path]
            try:
                content = (HERE / name).read_bytes()
            except FileNotFoundError:
                self.send_error(404)
                return
        else:
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Security-Policy",
                         "default-src 'none'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; "
                         "img-src 'self' data: blob: https://pub-dbadc2c623224cb58d93cfa3b950fef5.r2.dev; "
                         "connect-src 'self'; form-action 'self'; base-uri 'none'")
        self.end_headers()
        self.wfile.write(content)

    def do_POST(self):
        """Every request gets a JSON answer: an error inside a step is logged (logs/errors.log) and reported,
        instead of a dropped connection the page can only call 「本机服务没有响应」."""
        self._replied = False
        try:
            self.handle_post()
        except Exception as exc:  # noqa: BLE001
            import traceback

            try:
                LOG_PATH.parent.mkdir(exist_ok=True)
                with (LOG_PATH.parent / "errors.log").open("a", encoding="utf-8") as stream:
                    stream.write(time.strftime("%Y-%m-%dT%H:%M:%S ") + self.path + "\n" + traceback.format_exc() + "\n")
            except OSError:
                pass
            if getattr(self, "_replied", False):
                return
            self.ask_record = None
            try:
                self.send_json(500, {"message": T("这一步出错了（{0}：{1}），详细信息记在 logs/errors.log。原文件没有改动。",
                                                  type(exc).__name__, str(exc)[:200])})
            except Exception:  # noqa: BLE001
                pass

    def handle_post(self):
        key = self.headers.get("X-ZMAP-Session", "")
        origin = self.headers.get("Origin")
        if not self.is_local():
            self.send_json(403, {"message": T("请从本地 ZMAP 页面操作。")})
            return
        if origin is not None and origin != f"http://127.0.0.1:{self.server.server_port}":
            self.send_json(403, {"message": T("请求来源无效。")})
            return
        if not key.isascii() or not secrets.compare_digest(key, self.server.session_key):
            self.send_json(403, {"code": "session_expired", "message": T("本地服务已重启，页面正在重新连接。")})
            return
        tab_id = self.headers.get("X-ZMAP-Dialog", "")
        self.current_tab = tab_id
        page_language = self.headers.get("X-ZMAP-Lang")
        set_language(page_language if page_language in ("zh", "en") else "zh")
        if tab_id and not re.fullmatch(r"[0-9a-f]{32}", tab_id):
            self.send_json(400, {"message": T("对话标识无效。")})
            return
        if self.path == "/upload":
            self.handle_upload()
            return
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if not 0 < size <= 8192:
                raise ValueError("Invalid message size.")
            payload = json.loads(self.rfile.read(size))
            if not isinstance(payload, dict):
                raise ValueError("Expected an object.")
        except (ValueError, TypeError, UnicodeError):
            self.send_json(400, {"message": T("请求格式无效。")})
            return
        if self.path == "/ask" and isinstance(payload.get("text"), str):
            # Answer in the language of the question; a reply such as 「1」 or "ZMAP" keeps the dialog's language.
            dialog = self.server.dialog_for(tab_id)
            language = detect(payload["text"], fallback=dialog.language or current())
            dialog.language = language
            set_language(language)
        if self.path == "/upload/delete":
            from zmap_uploads import delete_dataset

            try:
                name = delete_dataset(UPLOADS, payload.get("upload_id"))
            except (UploadError, OSError):
                self.send_json(404, {"message": T("找不到这份已上传的数据。")})
                return
            for dialog in [self.server.dialog, *getattr(self.server, "dialogs", {}).values()]:
                if (getattr(dialog, "pending_save", None) or {}).get("upload_id") == payload.get("upload_id"):
                    dialog.pending_save = None
            self.send_json(200, {"message": T("已删除 {0}。", name)})
            return
        if self.path in ("/upload/list", "/upload/summary", "/upload/table"):
            self.handle_saved_upload(payload)
            return
        if self.path == "/gene_panels":
            self.handle_gene_panels(payload)
            return
        if self.path == "/feedback":
            self.handle_feedback(tab_id, payload)
            return
        if self.path == "/filter":
            self.handle_filter(payload)
            return
        if self.path == "/ask" and isinstance(payload.get("text"), str):
            context = payload.get("dataset_context") if isinstance(payload.get("dataset_context"), dict) else {}
            gene_context = payload.get("gene_context") if isinstance(payload.get("gene_context"), dict) else {}
            self.ask_record = {"_started": time.monotonic(), "_question": payload["text"], "_context": context, "_tab": tab_id,
                               "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
                               "dialog": tab_id[:8], "text": payload["text"][:500], "file": context.get("name"),
                               "context": {key: context.get(key) for key in ("table", "column", "gene") if context.get(key)},
                               "gene_context": gene_context.get("gene")}
            self.ask_step = "memory"
            # A short reply may answer a question asked a few turns back (zmap_memory).
            from zmap_memory import begin, recall, which_answer, which_question

            memory = self.server.dialog_for(tab_id)
            begin(memory)
            replay = which_answer(memory, payload["text"]) if memory.pending_which else None
            if replay is not None:
                payload["text"] = replay
            else:
                outcome, found = recall(memory, payload["text"])
                if outcome == "ask":
                    self.ask_record["_effective"] = payload["text"]
                    self.send_json(200, {"message": which_question(found, payload["text"]), "local_metadata": True,
                                         "routing": {"method": "which_question"}})
                    return
            self.ask_record["_effective"] = payload["text"]
        if self.path == "/ask" and isinstance(payload.get("text"), str):
            swapped = label_followup(self.server.dialog_for(tab_id), payload["text"], payload.get("dataset_context"))
            if swapped is not None:              # 「how about the WT?」 after a question about RA: that question for WT
                if getattr(self, "ask_record", None) is not None:
                    self.ask_record["_effective"] = swapped
                    self.ask_record["label_followup"] = swapped
                payload["text"] = swapped
            # The rule-based steps, in priority order (ASK_STEPS). The first one that answers ends the request;
            # what none of them takes goes on to the ZMAP / C4 router below.
            ask = Ask(tab_id, payload["text"], payload.get("dataset_context"), payload.get("gene_context"),
                      self.server.dialog_for(tab_id), payload.get("new_topic") is True)
            self.current_tab = tab_id
            for name, step in ASK_STEPS:
                self.ask_step = name
                if step(self, ask):
                    return
            self.ask_step = "router"

        if self.path == "/umap":
            try:
                self.send_json(200, {"chart": portal_umap(payload)})
            except InputNeeded as exc:
                self.send_json(400, {"message": str(exc)})
            return
        if self.path not in ("/ask", "/submit", "/status", "/result"):
            self.send_json(404, {"message": T("未知请求。")})
            return
        assay_query = False
        gene_topic = payload.get("gene_context")
        gene_topic = gene_topic if isinstance(gene_topic, dict) else {}
        forced = None
        if self.path == "/ask" and isinstance(payload.get("text"), str):
            forced, payload["text"] = self.source_step(payload["text"], payload.get("dataset_context"), tab_id)
            if forced == "asked":
                return
            if forced == "upload":
                self.answer_upload(payload["text"], payload.get("dataset_context"))
                return
            if forced == "presence":
                self.answer_presence(payload["text"], payload.get("dataset_context"), tab_id)
                return
            assay_query = forced == "reference"
        if self.path == "/ask" and isinstance(payload.get("text"), str) and forced is None:
            plot = self.try_upload_plot(payload["text"], payload.get("dataset_context"))
            if plot is not None:
                self.send_json(200, plot)
                return
        if self.path == "/ask" and isinstance(payload.get("text"), str) and forced != "reference":
            question = payload["text"]
            context = payload.get("dataset_context")
            request = metadata_request(question, context)
            uploaded_followup = isinstance(context, dict) and bool(context.get("gene")) and gene_topic.get("source") in (None, "upload")
            assay_query = use_assay_route(question, request, uploaded_followup)
            if not assay_query:
                if UPLOADED_SCOPE.search(question) and (not request or request[0] == "gene_expression"):
                    if VIEWS["umap"].search(question) or (EXPRESSION.search(question) and GROUPED_EXPRESSION.search(question)):
                        self.send_json(200, {"local_metadata": True,
                                            "message": T("这条问题指向已上传文件。目前这里可查单个基因的全文件表达。如要看参考分布，可以问「tent5ba 在 ZMAP 参考图谱里的表达」。")})
                        return
                    if not request and EXPRESSION.search(question) and not re.search(r"差异表达|differential expression", question, re.I):
                        request = "gene_expression", normalized(question).replace("\x60", "")
                if request is not None:
                    self.handle_metadata_question(question, request, context)
                    return
                vector = self.try_query_layer(question, context) or self.try_vector(question, context)
                if vector is not None:
                    self.send_json(200, {**vector, "local_metadata": True})
                    return
        dialog = self.server.dialog_for(tab_id)
        if self.path == "/submit" and isinstance(payload.get("token"), str):
            self.send_json(*submit_in_background(dialog, payload["token"]))
            return
        if self.path in ("/status", "/result"):
            pending = background_reply(dialog, payload.get("run_id"))
            if pending is not None:
                self.send_json(*pending)
                return
        if not dialog.lock.acquire(timeout=LOCK_WAIT):
            self.send_json(200, {"message": T("这个对话里上一步还在等 C4 返回（通常几秒到一两分钟）。不用 C4 的问题可以照常问；这一条请稍后再发一次。")})
            return
        status = 200
        unmatched = False
        gene_needed = False
        try:
            dialog = self.server.dialog_for(tab_id)
            if self.path == "/ask":
                message = payload.get("text")
                if not isinstance(message, str) or not message.strip():
                    raise InputNeeded(T("请先说一句分析需求。"))
                context = payload.get("dataset_context")
                hinted_gene = gene_topic.get("gene")
                if not isinstance(hinted_gene, str) and isinstance(context, dict):
                    hinted_gene = context.get("gene")
                answer = dialog.ask(message, hinted_gene)
            elif self.path == "/submit":
                token = payload.get("token")
                answer = dialog.submit(token if isinstance(token, str) else "")
            elif payload.get("run_id") and payload["run_id"] != dialog.run_id:
                answer = {"code": "run_changed", "message": T("当前对话已切换到另一个结果。")}
            else:
                answer = dialog.lookup(self.path[1:])
        except NoMatchingWorkflow as exc:
            unmatched = self.path == "/ask"
            answer = {"message": str(exc), "run_id": dialog.run_id}
        except InputNeeded as exc:
            gene_needed = isinstance(exc, GeneNeeded) and self.path == "/ask"
            answer = {"message": str(exc), "run_id": dialog.run_id}
        except C4Error as exc:
            status = 502
            answer = {"message": str(exc), "run_id": dialog.run_id}
        finally:
            dialog.lock.release()
        if gene_needed:
            layer = self.try_query_layer(payload["text"], payload.get("dataset_context"))
            if layer is not None:
                self.send_json(200, layer)
                return
            if self.try_intent(tab_id, payload["text"], payload.get("dataset_context"), "gene_needed"):
                return
        if unmatched and not assay_query:
            layer = self.try_query_layer(payload["text"], payload.get("dataset_context"))
            if layer is None and self.try_intent(tab_id, payload["text"], payload.get("dataset_context"), "unmatched"):
                return
            react = layer or self.try_react(payload["text"], payload.get("dataset_context"), answer["message"])
            if react is not None:
                self.send_json(200, {**react, "local_metadata": True})
                return
        self.send_json(status, answer)

    def source_step(self, question, context, tab_id):
        """Decide whether a gene question is about the selected upload or the ZMAP reference.

        Returns (decision, question): decision is None (let the usual routing decide), "upload", "reference",
        or "asked" (a clarifying question was sent). After the user answers, the original question comes back.
        """
        engine = CONFIG.get("router_engine")
        if engine == "off":
            return None, question
        from zmap_router import SOURCE_QUESTION, source_answer

        dialog = self.server.dialog_for(tab_id)
        if dialog.pending_source and engine == "first":
            pending, dialog.pending_source = dialog.pending_source, None
            answer = source_answer(question)
            if answer:
                dialog.source_pref = answer
                return answer, pending
        decision = self.decide_source(question, context, dialog)
        if decision == "ask":
            dialog.pending_source = question
            self.send_json(200, {"message": T(SOURCE_QUESTION, (context or {}).get("name", "")),
                                 "local_metadata": True, "routing": {"method": "source_question"}})
            return "asked", question
        return decision, question

    def decide_source(self, question, context, dialog):
        from zmap_query import upload_evidence
        from zmap_router import decide_source, read_cues

        if not isinstance(context, dict) or not context.get("upload_id"):
            return None
        text = unicodedata.normalize("NFKC", question).strip()
        lower = text.casefold()
        try:
            gene_text = re.sub(r"(\d+(?:\.\d+)?|[一二三四五六七八九十]+)\s*(?:hpf|小时)", " ", text, flags=re.I)
            cell_type, gene_text = extract_cell_type(gene_text, dialog.aliases)
            gene = extract_gene(gene_text, dialog.genes)
            slots = bool(cell_type or extract_stages(lower))
        except InputNeeded:
            return None
        if not gene:
            return None
        view = next((name for name, pattern in VIEWS.items() if pattern.search(text)), None)
        try:
            evidence = upload_evidence(UPLOADS, question, context, gene)
        except Exception:
            return None
        if evidence is None:
            return None
        schema_mention, in_file, recognised = evidence
        return decide_source(lower, read_cues(lower, view, True), True, True, schema_mention, in_file, dialog.source_pref,
                             previous=dialog.draft.get("workflow"), other_signals=recognised or slots)

    def try_harmony(self, tab_id, text, context):
        import h5py
        from zmap_harmony import NotHarmony, answer, harmony_plan, question, wants_harmony
        from zmap_harmony import notes as harmony_notes

        dialog = self.server.dialog_for(tab_id)

        def ask(context_now, plan, message=None):
            dialog.pending_harmony = (context_now, plan)
            self.send_json(200, {"message": message or question(plan), "local_metadata": True,
                                 "routing": {"method": "harmony_question"}})
            return True

        from zmap_harmony import explains_methods, label_of, methods_comparison

        if explains_methods(text):                  # 「三种方法有什么区别」 is a question, not a run
            message = methods_comparison()
            if dialog.pending_harmony is not None:
                message += "\n" + T("刚才 {0} 的参数确认还在：回复「确认」开始，或说「用 scVI」「用 Scanorama」换方法。",
                                     label_of(dialog.pending_harmony[1]["harmony"]))
            self.send_json(200, {"message": message, "local_metadata": True, "routing": {"method": "harmony_explain"}})
            return True
        from zmap_harmony import chain_after, wants_all_methods

        asking, dialog.pending_harmony = dialog.pending_harmony, None
        if asking is not None and wants_all_methods(text):        # 「三种都试」 while confirming one of them
            context_then, plan = asking
            plan["chain"] = chain_after(plan)
            return ask(context_then, plan)
        if asking is not None:                      # 「计算前请确认参数」
            context_then, plan = asking
            try:
                reply, plan = answer(plan, text)
                if reply == "changed":
                    question(plan)                  # checks the plan still builds
            except NotHarmony as exc:
                return ask(context_then, plan, str(exc))
            if reply == "confirm":
                self.handle_annotate(tab_id, context_then, embedding_plan=plan)
                return True
            if reply == "changed":
                try:
                    plan["notes"] = harmony_notes(current_upload(UPLOADS, "", context_then)[0], plan)
                except (MetadataInput, OSError, KeyError):
                    pass
                return ask(context_then, plan)
            if reply == "cancel":
                self.send_json(200, {"message": T("好的，没有去批次。"), "local_metadata": True,
                                     "routing": {"method": "harmony_question"}})
                return True
        everything = wants_all_methods(text) and bool(re.search(
            r"批次|方法|harmony|scanorama|scvi|(?<![a-z])(?:batch|method|methods|integrat\w*)(?![a-z])", normalized(text)))
        if not (wants_harmony(text) or everything):
            return False
        if not (isinstance(context, dict) and context.get("upload_id")):
            self.send_json(200, {"message": T("请先在「已上传的数据」里选中一份 h5ad 文件，再说「去除批次效应」。"),
                                 "local_metadata": True, "routing": {"method": "harmony_question"}})
            return True
        try:
            path, file = current_upload(UPLOADS, "", context)
            with h5py.File(path, "r") as dataset:
                plan = harmony_plan(path, dataset, text)
            if everything:
                plan["chain"] = chain_after(plan)
            plan["notes"] = harmony_notes(path, plan)
            question(plan)
        except (MetadataInput, NotHarmony, OSError) as exc:
            self.send_json(200, {"message": str(exc), "local_metadata": True, "routing": {"method": "harmony_question"}})
            return True
        return ask(context, plan)

    def try_enrichment(self, tab_id, text, context):
        """「做 KEGG / GO / Reactome 富集」「GSEA」: on the last DE table, a pasted gene list or a ZMAP cell type's
        markers; the plan is confirmed first, then it runs here (zmap_enrich)."""
        import zmap_enrich as en

        dialog = self.server.dialog_for(tab_id)
        routing = {"method": "enrichment"}

        def ask(plan, lead=""):
            dialog.pending_enrichment = plan
            problem = en.check(plan)
            message = "\n".join(x for x in (lead, en.question(plan), problem and T("注意：{0}", problem)) if x)
            self.send_json(200, {"message": message, "local_metadata": True, "routing": {**routing, "op": "question"}})
            return True

        plan = dialog.pending_enrichment
        if plan is not None:
            if en.CANCEL.match(text):
                dialog.pending_enrichment = None
                self.send_json(200, {"message": T("已取消通路富集。"), "local_metadata": True,
                                     "routing": {**routing, "op": "cancel"}})
                return True
            if en.CONFIRM.match(text):
                problem = en.check(plan)
                if problem:
                    return ask(plan, T("还不能开始：{0}", problem))
                dialog.pending_enrichment = None
                try:
                    data, summary = en.run(plan)
                except en.EnrichmentError as exc:
                    self.send_json(200, {"message": T("通路富集没有完成：{0}", exc), "local_metadata": True,
                                         "routing": {**routing, "op": "failed"}})
                    return True
                except (OSError, ValueError, KeyError, MemoryError) as exc:
                    self.send_json(200, {"message": T("通路富集没有完成（{0}：{1}）。", type(exc).__name__, exc),
                                         "local_metadata": True, "routing": {**routing, "op": "failed"}})
                    return True
                stamp = time.strftime("%Y%m%d-%H%M%S")
                message, table, options, _ = en.reply(plan, data, stamp, summary)
                dialog.last_enrichment = {"plan": plan, "data": data}
                reply = {"message": message, "local_metadata": True, "routing": {**routing, "op": "result"}}
                if table:
                    reply["table"] = table
                if len(options) == 1:
                    reply["chart"] = options[0]["chart"]
                elif options:
                    reply["plot_options"], reply["plot_start"] = options, 0
                self.send_json(200, reply)
                return True
            if en.update(plan, text):
                return ask(plan, T("已修改："))
            if not en.wants_enrichment(text):
                return False                   # another question: the plan stays open
        if not en.wants_enrichment(text):
            return False
        from zmap_markers import MarkersUnavailable, find_types, table as marker_table

        genes = en.genes_in(text, dialog.genes)
        types = find_types(text)
        try:
            if len(genes) >= en.MIN_GENES:
                plan = en.plan_from_genes(genes)
            elif types and (re.search(r"marker|标记|zmap|参考", text, re.I) or dialog.last_de is None):
                level, name = types[0]
                rows = marker_table(level)[name]
                plan = en.plan_from_markers(level, name, [r["gene"] for r in rows])
            elif dialog.last_de and Path(dialog.last_de["csv"]).is_file():
                plan = en.plan_from_de(dialog.last_de)
            else:
                self.send_json(200, {"message": en.need_input(), "local_metadata": True,
                                     "routing": {**routing, "op": "need_input"}})
                return True
        except (en.EnrichmentError, MarkersUnavailable, KeyError, OSError) as exc:
            self.send_json(200, {"message": str(exc) or T("没有找到可以做富集的基因。"), "local_metadata": True,
                                 "routing": {**routing, "op": "need_input"}})
            return True
        en.update(plan, text, first=True)      # 「做 GO 富集」「只用 KEGG」: the first message can already set the plan
        return ask(plan)

    def try_qc(self, tab_id, text, context):
        """「去掉低质量的细胞和基因」: the four scanpy QC metrics as violins with draggable thresholds; saving
        writes a filtered copy (zmap_qc)."""
        import h5py
        import zmap_qc

        if not zmap_qc.wants_qc(text):
            return False
        if not (isinstance(context, dict) and context.get("upload_id")):
            self.send_json(200, {"message": T("请先在「已上传的数据」里选中一份 h5ad 文件，再说「去掉低质量的细胞和基因」。"),
                                 "local_metadata": True, "routing": {"method": "qc", "op": "need_file"}})
            return True
        try:
            path, file = current_upload(UPLOADS, "", context)
            name = file.get("name") if isinstance(file, dict) else str(file)
            with h5py.File(path, "r") as dataset:
                chart, summary = zmap_qc.chart(dataset, context["upload_id"], name, text)
                try:                               # zmap_pitfalls: one fixed threshold over several samples
                    from zmap_differential import obs_columns
                    from zmap_pitfalls import qc_view

                    qc_warnings = qc_view(obs_columns(dataset)[0])
                except Exception:  # noqa: BLE001
                    qc_warnings = []
        except zmap_qc.QCError as exc:
            self.send_json(200, {"message": str(exc), "local_metadata": True, "routing": {"method": "qc", "op": "error"}})
            return True
        except (UploadError, OSError, KeyError, ValueError, TypeError) as exc:
            self.send_json(200, {"message": T("没能读取这份文件的计数矩阵（{0}）。", type(exc).__name__), "local_metadata": True,
                                 "routing": {"method": "qc", "op": "error"}})
            return True
        start = {panel["key"]: panel["threshold"] for panel in chart["panels"]}
        from zmap_pitfalls import block

        message = zmap_qc.message(name, summary, start) + ("\n" + block(qc_warnings) if qc_warnings else "")
        self.send_json(200, {"message": message, "chart": chart, "local_metadata": True,
                             "routing": {"method": "qc", "op": "view"}})
        return True

    def try_preprocess(self, tab_id, text, context):
        """「预处理」「normalize 一下」: confirm the raw counts and the normalize / log1p / HVG / scale settings first."""
        import h5py
        from zmap_harmony import CANCEL, CONFIRM
        from zmap_preprocess import NotPreprocess, asks_state, plan_for, question, state_answer, update, wants_preprocess

        dialog = self.server.dialog_for(tab_id)

        def ask(context_now, plan, message=None):
            dialog.pending_preprocess = (context_now, plan)
            self.send_json(200, {"message": message or question(plan), "local_metadata": True,
                                 "routing": {"method": "preprocess_question"}})
            return True

        asking, dialog.pending_preprocess = getattr(dialog, "pending_preprocess", None), None
        if asking is not None:
            context_then, plan = asking
            lower = normalized(text)
            try:                                    # 「no scaling」 is a change, not a 「no」
                if update(plan, text):
                    return ask(context_then, plan)
            except NotPreprocess as exc:
                return ask(context_then, plan, str(exc) + "\n\n" + question(plan))
            if CANCEL.search(lower):
                self.send_json(200, {"message": T("好的，没有预处理。"), "local_metadata": True,
                                     "routing": {"method": "preprocess_question"}})
                return True
            if CONFIRM.search(lower):
                self.handle_annotate(tab_id, context_then, preprocess_plan=plan)
                return True
        if not (wants_preprocess(text) or asks_state(text)):
            return False
        if not (isinstance(context, dict) and context.get("upload_id")):
            self.send_json(200, {"message": T("请先在「已上传的数据」里选中一份 h5ad 文件，再说「预处理」。"),
                                 "local_metadata": True, "routing": {"method": "preprocess_question"}})
            return True
        try:
            path, file = current_upload(UPLOADS, "", context)
            with h5py.File(path, "r") as dataset:
                if asks_state(text):
                    from zmap_preprocess import inspect

                    self.send_json(200, {"message": state_answer(file["name"], inspect(dataset)), "local_metadata": True,
                                         "routing": {"method": "preprocess_state"}})
                    return True
                plan = plan_for(dataset, text)
        except (MetadataInput, NotPreprocess, OSError) as exc:
            self.send_json(200, {"message": str(exc), "local_metadata": True, "routing": {"method": "preprocess_question"}})
            return True
        return ask(context, plan)

    def try_literature(self, tab_id, text, context, gene_context=None):
        """「cdx4 在尾芽的表达，文献怎么说」: the query is shown and confirmed, then Europe PMC (else PubMed) is searched;
        the abstracts' own sentences, a summary the local model writes from them only, and ZMAP next to them."""
        import zmap_literature as lit
        from zmap_harmony import CANCEL, CONFIRM
        from zmap_topics import current as current_topic

        dialog = self.server.dialog_for(tab_id)
        routing = {"method": "literature"}
        last = getattr(dialog, "literature_last", None)
        topic = current_topic(dialog)
        on_literature = last is not None and topic is not None and topic.kind == "literature"

        def ask(request, message=None):
            dialog.pending_literature = request
            body = lit.describe(request)
            self.send_json(200, {"message": (message + "\n\n" + body) if message else body, "local_metadata": True,
                                 "routing": {**routing, "op": "question"}})
            return True

        def among():
            message, hits = lit.among(last["found"], last["request"], text, dialog.genes, last.get("texts"), last.get("zfin"))
            last["among"] = hits                     # 「Do they support each other?」 is then about these
            self.send_json(200, {"message": message, "local_metadata": True, "routing": {**routing, "op": "among"}})
            return True

        waiting, dialog.pending_literature = getattr(dialog, "pending_literature", None), None
        if waiting is not None:
            lower = normalized(text)
            if last is not None and lit.asks_among(text):
                dialog.pending_literature = waiting      # 「哪两篇显示…」 asks about the last results; the draft stays
                return among()
            if lit.update(waiting, text, dialog.genes):
                return ask(waiting)
            if CANCEL.search(lower):
                self.send_json(200, {"message": T("好的，没有搜索文献。"), "local_metadata": True, "routing": {**routing, "op": "cancel"}})
                return True
            if CONFIRM.search(lower) or re.fullmatch(r"\s*(?:搜吧|搜|搜索|开始搜|search|go ahead)\s*[。.!！]?\s*", text, re.I):
                return self.run_literature(dialog, text, waiting)
            if not lit.wants_literature(text):
                dialog.pending_literature = waiting      # something else in between: the draft waits
                return False
        import zmap_zfin

        if zmap_zfin.wants_zfin(text):                  # 「ZFIN 里 cdx4 在哪里表达」: the curated annotations, local
            genes = lit._genes(text, dialog.genes)
            if not genes and isinstance(gene_context, dict) and gene_context.get("gene"):
                genes = [dialog.genes.get(str(gene_context["gene"]).casefold(), gene_context["gene"])]
            if not genes and last is not None and last["request"]["genes"]:
                genes = last["request"]["genes"][:1]
            if not genes:
                self.send_json(200, {"message": T("请说要查的基因，例如「ZFIN 里 cdx4 在哪里表达」。"), "local_metadata": True,
                                     "routing": {**routing, "op": "zfin_need_gene"}})
                return True
            try:
                answer = zmap_zfin.answer(genes[0])
            except zmap_zfin.ZfinError as exc:
                answer = {"message": str(exc)}
            self.send_json(200, {**answer, "local_metadata": True, "routing": {**routing, "op": "zfin", "gene": genes[0]}})
            return True
        pronoun = re.search(r"这些|它们|这几篇|这两篇|(?<![a-z])(?:they|them|these|those|this\s+papers|each\s+other)(?![a-z])", text, re.I)
        if last is not None and lit.wants_study_map(text) and (on_literature or lit.wants_literature(text) or pronoun
                                                               or lit.asks_among(text) or re.search(r"研究|论文|文献|studies|papers", text, re.I)):
            # 「画一下这些研究的逻辑图」: who cites whom, and what they say at the same place; 「Do they support each
            # other?」 right after a list: those papers
            only = last.get("among") if pronoun and len(last.get("among") or ()) >= 2 else None
            message, chart = lit.study_map(last["found"], last["request"], text, dialog.genes, last.get("texts"), only=only)
            reply = {"message": message, "local_metadata": True, "routing": {**routing, "op": "map"}}
            if chart:
                reply["chart"] = chart
            self.send_json(200, reply)
            return True
        number = lit.paper_ref(text, last["found"]) if last is not None else None
        if number is None and last is not None and last.get("focus") and (lit.THIS_PAPER.search(text) or
                                                                          (lit.figure_number(text) and on_literature)):
            number = last["focus"]                    # 「这篇的图 1」「what does figure 1 show」 after a paper
        if number is not None and last is not None:
            last["focus"] = number
        figure_no = lit.figure_number(text) if last is not None else None
        if number is not None and figure_no is not None:
            texts = last.setdefault("texts", {})          # 「PMID … 的 figure 1 讲了什么」: the figure and the sentences citing it
            shown, intro = lit.figure_story(last["found"], texts, number, figure_no)
            reply = {"message": intro, "local_metadata": True, "routing": {**routing, "op": "figure", "figures": len(shown)}}
            if shown:
                reply["figures"] = lit.figure_cards(last["found"], texts, shown)
            self.send_json(200, reply)
            return True
        if last is not None and lit.wants_figures(text) and (on_literature or number is not None or lit.wants_literature(text)
                                                             or (re.search(r"(?<![a-z])figures?(?![a-z])|插图|原图", text, re.I)
                                                                 and not re.search(r"zmap|umap|参考图谱|my\s+data|我的数据", text, re.I))):
            texts = last.setdefault("texts", {})          # 「第 3 篇的图」「cdx4 在尾芽的图」「看图」
            shown, intro = lit.figures_for(last["found"], texts, last["request"], text, dialog.genes, number)
            reply = {"message": intro, "local_metadata": True, "routing": {**routing, "op": "figures", "figures": len(shown)}}
            if shown:
                reply["figures"] = lit.figure_cards(last["found"], texts, shown)
            self.send_json(200, reply)
            return True
        if number is not None and (on_literature or lit.wants_literature(text)):
            self.send_json(200, {"message": lit.paper_detail(last["found"], number), "local_metadata": True,
                                 "routing": {**routing, "op": "paper"}})
            return True
        if last is not None and lit.asks_among(text) and (on_literature or lit.wants_literature(text)):
            return among()
        if on_literature and not lit.wants_literature(text):
            request = copy.deepcopy(last["request"])     # 「只看 2015 年以后」「加上 RA」 right after a search
            if re.search(r"只看|只要|只搜|加上|加入|去掉|不要|预印本|\d{4}\s*年|最近|篇|(?<![a-z])(?:only|since|after|before|add|remove|"
                         r"without|preprints?|papers)(?![a-z])", text, re.I) and lit.update(request, text, dialog.genes):
                return ask(request, T("在上一次检索的基础上改："))
        map_first = last is None and lit.wants_study_map(text)   # 「画 cdx4 研究的逻辑图」 before any search: search first
        if not (lit.wants_literature(text) or map_first):
            return False
        if CONFIG.get("literature", "on") == "off":
            self.send_json(200, {"message": T("文献检索已在 config.json 里关闭（literature: off）。"), "local_metadata": True,
                                 "routing": {**routing, "op": "off"}})
            return True
        fallback = None
        if isinstance(gene_context, dict) and gene_context.get("gene"):
            fallback = dialog.genes.get(str(gene_context["gene"]).casefold(), gene_context["gene"])
        elif topic is not None and topic.kind == "literature" and last is not None and last["request"]["genes"]:
            fallback = last["request"]["genes"][0]
        request = lit.parse(text, dialog.genes, fallback)
        if lit.empty(request):
            genes, types, mode = lit.from_recent(dialog.recent, dialog.genes)   # 「文献怎么说」 about the last answer
            if genes or types:
                request.update(genes=genes, types=types, gene_mode=mode, words=[], zebrafish=True)
                return ask(request, T("按上一个问题来搜："))
            self.send_json(200, {"message": lit.need_terms(), "local_metadata": True, "routing": {**routing, "op": "need_terms"}})
            return True
        if map_first:
            return ask(request, T("研究关系图要先有一次文献检索；搜完后说「画研究关系图」。"))
        return ask(request)

    def run_literature(self, dialog, text, request):
        import zmap_literature as lit
        import zmap_parser

        try:
            found = lit.search(request)
        except lit.LiteratureError as exc:
            dialog.pending_literature = request          # 「确认」 again once the network is back
            self.send_json(200, {"message": T("没能搜索文献：{0}\n联网后回复「确认」可以再试。", exc), "local_metadata": True,
                                 "routing": {"method": "literature", "op": "error"}})
            return True
        found = lit.verify_methods(found, request)  # 「用 single cell 的」: each paper checked for using it
        try:                                        # open-access full texts: Results and figure legends, and figures
            limit = int(CONFIG.get("literature_fulltext", lit.FULLTEXT_PAPERS))
        except (TypeError, ValueError):
            limit = lit.FULLTEXT_PAPERS
        texts = lit.read_fulltexts(found["papers"], limit, clear="checked" not in found) if limit > 0 else {}
        items = lit.evidence(found["papers"], request, texts)
        lines = []
        if items:
            try:
                with zmap_parser.local_decide() as decide:
                    lines = lit.summarize(text, request, found["papers"], items, decide, dialog.genes)
            except Exception:  # noqa: BLE001 — the model is optional: the sentences are shown anyway
                lines = []
        comparison, facts, zfin_rows, zfin_line = [], {}, None, ""
        if len(request["genes"]) == 1:                # ZFIN's curated annotations (downloaded once, then local)
            import zmap_zfin

            try:
                zfin_rows = zmap_zfin.annotations(request["genes"][0])
                zfin_line = zmap_zfin.summary_line(request["genes"][0], zfin_rows)
            except zmap_zfin.ZfinError as exc:
                zfin_line = T("· ZFIN：{0}", exc)
        if len(request["genes"]) == 1 and found["papers"]:
            try:
                zmap = query_portal({"gene": request["genes"][0], "stages": [], "cell_type": None}, include_distribution=True)
                comparison, facts = lit.compare(request["genes"][0], found["papers"], request,
                                                zmap.get("expression_by_cell_type") or [], texts,
                                                [r for r in zfin_rows or [] if zmap_zfin.in_zmap_time(r)])
            except Exception:  # noqa: BLE001 — no ZMAP portal (offline): the papers alone
                comparison, facts = [], {}
        chart = facts.pop("chart", None) if isinstance(facts, dict) else None
        if chart and chart["rows"]:
            comparison = [T("## 和 ZMAP 对照：")]      # the chart shows the three groups; the lists stay for follow-ups
        dialog.literature_last = {"request": copy.deepcopy(request), "found": found, "texts": texts,
                                  "zfin": [r for r in zfin_rows or [] if zmap_zfin.in_zmap_time(r)] if zfin_rows else []}
        reply = {"message": lit.report(text, request, found, items, lines, comparison, texts, zfin_line), "local_metadata": True,
                 "routing": {"method": "literature", "op": "result", "source": found["source"], "papers": len(found["papers"]),
                             "evidence": len(items), "summary_lines": len(lines), "fulltexts": len(texts)},
                 "_topic": lit.topic(request, found, facts)}
        if found["papers"]:
            reply["table"] = lit.table(found)
        if chart and chart["rows"]:
            reply["chart"] = chart
        self.send_json(200, reply)
        return True

    def try_differential(self, tab_id, text, context):
        """Differential expression (「RA 和 WT 的差异表达」) and abundance (「细胞比例有没有变化」): the comparison, the
        method, its parameters and (for expression) the plots are confirmed first; then Wilcoxon or propeller here,
        pseudobulk / Milo / scCODA on C4."""
        import h5py
        import zmap_de
        import zmap_differential as zda
        from zmap_differential import NotDifferential
        from zmap_harmony import CANCEL, CONFIRM

        dialog = self.server.dialog_for(tab_id)

        def ask(context_now, plan, message=None):
            dialog.pending_differential = (context_now, plan)
            module = zmap_de if plan["kind"] == "de" else zda
            text_now = module.question(plan) if message is None else message + "\n\n" + module.question(plan)
            self.send_json(200, {"message": text_now, "local_metadata": True, "routing": {"method": "differential_question"}})
            return True

        asking, dialog.pending_differential = getattr(dialog, "pending_differential", None), None
        if asking is not None:
            context_then, plan = asking
            module = zmap_de if plan["kind"] == "de" else zda
            lower = normalized(text)
            try:                                    # 「不要热图」「no MA plot」 are changes, not a 「no」
                if module.update(plan, text):
                    path = current_upload(UPLOADS, "", context_then)[0]
                    with h5py.File(path, "r") as dataset:
                        module.recount(plan, dataset)
                    return ask(context_then, plan)
            except NotDifferential as exc:
                return ask(context_then, plan, str(exc))
            except (MetadataInput, OSError) as exc:
                return ask(context_then, plan, str(exc))
            if CANCEL.search(lower):
                self.send_json(200, {"message": T("好的，没有做差异分析。"), "local_metadata": True,
                                     "routing": {"method": "differential_question"}})
                return True
            if CONFIRM.search(lower):
                return self.run_differential(tab_id, context_then, plan)
        from zmap_differential import explains, methods_comparison

        if zmap_de.asks_layer(text) and isinstance(context, dict) and context.get("upload_id"):
            try:                                  # 「差异表达用的是哪个 layer」: from the file, not a guess
                path, file = current_upload(UPLOADS, "", context)
                with h5py.File(path, "r") as dataset:
                    message = zmap_de.layer_answer(dataset, file["name"])
            except (MetadataInput, OSError) as exc:
                message = str(exc)
            self.send_json(200, {"message": message, "local_metadata": True, "routing": {"method": "differential_layers"}})
            return True
        if explains(text):                          # 「Milo 和 scCODA 有什么区别」 is a question, not a run
            self.send_json(200, {"message": methods_comparison(text), "local_metadata": True,
                                 "routing": {"method": "differential_explain"}})
            return True
        from zmap_analysis import DE_CUE

        lower = normalized(text)
        earlier, dialog.pending_de_request = getattr(dialog, "pending_de_request", None), None
        if earlier and not (zda.wants_de(text) or zda.wants_da(text) or DE_CUE.search(lower)):
            text = f"{earlier} {text}"           # 「做差异表达」 → which groups? → 「WT 和 RA」
            lower = normalized(text)
        if not (zda.wants_de(text) or zda.wants_da(text) or DE_CUE.search(lower)):
            return False
        if not (isinstance(context, dict) and context.get("upload_id")):
            if not (zda.wants_de(text) or zda.wants_da(text)):
                return False
            self.send_json(200, {"message": T("请先在「已上传的数据」里选中一份 h5ad 文件，再说要比较哪两组。"),
                                 "local_metadata": True, "routing": {"method": "differential_question"}})
            return True
        try:
            path, file = current_upload(UPLOADS, "", context)
            with h5py.File(path, "r") as dataset:
                plan = None
                if not zda.wants_da(text) or zda.wants_de(text):
                    try:
                        plan = zmap_de.plan_de(path, dataset, text)
                    except NotDifferential:
                        dialog.pending_de_request = text   # the next message may name the groups
                        raise
                if plan is None and zda.wants_da(text):
                    plan = zda.plan_for(path, dataset, text, "da")
        except (MetadataInput, NotDifferential, OSError) as exc:
            self.send_json(200, {"message": str(exc), "local_metadata": True, "routing": {"method": "differential_question"}})
            return True
        if plan is None:
            return False                             # marker genes per group, or a DE question the rules decline
        return ask(context, plan)

    def run_differential(self, tab_id, context, plan):
        """After 「确认」: Wilcoxon and propeller here, the others as a C4 plan."""
        import h5py
        import zmap_de
        import zmap_differential as zda

        dialog = self.server.dialog_for(tab_id)
        from zmap_topics import differential as differential_topic

        if plan["method"] == "propeller":
            try:
                path, file = current_upload(UPLOADS, "", context)
                with h5py.File(path, "r") as dataset:
                    rows, info = zda.run_propeller(dataset, plan)
            except (MetadataInput, OSError, KeyError, ValueError) as exc:
                dialog.pending_differential = (context, plan)
                self.send_json(200, {"message": str(exc) + "\n\n" + zda.question(plan), "local_metadata": True,
                                     "routing": {"method": "differential_question"}})
                return True
            message, chart = zda.propeller_reply(file["name"], plan, rows, info)
            topic = differential_topic(plan, {"method": "propeller", "rows": rows, "info": info}, file["name"], dialog.turn_no)
            self.send_json(200, {"message": message, "chart": chart, "local_metadata": True, "_topic": topic,
                                 "routing": {"method": "differential", "op": "propeller"}})
            return True
        if plan["method"] == "wilcoxon":
            from zmap_analysis import NotAnalysis, differential_expression
            from zmap_lexicon import lexicon_for
            from zmap_provenance import mark_from_routing

            try:
                path, file = current_upload(UPLOADS, "", context)
                with h5py.File(path, "r") as dataset:
                    reply = mark_from_routing(differential_expression(dataset, file, lexicon_for(path, dataset),
                                                                      zmap_de.analysis_plan(plan)), dataset)
            except NotAnalysis as exc:
                reply = {"message": str(exc), "routing": {"method": "query", "op": "analysis_declined"}}
            except (MetadataInput, OSError, KeyError, ValueError, TypeError, IndexError, MemoryError) as exc:
                reply = {"message": T("本机分析没有完成（{0}）。原文件没有改动。", type(exc).__name__),
                         "routing": {"method": "query", "op": "analysis_failed"}}
            else:
                reply["_topic"] = differential_topic(plan, {"method": "wilcoxon"}, file["name"], dialog.turn_no)
            self.send_json(200, reply)
            return True
        self.handle_annotate(tab_id, context, differential_plan=plan)
        return True

    def try_compute_embedding(self, tab_id, text, context):
        """「重新算 PCA/UMAP」: ask before adding X_pca_new / X_umap_new next to existing ones. True when handled."""
        import h5py
        from zmap_embedding import (NotEmbedding, answer_in, choice_question, computation_plan, confirm_question,
                                    plot_choice_in, wants_computation, wants_existing_check, wants_new_plot)

        dialog = self.server.dialog_for(tab_id)
        from zmap_embedding import params_answer, params_question

        asking, dialog.pending_params = getattr(dialog, "pending_params", None), None
        if asking is not None:                      # 「计算前请确认参数」
            context_then, plan = asking
            try:
                answer, plan = params_answer(plan, text)
                if answer == "changed":
                    params_question(plan)           # validates the grid size
            except NotEmbedding as exc:
                dialog.pending_params = (context_then, plan)
                self.send_json(200, {"message": str(exc), "local_metadata": True, "routing": {"method": "embedding_question"}})
                return True
            if answer == "confirm":
                self.handle_annotate(tab_id, context_then, embedding_plan=plan)
                return True
            if answer == "changed":
                dialog.pending_params = (context_then, plan)
                self.send_json(200, {"message": params_question(plan), "local_metadata": True,
                                     "routing": {"method": "embedding_question"}})
                return True
            if answer == "cancel":
                self.send_json(200, {"message": T("好的，没有计算。"), "local_metadata": True,
                                     "routing": {"method": "embedding_question"}})
                return True

        def ask_params(context_now, plan):
            try:
                question = params_question(plan)
            except NotEmbedding as exc:
                self.send_json(200, {"message": str(exc), "local_metadata": True})
                return True
            dialog.pending_params = (context_now, plan)
            self.send_json(200, {"message": question, "local_metadata": True, "routing": {"method": "embedding_question"}})
            return True

        choice, dialog.pending_plot = getattr(dialog, "pending_plot", None), None
        if choice is None:
            # Just after 「1 画现有的」: a following 「2」/「重新生成」 still means the same choice, now the other way.
            recent, dialog.recent_plot_choice = getattr(dialog, "recent_plot_choice", None), None
            if recent is not None and plot_choice_in(text) == "new":
                dialog.plot_preference.pop(recent[0].get("upload_id"), None)
                return ask_params(recent[0], recent[2])
        if choice is not None:                      # 「画现有的，还是重新生成？」
            context_then, question_then, plan = choice
            picked = plot_choice_in(text)
            if picked == "existing":
                dialog.plot_preference[context_then["upload_id"]] = "existing"
                reply = self.try_upload_analysis(question_then, context_then, None)
                if reply is not None:
                    dialog.recent_plot_choice = choice
                    reply["message"] += "\n" + T("想改成重新生成，回复「2」即可。")
                    self.send_json(200, reply)
                    return True
            elif picked == "new":
                return ask_params(context_then, plan)
        pending, dialog.pending_embedding = getattr(dialog, "pending_embedding", None), None
        if pending is not None:
            answer = answer_in(text)
            if answer is True:
                return ask_params(pending[0], pending[1])
            if answer is False:
                self.send_json(200, {"message": T("好的，保留现有的 {0}，不重新生成。可以说「画 {1}」查看。", "、".join(pending[1]["existing"]),
                                                  pending[1]["existing"][-1]),
                                     "local_metadata": True, "routing": {"method": "embedding_question"}})
                return True
        if not (isinstance(context, dict) and context.get("upload_id")):
            return False
        if wants_new_plot(text):                     # 「画个新的 UMAP」: straight to the parameters
            try:
                path, file = current_upload(UPLOADS, "", context)
                with h5py.File(path, "r") as dataset:
                    plan = computation_plan(dataset, text)
            except (MetadataInput, NotEmbedding, OSError) as exc:
                self.send_json(200, {"message": str(exc), "local_metadata": True})
                return True
            dialog.plot_preference.pop(context["upload_id"], None)
            return ask_params(context, plan)
        if wants_existing_check(text) and dialog.plot_preference.get(context["upload_id"]) != "existing" \
                and CONFIG.get("query_engine") != "off":
            try:
                path, file = current_upload(UPLOADS, "", context)
                with h5py.File(path, "r") as dataset:
                    plan = computation_plan(dataset, text)
            except (MetadataInput, NotEmbedding, OSError):
                return False
            if plan["existing"]:
                dialog.pending_plot = (context, text, plan)
                self.send_json(200, {"message": choice_question(plan), "local_metadata": True,
                                     "routing": {"method": "embedding_question"}})
                return True
            return False                             # nothing to choose: the plot path explains what exists
        if not wants_computation(text):
            return False
        try:
            path, file = current_upload(UPLOADS, "", context)
            with h5py.File(path, "r") as dataset:
                plan = computation_plan(dataset, text)
        except (MetadataInput, NotEmbedding, OSError) as exc:
            self.send_json(200, {"message": str(exc), "local_metadata": True})
            return True
        if plan["existing"]:
            dialog.pending_embedding = (context, plan)
            self.send_json(200, {"message": confirm_question(plan), "local_metadata": True,
                                 "routing": {"method": "embedding_question"}})
            return True
        return ask_params(context, plan)

    def try_batch_talk(self, tab_id, text, context):
        """The scIB conversation around a job: the metric menu answer, 「kBET 是什么意思」, 「还需要做什么」."""
        from zmap_batch import (EXPLAIN, advice, choice_in, explain, groups_for, menu_answer_attempt, wants_batch,
                                wants_explanation, wants_next)

        dialog = self.server.dialog_for(tab_id)
        if dialog.pending_batch_label is not None:
            from zmap_batch import label_answer, label_prompt

            pending = dialog.pending_batch_label
            answer = label_answer(text, pending["spec"])
            if answer is None and not wants_explanation(text, after_result=True):
                if len(text.strip()) <= 30:
                    self.send_json(200, {"message": T("没认出这一列。") + "\n" + label_prompt(pending["spec"], pending["groups"]),
                                         "local_metadata": True, "routing": {"method": "batch_label"}})
                    return True
                dialog.pending_batch_label = None    # a different question: let it through
            elif answer is not None:
                kind, column = answer
                if kind == "batch":
                    self.send_json(200, {"message": T("obs.{0} 已经是批次列，不能同时当细胞类型列。", column) + "\n"
                                         + label_prompt(pending["spec"], pending["groups"]),
                                         "local_metadata": True, "routing": {"method": "batch_label"}})
                    return True
                dialog.pending_batch_label = None
                groups = pending["groups"]
                overrides = {}
                if kind == "none":
                    groups = [g for g in groups if g not in ("scib_batch", "bio", "aggregate")] or ["ilisi", "kbet", "pcr"]
                else:
                    overrides["label_key"] = column
                self.handle_annotate(tab_id, pending["context"], batch_text=pending["text"], batch_groups=groups,
                                     batch_overrides=overrides)
                return True
        if dialog.pending_batch is not None and (wants_explanation(text, after_result=True) or EXPLAIN.search(normalized(text))):
            self.send_json(200, explain(text))           # the menu stays open: 「kBET 是什么意思」 then 「2」
            return True
        if dialog.pending_batch is not None:
            pending_context, question = dialog.pending_batch
            numbers = choice_in(text)
            if numbers:
                dialog.pending_batch = None
                self.handle_annotate(tab_id, pending_context, batch_text=question, batch_groups=groups_for(numbers))
                return True
            if menu_answer_attempt(text):            # 「9」「0」: an answer, but not one of the options
                self.send_json(200, {"message": T("选项是 1–7，可以多选，例如「123」「1 2 4」，或者回复「推荐」「全选」。"),
                                     "local_metadata": True, "routing": {"method": "batch_menu"}})
                return True
            if not wants_explanation(text, after_result=True):
                # Something else: answer that. zmap_memory remembers the menu, so a later 「7」 still reopens it.
                dialog.pending_batch = None
        if dialog.pending_batch_amend is not None:
            plan, column = dialog.pending_batch_amend
            dialog.pending_batch_amend = None
            lower = normalized(text)
            as_label = re.search(r"细胞类型|cell\s*types?|labels?|标签", lower)
            as_batch = re.search(r"批次|batch", lower) and not as_label
            if as_batch or as_label:
                key = "batch_key" if as_batch else "label_key"
                self.handle_annotate(tab_id, plan["context"], batch_text=plan["text"], batch_groups=plan["groups"],
                                     batch_overrides={**plan["overrides"], key: column})
                return True
        amendment = dialog.batch_amendment(text)
        if amendment is not None:
            plan, spec = dialog.batch_plan, dialog.batch_plan["spec"]
            kind, value = amendment
            if kind == "metrics":
                self.handle_annotate(tab_id, plan["context"], batch_text=plan["text"], batch_groups=groups_for(value),
                                     batch_overrides=plan["overrides"])
                return True
            if value == spec.get("batch_key"):
                message = T("obs.{0} 已经是这个计划的批次列，直接点「运行此计划」即可。要改用别的列，可以说「批次用 sample」或「细胞类型用 leiden」。", value)
            elif value == spec.get("label_key"):
                message = T("obs.{0} 已经是这个计划的细胞类型列，直接点「运行此计划」即可。要改用别的列，可以说「批次用 sample」或「细胞类型用 leiden」。", value)
            else:
                dialog.pending_batch_amend = (plan, value)
                message = T("要把 obs.{0} 当作批次列，还是细胞类型列？回复「批次」或「细胞类型」，会按新的列重新出计划。", value)
            self.send_json(200, {"message": message, "local_metadata": True, "routing": {"method": "batch_plan"}})
            return True
        if wants_explanation(text, after_result=dialog.last_batch is not None or dialog.pending_batch is not None):
            self.send_json(200, explain(text))
            return True
        if wants_next(text) and (dialog.last_batch is not None or wants_batch(text)):
            self.send_json(200, advice(dialog.last_batch))
            return True
        return False

    def try_batch(self, tab_id, text, context):
        """「评估一下批次效应」 / scIB / iLISI / kBET: ask which metrics unless named, then plan the C4 job."""
        from zmap_batch import groups_for, menu, named_metrics, wants_batch

        if not wants_batch(text):
            return False
        if not (isinstance(context, dict) and context.get("upload_id")):
            self.send_json(200, {"message": T("批次效应评估需要先在「已上传的数据」里选中一份 H5AD 文件。"),
                                 "local_metadata": True, "routing": {"method": "batch_needs_upload"}})
            return True
        numbers = named_metrics(text)
        if not numbers:
            self.server.dialog_for(tab_id).pending_batch = (context, text)
            self.server.dialog_for(tab_id).pending_batch_keep = 3
            self.send_json(200, {"message": menu(context.get("name", "")), "local_metadata": True,
                                 "routing": {"method": "batch_menu"}})
            return True
        self.handle_annotate(tab_id, context, batch_text=text, batch_groups=groups_for(numbers))
        return True

    def try_doublets(self, tab_id, text, context):
        """「算一下双细胞分数」: ask which method unless named, then plan the C4 job. True when handled."""
        from zmap_doublets import choice_in, methods_in, question, wants_doublets

        dialog = self.server.dialog_for(tab_id)
        pending, dialog.pending_doublets = getattr(dialog, "pending_doublets", None), None
        if pending is not None:
            methods = choice_in(text)
            if methods:
                self.handle_annotate(tab_id, pending, doublet_methods=methods)
                return True
        if not (wants_doublets(text) and isinstance(context, dict) and context.get("upload_id")):
            return False
        methods = methods_in(text)
        if not methods:
            dialog.pending_doublets = context
            self.send_json(200, {"message": question(context.get("name", "")), "local_metadata": True,
                                 "routing": {"method": "doublet_question"}})
            return True
        self.handle_annotate(tab_id, context, doublet_methods=methods)
        return True

    def handle_annotate(self, tab_id, context, mapping_text=None, doublet_methods=None, embedding_plan=None, batch_text=None,
                        batch_groups=None, batch_overrides=None, differential_plan=None, preprocess_plan=None):
        dialog = self.server.dialog_for(tab_id)
        if not dialog.lock.acquire(timeout=LOCK_WAIT):
            self.send_json(200, {"message": T("这个对话里上一步还在等 C4 返回（通常几秒到一两分钟）。不用 C4 的问题可以照常问；这一条请稍后再发一次。")})
            return
        status = 200
        try:
            if preprocess_plan is not None:
                answer = dialog.preprocess_job(context, preprocess_plan)
            elif differential_plan is not None:
                answer = dialog.differential_job(context, differential_plan)
            elif batch_text is not None:
                answer = dialog.batch_job(context, batch_text, batch_groups, batch_overrides)
            elif embedding_plan:
                answer = dialog.embedding_job(context, embedding_plan)
            elif doublet_methods:
                answer = dialog.doublets(context, doublet_methods)
            else:
                answer = dialog.annotate(context, projection=bool(mapping_text))
        except (InputNeeded, UploadError) as exc:
            answer = {"message": str(exc), "run_id": dialog.run_id}
        except C4Error as exc:
            status = 502
            answer = {"message": str(exc), "run_id": dialog.run_id}
        finally:
            dialog.lock.release()
        workflow = "preprocess" if preprocess_plan is not None else \
            "differential" if differential_plan is not None else "batch" if batch_text is not None else \
            "embedding" if embedding_plan else \
            ("doublets" if doublet_methods else ("project" if mapping_text else "annotate"))
        routing = answer.get("routing") if (answer.get("routing") or {}).get("method") == "batch_label" else None
        self.send_json(status, {**answer, "routing": routing or {"method": "c4", "workflow": workflow}})

    # ───────── vector intent matching over the tool cards (only where the rules gave up) ─────────

    def try_intent(self, tab_id, text, context, why):
        from zmap_cards import say as card_say, summary as card_summary, title as card_title

        if CONFIG.get("intent_engine", "first") == "off" or not tab_id:
            return False
        from zmap_topics import current as current_topic, may_follow

        if may_follow(current_topic(self.server.dialog_for(tab_id)), normalized(text)):
            return False      # perhaps about the last answer: left to the model, which sees that answer
        from zmap_intents import classify

        intent = classify(text)
        if intent is None:
            from zmap_intents import last_error

            if getattr(self, "ask_record", None) is not None and last_error():
                self.ask_record["intent"] = {"error": last_error(), "why": why}
            return False
        record = {"card": intent.card.key, "score": round(intent.score, 3), "margin": round(intent.margin, 3),
                  "decision": intent.decision, "why": why,
                  "ranking": [[key, round(score, 3)] for key, score in intent.ranking]}
        if getattr(self, "ask_record", None) is not None:
            self.ask_record["intent"] = record
        if intent.decision == "none":
            return False
        options = intent.alternatives or [intent.card]
        from zmap_differential import wants_da, wants_de
        from zmap_preprocess import asks_state, wants_preprocess

        # Their own steps already took every message that names them: a lookalike here is something else
        # ("how many cells detect more than 3000 genes" is a count, not HVG selection).
        if not (wants_de(text) or wants_da(text)):
            options = [card for card in options if card.action != "differential"]
        if not (wants_preprocess(text) or asks_state(text)):
            options = [card for card in options if card.action != "preprocess"]
        if not options:
            return False
        from zmap_query import COUNT

        lookup = COUNT.search(normalized(text)) or re.search(r"是什么|是多少|(?<![a-z])(?:what|which)\s+(?:is|are)(?![a-z])", normalized(text))
        if intent.decision == "act" and len(options) == 1 and options[0] is intent.card and not (lookup and intent.card.c4):
            return self.run_card(tab_id, intent.card, text, context, record)
        dialog = self.server.dialog_for(tab_id)
        dialog.pending_intent = ([card.key for card in options], text)
        english = current() == "en"
        if len(options) > 1:
            lines = [T("我不太确定你想做哪一个：")]
            lines += [T("{0}　{1}（例如「{2}」）", n, card_title(card), card_say(card))
                      for n, card in enumerate(options, 1)]
            lines.append(T("回复数字选择，或者换个说法。"))
            message = "\n".join(lines)
        else:
            card = options[0]
            message = T("你是想「{0}」吗？{1}\n回复「是」继续，或者换个说法。", card_title(card), card_summary(card))
        self.intent_routing = {**record, "decision": "confirm"}
        self.send_json(200, {"message": message, "routing": {"method": "intent_question"}, "local_metadata": True})
        return True

    def answer_pending_intent(self, tab_id, text, context):
        from zmap_cards import BY_KEY
        from zmap_embedding import answer_in

        dialog = self.server.dialog_for(tab_id)
        if not dialog.pending_intent:
            return False
        keys, original = dialog.pending_intent
        dialog.pending_intent = None
        lower = normalized(text).strip().rstrip("。.!！")
        choice = None
        if re.fullmatch(r"[1-9]", lower) and int(lower) <= len(keys):
            choice = keys[int(lower) - 1]
        else:
            answer = answer_in(lower)
            if answer is True and len(keys) == 1:
                choice = keys[0]
            elif answer is False:
                self.send_json(200, {"message": T("好的。可以换个说法，或者说「你能做什么」看看这里能做的事。"),
                                     "routing": {"method": "intent_question"}, "local_metadata": True})
                return True
        if choice is None:
            return False          # a new question, not an answer
        return self.run_card(tab_id, BY_KEY[choice], original, context, {"card": choice, "decision": "confirmed"})

    def run_card(self, tab_id, card, text, context, record):
        from zmap_cards import say as card_say, summary as card_summary, title as card_title

        """Carry out a card's action for a question the rules could not place. C4 actions still only show a plan."""
        from zmap_cards import help_text

        self.intent_routing = record
        from zmap_cards import cue as card_cue

        say = card_say(card)
        combined = f"{text} {card_cue(card)}" if card.action == "distribution" else f"{card_cue(card)}. {text}"
        if card.action == "help":
            self.send_json(200, {"message": help_text(), "routing": {"method": "help"}, "local_metadata": True})
            return True
        if card.action == "chitchat":
            self.send_json(200, {"message": T("不客气。还想看什么可以直接说；说「你能做什么」可以看全部功能。"),
                                 "routing": {"method": "chitchat"}, "local_metadata": True})
            return True
        if card.action == "zmap_markers":
            from zmap_markers import try_markers

            reply = try_markers(UPLOADS, f"{text} marker", context) or try_markers(UPLOADS, "marker", context)
            self.send_json(200, {**reply, "local_metadata": True})
            return True
        if card.upload and not (isinstance(context, dict) and context.get("upload_id")):
            self.send_json(200, {"message": T("要「{0}」，请先在「已上传的数据」里选中一份 h5ad 文件，然后说「{1}」。", card_title(card), say),
                                 "routing": {"method": "intent_question"}, "local_metadata": True})
            return True
        if card.action == "map":
            self.handle_annotate(tab_id, context, text)
            return True
        if card.action == "annotate":
            self.handle_annotate(tab_id, context)
            return True
        if card.action == "batch_effect":
            if self.try_batch(tab_id, f"{text} 批次效应", context):
                return True
        if card.action == "qc":
            if self.try_qc(tab_id, f"{text} {card_cue(card)}", context):
                return True
        if card.action == "literature":
            if self.try_literature(tab_id, f"{text} {card_cue(card)}", context):
                return True
        if card.action == "enrichment":
            if self.try_enrichment(tab_id, f"{text} {card_cue(card)}", context):
                return True
        if card.action == "preprocess":
            if self.try_preprocess(tab_id, combined, context):
                return True
        if card.action == "differential":
            if self.try_differential(tab_id, combined, context):
                return True
        if card.action == "doublets":
            if self.try_doublets(tab_id, text, context) or self.try_doublets(tab_id, say, context):
                return True
        elif card.action in ("compute_embedding", "plot_embedding"):
            if self.try_compute_embedding(tab_id, combined, context):
                return True
            reply = self.try_upload_analysis(combined, context, None)
            if reply is not None:
                self.send_json(200, reply)
                return True
        elif card.action == "differential_expression" and self.try_differential(tab_id, combined, context):
            return True                          # two groups: the plan to confirm, as for a direct request
        elif card.action in ("differential_expression", "compare_reference", "pca_permutation", "annotation_threshold",
                             "gene_panels", "celltype_crosstab"):
            reply = self.try_upload_analysis(combined, context, None)
            op = ((reply or {}).get("routing") or {}).get("op")
            if reply is not None and op not in ("analysis_declined", "analysis_failed"):
                self.send_json(200, reply)
                return True
        elif card.action == "distribution":
            reply = self.try_upload_plot(combined, context)
            if reply is not None:
                self.send_json(200, reply)
                return True
        # Understood what, but not with what: say how to ask.
        self.send_json(200, {"message": T("看起来你想「{0}」：{1}\n请再具体一点，例如「{2}」。", card_title(card), card_summary(card), say),
                             "routing": {"method": "intent_question"}, "local_metadata": True})
        return True

    def try_upload_analysis(self, question, context, gene_context):
        """Differential expression / marker genes, and upload-vs-ZMAP comparison, of the selected upload."""
        from zmap_analysis import try_analysis

        def portal(scope):
            try:
                return query_portal(scope)
            except C4Error as exc:
                return {"state": "blocked", "message": str(exc)}

        hint = gene_context.get("gene") if isinstance(gene_context, dict) else None
        if not isinstance(hint, str) and isinstance(context, dict):
            hint = context.get("gene")
        from zmap_availability import try_availability
        from zmap_embedding import try_embedding
        from zmap_threshold import try_threshold_view

        try:
            from zmap_pca_test import try_permutation_test

            from zmap_gene_panels import try_gallery

            from zmap_crosstab import try_crosstab

            reply = try_crosstab(UPLOADS, question, context) or \
                try_threshold_view(UPLOADS, question, context) or try_permutation_test(UPLOADS, question, context) or \
                try_gallery(UPLOADS, question, context) or \
                try_availability(UPLOADS, question, context) or \
                try_embedding(UPLOADS, question, context, gene_hint=hint if isinstance(hint, str) else None)
            if reply is not None:
                return {**reply, "local_metadata": True}
        except UploadError as exc:
            return {"message": str(exc), "local_metadata": True}
        try:
            reply = try_analysis(UPLOADS, question, context, portal=portal,
                                 reference_gene=hint if isinstance(hint, str) else None)
        except UploadError as exc:
            return {"message": str(exc), "local_metadata": True}
        return {**reply, "local_metadata": True} if reply is not None else None

    def try_upload_plot(self, question, context):
        """「n_genes 的分布」「boxplot of total_counts by sample」: a distribution plot of the selected upload."""
        if CONFIG.get("query_engine") == "off":
            return None
        from zmap_query import DISTRIBUTION_CUE, PLOT_WORD

        text = normalized(question)
        if not (DISTRIBUTION_CUE.search(text) or PLOT_WORD.search(text)):
            return None
        reply = query_first(question, context)
        if reply is not None and (reply.get("routing") or {}).get("op") == "distribution":
            return {**reply, "local_metadata": True}
        return None

    def handle_gene_panels(self, payload):
        """Remove a kept gene panel (the h5ad itself is never touched)."""
        from zmap_gene_panels import remove

        upload_id, gene = payload.get("upload_id"), payload.get("gene")
        if payload.get("action") != "remove" or not isinstance(upload_id, str) or not re.fullmatch(r"[0-9a-f]{32}", upload_id) \
                or not isinstance(gene, str) or not gene:
            self.send_json(400, {"message": T("面板请求不完整。")})
            return
        try:
            left = remove(upload_id, gene)
        except OSError:
            self.send_json(500, {"message": T("本机没能更新基因面板。")})
            return
        self.send_json(200, {"message": T("已删除 {0} 的面板，还剩 {1} 个。", gene, len(left)), "panels": [e["gene"] for e in left]})

    def handle_filter(self, payload):
        """Save a thresholded copy of an upload as a new upload; the original file is never changed."""
        from zmap_filter import FilterError, apply_threshold, describe_result

        if payload.get("kind") == "qc":                 # the QC view: all four scanpy thresholds at once
            import zmap_qc

            upload_id = payload.get("upload_id")
            try:
                if not isinstance(upload_id, str) or not re.fullmatch(r"[0-9a-f]{32}", upload_id):
                    raise zmap_qc.QCError(T("过滤请求不完整。"))
                result = zmap_qc.apply(UPLOADS, upload_id, payload.get("thresholds") or {})
            except (zmap_qc.QCError, UploadError) as exc:
                self.send_json(400, {"message": str(exc), "local_metadata": True})
                return
            except (OSError, KeyError, TypeError, ValueError, RuntimeError) as exc:
                self.send_json(500, {"message": T("保存过滤后的文件失败（{0}）。原文件没有改动。", type(exc).__name__),
                                     "local_metadata": True})
                return
            self.send_json(200, {"message": zmap_qc.describe(result), "local_metadata": True,
                                 "dataset_context": {"upload_id": result["upload_id"], "name": result["name"]}})
            return
        fields = [payload.get(key) for key in ("upload_id", "table", "column", "op")]
        threshold = payload.get("threshold")
        try:
            if not all(isinstance(value, str) and value for value in fields):
                raise FilterError(T("过滤请求不完整。"))
            result = apply_threshold(UPLOADS, *fields, threshold)
        except (FilterError, UploadError) as exc:
            self.send_json(400, {"message": str(exc), "local_metadata": True})
            return
        except (OSError, KeyError, TypeError, ValueError, RuntimeError) as exc:
            self.send_json(500, {"message": T("保存过滤后的文件失败（{0}）。原文件没有改动。", type(exc).__name__),
                                 "local_metadata": True})
            return
        self.send_json(200, {"message": describe_result(result), "local_metadata": True,
                             "dataset_context": {"upload_id": result["upload_id"], "name": result["name"]}})

    def answer_presence(self, question, context, tab_id):
        """「X 在数据里吗」 / "is X in my data": look the gene up in the selected file; if it is missing there,
        say whether ZMAP has it. The recognised gene is passed on by itself, so other words in the question
        ("my", "data") are never mistaken for gene names."""
        dialog = self.server.dialog_for(tab_id)
        try:
            gene = extract_gene(unicodedata.normalize("NFKC", question), dialog.genes)
        except InputNeeded:
            gene = None
        lookup = f"{gene} 在 var 里吗" if gene else normalized(question).replace("\x60", "")
        try:
            answer = answer_metadata(UPLOADS, ("gene", lookup), context)
        except (MetadataInput, UploadError) as exc:
            answer = {"message": str(exc)}
        except (ImportError, OSError, TypeError, ValueError, KeyError, IndexError, RuntimeError):
            self.send_json(400, {"message": T("本机暂时无法读取这份数据的注释。"), "local_metadata": True})
            return
        message = answer.get("message", "")
        try:
            from zmap_query import upload_evidence

            evidence = upload_evidence(UPLOADS, question, context, gene) if gene else None
        except Exception:
            evidence = None
        if gene and evidence is not None and not evidence[1]:      # not in the file, but ZMAP knows the gene
            if gene:
                lead, _, source = message.partition("\n")
                message = (T("{0}\nZMAP 参考图谱里有 {1}，可以问「{2} 在 ZMAP 里哪里表达」。", lead, gene, gene)
                           + (f"\n{source}" if source else ""))
        self.send_json(200, {**answer, "message": message, "local_metadata": True})

    def answer_upload(self, question, context):
        """Answer a gene question from the selected upload (after the source was decided or chosen)."""
        reply = query_first("当前文件 " + question, context)
        if reply is not None:
            self.send_json(200, {**reply, "local_metadata": True})
            return
        self.handle_metadata_question(question, ("gene_expression", normalized(question).replace("\x60", "")), context)

    def try_vector(self, question, context):
        try:
            from zmap_vector import INTENTS, route

            match = route(UPLOADS, question, context)
            if match is None:
                return None
            answer = answer_metadata(UPLOADS, match.request, match.context)
        except (MetadataInput, UploadError, ImportError, OSError, TypeError, ValueError, KeyError, IndexError, RuntimeError):
            return None
        return {**answer, "message": T("{0}\n查询路由 向量匹配 · {1}", answer['message'], INTENTS[match.key].label),
                "routing": {"method": "vector", "intent": match.key, "similarity": round(match.similarity, 3),
                            "margin": round(match.margin, 3)}}

    def try_query_layer(self, question, context):
        """The structured query layer as the last deterministic step before any model (query_engine first)."""
        if CONFIG.get("query_engine") == "off":
            return None
        reply = query_first(question, context)
        return {**reply, "local_metadata": True} if reply is not None else None

    def try_query_fallback(self, question, context, original_message):
        answer = self.try_query_layer(question, context)
        if answer is not None:
            return answer
        from zmap_topics import current as current_topic, may_follow

        if may_follow(current_topic(self.server.dialog_for(getattr(self, "current_tab", ""))), normalized(question)):
            # perhaps about the last answer: the model, which sees that answer, reads it (not the intent cards)
            return self.try_react(question, context, original_message)
        answer = self.try_vector(question, context)
        if answer is not None:
            return answer
        if self.try_intent(getattr(self, "current_tab", ""), question, context, "model"):
            return SENT
        return self.try_react(question, context, original_message)

    def try_react(self, question, context, original_message):
        """The local model, last (zmap_parser): it reads the question into a checked query or a tool card; the
        code answers. In scope only — anything else is refused or asked about, never guessed at."""
        from zmap_scope import in_scope, out_of_scope

        scope = in_scope(UPLOADS, question, context if isinstance(context, dict) else {})
        dialog = self.server.dialog_for(getattr(self, "current_tab", ""))
        recent = dialog.recent
        from zmap_topics import current as current_topic, may_follow

        if scope is False and not may_follow(current_topic(dialog), normalized(question)):
            from zmap_scope import unclear_in_context

            return unclear_in_context(question, recent) or out_of_scope()
        return self.try_parser(question, context, recent, original_message)

    def try_parser(self, question, context, recent, original_message):
        import zmap_parser
        from zmap_react_model import LocalModelError

        try:
            with zmap_parser.local_decide() as decide:
                from zmap_topics import current as current_topic

                topic = current_topic(self.server.dialog_for(getattr(self, "current_tab", "")))
                kind, value, reading = zmap_parser.answer(UPLOADS, question, context, recent, decide, topic)
        except (MetadataInput, UploadError):
            return None
        except (LocalModelError, zmap_parser.ParserUnavailable, ImportError, OSError, ValueError, RuntimeError,
                KeyError, TypeError) as exc:
            if isinstance(exc, LocalModelError):
                return {"message": f"{exc}\n{original_message}"}
            return zmap_parser.unclear_reply(question)
        if getattr(self, "ask_record", None) is not None:
            self.ask_record["parser"] = reading
        if kind == "action":
            self.run_card(getattr(self, "current_tab", ""), value, question, context,
                          {"card": value.key, "decision": "parser"})
            return SENT
        return value

    def handle_metadata_question(self, question, request, context):
        status = 200
        try:
            answer = answer_metadata(UPLOADS, request, context)
        except MetadataRouteMissing as exc:
            if request[0] == "row_matches":
                answer = (self.try_query_layer(question, context) or self.try_react(question, context, str(exc))
                          or {"message": str(exc)})
                if answer is SENT:
                    return
            else:
                answer = self.try_query_fallback(question, context, str(exc)) or {"message": str(exc)}
                if answer is SENT:
                    return
        except MetadataInput as exc:
            vector = (self.try_query_layer(question, context) or self.try_vector(question, context)
                      if request[0] != "row_matches" else None)
            answer = vector or {"message": str(exc)}
        except UploadError as exc:
            answer = {"message": str(exc)}
        except (ImportError, OSError, TypeError, ValueError, KeyError, IndexError, RuntimeError):
            status = 400
            answer = {"message": T("本机暂时无法读取这份数据的注释。可以在上传摘要里检查 obs 或 var。")}
        self.send_json(status, {**answer, "local_metadata": True})

    def handle_upload(self):
        self.close_connection = True
        try:
            if self.headers.get("Content-Type") != "application/octet-stream":
                raise UploadError(T("请选择要上传的数据文件。"))
            name = unquote(self.headers.get("X-ZMAP-Filename", ""), errors="strict")
            size = int(self.headers.get("Content-Length", "0"))
            path = receive_dataset(UPLOADS, name, size, self.rfile)
        except ValueError:
            self.send_json(400, {"message": T("上传请求格式无效。")})
        except UploadError as exc:
            self.send_json(400, {"message": str(exc)})
        except TimeoutError:
            self.send_json(408, {"message": T("上传超时，请重试。")})
        except OSError:
            self.send_json(500, {"message": T("本机保存文件失败，请重试。")})
        else:
            self.send_json(201, {"message": T("您的数据已经上传"), "table": describe_dataset(path)})

    def handle_saved_upload(self, payload):
        if self.path == "/upload/list":
            self.send_json(200, {"datasets": list_saved_datasets(UPLOADS)})
            return
        try:
            path = saved_dataset(UPLOADS, payload.get("upload_id"))
        except (UploadError, OSError):
            self.send_json(404, {"message": T("找不到这份已上传的数据。")})
            return
        if self.path == "/upload/summary":
            self.send_json(200, {"message": T("已上传的数据"), "table": describe_dataset(path)})
            return
        page = payload.get("page", 0)
        column_page = payload.get("column_page", 0)
        if path.suffix.casefold() != ".h5ad" or any(type(value) is not int or value < 0 for value in (page, column_page)):
            self.send_json(400, {"message": T("此文件或页码无法预览。")})
            return
        try:
            from zmap_h5ad import read_h5ad_table

            view = payload.get("view")
            if isinstance(view, list) and view and view[0] == "values":
                table = read_unique_table(path, view, page)
            elif isinstance(view, list) and view and view[0] == "matches":
                from zmap_matches import read_matches

                table = read_matches(path, view, page)
            else:
                table = read_h5ad_table(path, view, page, column_page)
        except (ImportError, OSError, TypeError, ValueError, KeyError, IndexError, OverflowError, RuntimeError, MetadataInput):
            self.send_json(400, {"message": T("本机暂时无法预览这张表。")})
        else:
            self.send_json(200, {"table": table})

    def log_message(self, *_):
        pass



@dataclass
class Ask:
    """One /ask message as the steps see it. ``context`` is the selected upload (dataset_context) as sent."""
    tab_id: str
    raw: str
    context: object
    gene_context: object
    dialog: "Dialog"
    new_topic: bool = False      # the page's 「这是新问题」: never a follow-up

    @property
    def text(self):
        return self.raw.strip()

    @property
    def upload(self):
        return self.context if isinstance(self.context, dict) and self.context.get("upload_id") else None


def step_segment(handler, ask):
    """Answer, follow-up or new question (zmap_segment): keeps the current topic alive through a chain of follow-ups
    and closes it when a new question starts. Never answers by itself."""
    from zmap_segment import begin_turn

    kind, reason = begin_turn(ask.dialog, ask.raw, ask.context if isinstance(ask.context, dict) else {}, UPLOADS,
                              ask.new_topic)
    if getattr(handler, "ask_record", None) is not None:
        handler.ask_record["segment"] = f"{kind}: {reason}"
    return False


def step_agent(handler, ask, late=False):
    """The local model as dispatcher (zmap_agent): a question that is not an answer to an open question, not a
    command and not a data query goes to the model, which hands it to the rules (a tool) or answers it.

    A follow-up on the last result is first answered from that result (step_follow_up, grounded); only what it
    leaves comes back here (``late``)."""
    from zmap_agent import asks_for_data, dispatch, enabled, is_question, reply, wants_advice
    from zmap_topics import current as current_topic

    if not enabled(CONFIG) or not is_question(ask.text) or ask.dialog.segment[0] == "answer":
        return False
    topic = current_topic(ask.dialog)
    following = topic is not None and ask.dialog.segment[0] == "follow"
    if following != late:
        return False
    from zmap_differential import explains, wants_da, wants_de

    from zmap_preprocess import asks_state, wants_preprocess

    from zmap_de import asks_layer

    from zmap_harmony import wants_all_methods

    from zmap_qc import wants_qc

    if ask.upload and (wants_de(ask.text) or wants_da(ask.text) or wants_preprocess(ask.text) or asks_state(ask.text)
                       or wants_qc(ask.text)
                       or asks_layer(ask.text) or (wants_all_methods(ask.text) and (
                           getattr(ask.dialog, "pending_harmony", None) or re.search(r"批次|方法|batch|method", ask.text, re.I)))):
        return False                      # 「哪些细胞类型变多了」 → a plan confirmed before it runs; 「Milo 和 scCODA 有什么区别」 → notes
    if ask.upload and not wants_advice(ask.text):
        layer = handler.try_query_layer(ask.text, ask.context)       # exact data questions: computed, no model
        if layer is not None:
            handler.send_json(200, layer)
            return True
    if ask.upload and asks_for_data(ask.text):
        return False                      # a quantity: the rules and the model's query reading compute it
    path = None
    if ask.upload:
        try:
            path = current_upload(UPLOADS, "", ask.context)[0]
        except (MetadataInput, OSError):
            path = None
    import zmap_parser

    try:
        with zmap_parser.local_decide() as decide:
            from zmap_ledger import block as ledger_block

            route, value = dispatch(ask.text, path, topic, ask.dialog.recent, decide, memory=ledger_block(ask.dialog))
    except Exception:  # noqa: BLE001 — the model is optional: the rules answer as before
        return False
    if getattr(handler, "ask_record", None) is not None:
        handler.ask_record["agent"] = route or "nothing usable"
    if route == "answer":
        handler.send_json(200, reply(value))
        return True
    return False                          # a tool (or nothing usable): the rules take the message as it is


def step_pending_intent(handler, ask):
    """The answer to 「你是想……吗？」 from vector matching."""
    return handler.answer_pending_intent(ask.tab_id, ask.raw, ask.context)


def step_label_column(handler, ask):
    """The answer to 「「unassigned」在这几列里都有，你指的是哪一列」: the question again, with that column."""
    pending = ask.dialog.pending_label_column
    if pending is None:
        return False
    from zmap_questions import label_column_answer

    ask.dialog.pending_label_column = None
    column = label_column_answer(pending, ask.text)
    if column is None:
        return False                     # something else: answered normally
    context = {**(ask.context if isinstance(ask.context, dict) else {}),
               "label_columns": {pending["label"]: column}}
    reply = query_first(pending["question"], context)
    if reply is None:
        return False
    handler.send_json(200, {**reply, "local_metadata": True})
    return True


def step_scope(handler, ask):
    """Questions with nothing to do with ZMAP or the data (「斑马鱼有几条腿」) are refused before any rule guesses a
    meaning; an answer to something we asked (zmap_questions) always passes."""
    dialog = ask.dialog
    if dialog.waiting_for(ask.raw):
        return False
    from zmap_scope import early_in_scope, out_of_scope, unclear_in_context

    if early_in_scope(UPLOADS, ask.raw, ask.context if isinstance(ask.context, dict) else {}, dialog.genes,
                      dialog.aliases, job=bool(dialog.plan or dialog.run_id), ongoing=dialog.topic_turns > 0):
        dialog.topic_turns += 1
        return False
    if ask.new_topic:                    # 「这是新问题」 on 「这说明什么」: say what is missing, do not refuse
        handler.send_json(200, {"message": T("作为一个新问题，「{0}」没有说要看什么。请补充数据里的列、基因或想做的分析，例如「n_genes 的中位数」「画 UMAP」「评估批次效应」。", ask.text[:40]),
                                "routing": {"method": "scope", "op": "new_topic_unclear"}, "local_metadata": True})
        return True
    # Mid-conversation, a short reply that fits nothing is more likely about what came before than off topic:
    # ask what it refers to, quoting the last exchange, instead of refusing.
    handler.send_json(200, unclear_in_context(ask.raw, dialog.recent) or out_of_scope())
    return True


def step_help(handler, ask):
    """「你能做什么」「你好」 by rule, so they never depend on the vector model."""
    from zmap_scope import HELP

    if HELP.search(ask.text) or re.fullmatch(r"\s*(?:你好|您好|嗨|哈喽|在吗|hello|hi|hey)(?:\s+there)?[\s,，.。!！~～?？]*",
                                              ask.text, re.I):
        from zmap_cards import help_text

        handler.send_json(200, {"message": help_text(), "routing": {"method": "help"}, "local_metadata": True})
        return True
    return False


def step_batch_talk(handler, ask):
    """The scIB conversation: the metric menu, its column question, changes to the plan, 「kBET 是什么意思」."""
    return handler.try_batch_talk(ask.tab_id, ask.text, ask.context)


def step_follow_up(handler, ask):
    """A question about the last answer (「这个测试的参数」"what is unintegrated pca"「这说明什么」「下一步」) is answered
    from what that answer was about (zmap_topics), before any rule acts on the message's keywords."""
    from zmap_judge import judge, wants_judgement
    from zmap_topics import current as current_topic, follow_up

    topic = current_topic(ask.dialog)
    text = normalized(ask.text)
    if topic is None and wants_judgement(text) and re.search(r"批次|harmony|校正|batch|correct|integrat", text, re.I) \
            and ask.upload:
        topic = file_topic(ask.dialog, ask.context)       # a file corrected earlier: judge it from the file
        if topic is not None:
            ask.dialog.segment = ("follow", "about the file's correction")
    if ask.dialog.segment[0] == "new":
        return False
    if topic is not None and wants_judgement(text) and not re.search(r"什么意思|是什么|(?<![a-z])(?:what\s+(?:is|are|does)\s+\w+\s+mean)", text):
        # "do you think it worked?" 「为什么」「该怎么办」: the local model's own judgement on the evidence
        import zmap_parser

        evidence = list(topic.extra.get("evidence") or topic.reading)
        path = None
        if ask.upload:
            try:
                path = current_upload(UPLOADS, "", ask.context)[0]
            except (MetadataInput, OSError):
                path = None
        try:
            with zmap_parser.local_decide() as decide:
                reply = judge(ask.text, topic, evidence, decide, path, ask.dialog.recent)
        except Exception:  # noqa: BLE001 — the model is optional: the rules' reading of the same evidence
            reply = judge(ask.text, topic, evidence, None)
        handler.send_json(200, reply)
        return True
    reply = follow_up(topic, text, ask.dialog.segment[0] == "follow")
    if reply is None:
        return False
    handler.send_json(200, reply)
    return True


def file_topic(dialog, context):
    """The topic of a selected file that carries a result of this tool (so far: a Harmony correction)."""
    try:
        from zmap_harmony import topic_for_file

        path, _ = current_upload(UPLOADS, "", context)
        topic = topic_for_file(path, dialog.turn_no)
    except Exception:  # noqa: BLE001 — no topic: the question is answered as a new one
        return None
    if topic is not None:
        dialog.topic = topic
    return topic


def step_thanks(handler, ask):
    from zmap_scope import GREETING_ONLY

    if GREETING_ONLY.fullmatch(ask.text) and re.search(r"谢|thank|thx", ask.text, re.I):
        handler.send_json(200, {"message": T("不客气。还想看什么可以直接说；说「你能做什么」可以看全部功能。"),
                                "routing": {"method": "chitchat"}, "local_metadata": True})
        return True
    return False


def step_file_lookup(handler, ask):
    """A lookup on what the file already holds comes before any action word in it: 「预测的发育时间中位数」 must not
    start a ZMAP annotation, nor "what percent of cells are doublets" a doublet calculation."""
    if CONFIG.get("query_engine") == "off" or ask.dialog.has_pending():
        return False
    reply = query_lookup_first(ask.raw, ask.context)
    if reply is None:
        return False
    handler.send_json(200, {**reply, "local_metadata": True})
    return True


SAVE_YES = re.compile(r"\s*(?:好的?[，,]?\s*)?(?:保存|存下来|存一下|存吧|要保存|保存吧|保存一下|save(?:\s+it)?|keep(?:\s+it)?|yes,?\s+save(?:\s+it)?)\s*[。.!！]?\s*", re.I)
SAVE_NO = re.compile(r"\s*(?:不保存|不用保存|不要保存|别保存|不存|丢掉|不要了|don'?t\s+save(?:\s+it)?|do\s+not\s+save|discard(?:\s+it)?|no,?\s+(?:don'?t\s+)?(?:save|keep)(?:\s+it)?)\s*[。.!！]?\s*", re.I)


SAVE_INTO = re.compile(
    r"(?:保存|存|写)\s*(?:到|进|在)\s*(?:原(?:来的)?|当前|现在的?|这个)\s*(?:文件|数据|数据集|h5ad)|覆盖原文件|不要?(?:新建|另存|生成新)|"
    r"(?<![a-z])(?:save|store|write|keep)\s+(?:it\s+|the\s+results?\s+)?(?:in|into|to)\s+(?:the\s+)?"
    r"(?:current|original|same|existing|this)(?:\s+(?:dataset|file|h5ad|data))?(?![a-z])|instead\s+of\s+(?:creating|making|saving)\s+a\s+new|"
    r"overwrite\s+(?:the\s+)?(?:original|current|file|dataset)", re.I)


def save_answer(text):
    if SAVE_INTO.search(text):
        return "into"
    if SAVE_NO.fullmatch(text):
        return "no"
    if SAVE_YES.fullmatch(text):
        return "yes"
    return None


def scib_install_command():
    """The one command that creates the scib environment named by scib_python (…/envs/<name>/bin/python)."""
    python = PurePosixPath(CONFIG["scib_python"])
    env = python.parent.parent
    conda = PurePosixPath(CONFIG["remote_python"]).parent / "conda"
    return (f"ssh {CONFIG['c4_host']} '{conda} create -y -n {env.name} -c conda-forge python=3.11 "
            f"&& {env / 'bin' / 'pip'} install scib-metrics scanpy \"umap-learn<0.6\"'")


def step_ledger(handler, ask):
    """「你记得什么」 shows the conversation's long-term memory (zmap_ledger); 「忘掉之前的」 clears it."""
    from zmap_ledger import CLEAR, SHOW, clear, shown

    if SHOW.search(ask.raw):
        handler.send_json(200, {"message": shown(ask.dialog), "local_metadata": True, "routing": {"method": "ledger"}})
        return True
    if CLEAR.search(ask.raw):
        clear(ask.dialog)
        ask.dialog.recent.clear()
        handler.send_json(200, {"message": T("好的，已经忘掉这次对话之前的内容，接下来从头记。"), "local_metadata": True,
                                "routing": {"method": "ledger"}})
        return True
    return False


def step_save(handler, ask):
    """「保存 / 不保存」 for a computed file (embedding_reply): only now does it join the list of uploads."""
    from zmap_uploads import UploadError, drop_pending, keep_pending

    dialog = handler.server.dialog_for(ask.tab_id)
    waiting = dialog.pending_save
    if not waiting and save_answer(ask.raw) == "into":   # asked before any result: how it works
        handler.send_json(200, {"message": T("可以。每次算完（PCA/UMAP、去批次、预处理、ZMAP 注释等）我会问怎么保存，回复「保存到原文件」"
                                             "就把结果直接写进当前的文件，不另建新文件；原来的版本会在 uploads/.replaced/ 里留一周，"
                                             "以防需要找回。回复「保存」则另存为新文件。"),
                                "local_metadata": True, "routing": {"method": "save_result"}})
        return True
    answer = save_answer(ask.raw) if waiting else None
    if answer is None:
        return False
    dialog.pending_save = None
    original = waiting.get("original") or {}
    if answer == "into":
        from zmap_uploads import replace_original

        try:
            path, kept = replace_original(UPLOADS, waiting["upload_id"], original["upload_id"])
        except (UploadError, OSError, KeyError, StopIteration) as exc:
            handler.send_json(200, {"message": T("没能写进原文件：{0}", exc), "local_metadata": True,
                                    "routing": {"method": "save_result"}})
            return True
        handler.send_json(200, {"message": T("已把结果写进原文件 {0}，没有另建新文件。原来的版本备份在 uploads/.replaced/{1}/，一周后自动删除。",
                                             path.name, original["upload_id"]),
                                "local_metadata": True, "routing": {"method": "save_result"}, "saved_files_changed": True,
                                "dataset_context": {"upload_id": original["upload_id"], "name": path.name, "table": "obs"}})
        return True
    if waiting.get("saved"):                  # already in the list (annotation): only 「保存到原文件」 changes anything
        handler.send_json(200, {"message": T("{0} 已经保存在「已上传的数据」里了。", waiting["name"]), "local_metadata": True,
                                "routing": {"method": "save_result"}})
        return True
    if answer == "yes":
        try:
            path = keep_pending(UPLOADS, waiting["upload_id"])
        except (UploadError, OSError) as exc:
            handler.send_json(200, {"message": str(exc), "local_metadata": True, "routing": {"method": "save_result"}})
            return True
        handler.send_json(200, {"message": T("已保存为 {0}，在「已上传的数据」里能找到。", path.name), "local_metadata": True,
                                "routing": {"method": "save_result"}, "saved_files_changed": True,
                                "dataset_context": {"upload_id": waiting["upload_id"], "name": path.name, "table": "obs"}})
        return True
    try:
        drop_pending(UPLOADS, waiting["upload_id"])
    except OSError:
        pass
    reply = {"message": T("好的，没有保存，结果已丢掉。接下来的问题回到 {0}。", original.get("name", "")), "local_metadata": True,
             "routing": {"method": "save_result"}}
    if original.get("upload_id"):
        reply["dataset_context"] = {**original, "table": "obs"}
    handler.send_json(200, reply)
    return True


def step_literature(handler, ask):
    """「文献里怎么说」「之前的 paper 报道过吗」: what published abstracts say, next to ZMAP (zmap_literature)."""
    return handler.try_literature(ask.tab_id, ask.raw, ask.context, ask.gene_context)


def step_enrichment(handler, ask):
    """「做 KEGG 富集」「GSEA」「这些基因富集在哪些通路」: pathway enrichment, confirmed first (zmap_enrich)."""
    return handler.try_enrichment(ask.tab_id, ask.raw, ask.context)


def step_qc(handler, ask):
    """「去掉低质量的细胞和基因」「min_genes 200」: QC distributions and thresholds (zmap_qc)."""
    return handler.try_qc(ask.tab_id, ask.raw, ask.context)


def step_preprocess(handler, ask):
    return bool(ask.upload or getattr(ask.dialog, "pending_preprocess", None)) and \
        handler.try_preprocess(ask.tab_id, ask.raw, ask.context)


def step_differential(handler, ask):
    return bool(ask.upload or getattr(ask.dialog, "pending_differential", None)) and \
        handler.try_differential(ask.tab_id, ask.raw, ask.context)


def step_harmony(handler, ask):
    """「去除批次效应」「用 harmony 校正」: confirm Harmony's parameters, then a C4 plan (zmap_harmony)."""
    return handler.try_harmony(ask.tab_id, ask.raw, ask.context)


def step_embedding(handler, ask):
    return handler.try_compute_embedding(ask.tab_id, ask.raw, ask.context)


def step_doublets(handler, ask):
    return handler.try_doublets(ask.tab_id, ask.raw, ask.context)


def step_batch(handler, ask):
    return handler.try_batch(ask.tab_id, ask.raw, ask.context)


def step_annotate(handler, ask):
    from zmap_annotate import wants_annotation

    if ask.upload and wants_annotation(ask.raw):
        handler.handle_annotate(ask.tab_id, ask.context)
        return True
    return False


def step_mapping(handler, ask):
    if (ask.upload and MAPPING.search(ask.raw) and not extract_input(ask.raw)
            and not plots_existing_projection(ask.raw, ask.context)):
        handler.handle_annotate(ask.tab_id, ask.context, ask.raw)
        return True
    return False


def step_markers(handler, ask):
    from zmap_markers import try_markers

    reply = try_markers(UPLOADS, ask.raw, ask.context)
    if reply is None:
        return False
    handler.send_json(200, {**reply, "local_metadata": True})
    return True


def step_upload_analysis(handler, ask):
    if CONFIG.get("query_engine") == "off":
        return False
    reply = handler.try_upload_analysis(ask.raw, ask.context, ask.gene_context)
    if reply is None:
        return False
    handler.send_json(200, reply)
    return True


# The order is the priority: open questions first, then the scope gate, small talk, lookups on the file's own
# columns, the actions on an upload (each only on its own words), ZMAP markers and the upload analyses.
# Whatever none of them takes goes on to the ZMAP / C4 router (Handler.do_POST after the loop).
ASK_STEPS = (
    ("segment", step_segment),
    ("save", step_save),
    ("ledger", step_ledger),
    ("pending_intent", step_pending_intent),
    ("label_column", step_label_column),
    ("literature", step_literature),
    ("enrichment", step_enrichment),
    ("agent", step_agent),
    ("scope", step_scope),
    ("help", step_help),
    ("batch_talk", step_batch_talk),
    ("follow_up", step_follow_up),
    ("agent_follow_up", lambda handler, ask: step_agent(handler, ask, late=True)),
    ("thanks", step_thanks),
    ("file_lookup", step_file_lookup),
    ("qc", step_qc),
    ("preprocess", step_preprocess),
    ("differential", step_differential),
    ("harmony", step_harmony),
    ("embedding", step_embedding),
    ("doublets", step_doublets),
    ("batch", step_batch),
    ("annotate", step_annotate),
    ("mapping", step_mapping),
    ("markers", step_markers),
    ("upload_analysis", step_upload_analysis),
)



LOCK_WAIT = 30          # seconds a C4 request waits for this conversation's previous one before saying so


def submit_in_background(dialog, token):
    """「运行此计划」: check the plan now, then upload and submit on a worker thread, so neither this conversation's
    other questions nor any other conversation waits for the upload. The page polls /status for the outcome."""
    if not dialog.lock.acquire(timeout=LOCK_WAIT):
        return 200, {"message": T("这个对话里上一步还在等 C4 返回（通常几秒到一两分钟）。不用 C4 的问题可以照常问；这一条请稍后再发一次。")}
    try:
        if not dialog.plan or not token.isascii() or not secrets.compare_digest(token, dialog.plan[0]):
            return 200, {"message": T("请先预览要运行的任务。"), "run_id": dialog.run_id}
        run_id = dialog.plan[2]
        dialog.background[run_id] = {"state": "submitting", "started": time.monotonic()}
    finally:
        dialog.lock.release()
    language = current()

    def work():
        set_language(language)
        with dialog.lock:
            try:
                answer, status = dialog.submit(token), 200
            except InputNeeded as exc:
                answer, status = {"message": str(exc), "run_id": run_id}, 200
            except C4Error as exc:
                answer, status = {"message": str(exc), "run_id": run_id}, 502
            except Exception as exc:  # noqa: BLE001 — reported on the page instead of lost in a thread
                answer, status = {"message": T("提交到 C4 时出错：{0}", exc), "run_id": run_id}, 502
        dialog.background[run_id] = {"state": "done", "answer": answer, "status": status}

    Thread(target=work, name=f"submit-{run_id}", daemon=True).start()
    return 200, {"message": T("正在提交到 C4（需要上传文件时可能要几分钟）。可以继续问别的问题；提交完成后这里会自动显示结果。"),
                 "run_id": run_id, "submitting": True}


def background_reply(dialog, run_id=None):
    """(status, reply) while a background submission of this conversation is running or has just finished, else None."""
    run_id = run_id or dialog.run_id
    job = dialog.background.get(run_id) if run_id else None
    if job is None:
        for key, value in dialog.background.items():      # the page may not know the run id yet
            if value["state"] == "submitting" or value.get("answer"):
                run_id, job = key, value
                break
    if job is None:
        return None
    if job["state"] == "submitting":
        seconds = int(time.monotonic() - job["started"])
        return 200, {"message": T("仍在提交到 C4（已 {0} 秒）。", seconds), "run_id": run_id, "submitting": True}
    dialog.background.pop(run_id, None)
    answer = job["answer"]
    return job["status"], {**answer, "run_id": answer.get("run_id") or run_id}

class DialogServer(ThreadingHTTPServer):
    def __init__(self, port):
        self.session_key = secrets.token_urlsafe(30)
        import zmap_threshold

        zmap_threshold.FETCH = fetch_reference_background      # the ZMAP reference behind the threshold UMAP
        self.dialog = Dialog()
        self.dialogs = {}
        content = (HERE / "index.html").read_text(encoding="utf-8")
        self.page = content.replace("ZMAP_SESSION_PLACEHOLDER", self.session_key).encode("utf-8")
        super().__init__(("127.0.0.1", port), Handler)

    def dialog_for(self, tab_id):
        if not tab_id:
            return self.dialog
        dialog = self.dialogs.pop(tab_id, None)
        if dialog is None:
            if len(self.dialogs) >= 16:
                self.dialogs.pop(next(iter(self.dialogs)))
            dialog = Dialog()
        self.dialogs[tab_id] = dialog
        return dialog


def existing_dialog(port):
    try:
        with closing(HTTPConnection("127.0.0.1", port, timeout=2)) as connection:
            connection.request("GET", "/")
            response = connection.getresponse()
            if response.status != 200:
                return False
            page = response.read(16_384)
            return b'<meta name="zmap-session"' in page and "<title>ZMAP 对话</title>".encode() in page
    except (OSError, HTTPException):
        return False


def prewarm_models():
    """Load the local models in the background so the first question does not pay the start-up cost. A failure
    is printed (and kept in logs/prewarm.log) instead of being swallowed: the features still work without them,
    but slower or without vector matching, and the reason should be findable."""
    import traceback

    for label, module, name in (("embedding model", "zmap_vector", "warm_embedding"),
                                ("tool-card vectors", "zmap_intents", "warm"),
                                ("chat model", "zmap_react_model", "warm_chat")):
        try:
            getattr(__import__(module), name)()
        except Exception as exc:  # noqa: BLE001
            message = f"[zmap prewarm] {label} failed: {type(exc).__name__}: {exc}"
            print(message, file=sys.stderr, flush=True)
            try:
                (HERE / "logs").mkdir(exist_ok=True)
                with (HERE / "logs" / "prewarm.log").open("a", encoding="utf-8") as stream:
                    stream.write(time.strftime("%Y-%m-%dT%H:%M:%S ") + message + "\n" + traceback.format_exc() + "\n")
            except OSError:
                pass


def stop_on_signal(signum, _frame):
    raise SystemExit(128 + signum)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT)
    parser.add_argument("--no-prewarm", action="store_true", help="start local models on first use instead")
    args = parser.parse_args()
    try:
        from zmap_uploads import clean_pending

        clean_pending(UPLOADS)
    except OSError:
        pass
    try:
        server = DialogServer(args.port)
    except OSError as exc:
        if exc.errno != errno.EADDRINUSE or not existing_dialog(args.port):
            raise
        url = f"http://127.0.0.1:{args.port}/"
        print(T("ZMAP 对话已经在运行。{0}", url), flush=True)
        if not args.no_browser:
            webbrowser.open(url)
        return
    for name in ("SIGTERM", "SIGHUP"):
        if hasattr(signal, name):
            signal.signal(getattr(signal, name), stop_on_signal)
    with server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(url, flush=True)
        if not args.no_prewarm:
            Thread(target=prewarm_models, name="zmap-prewarm", daemon=True).start()
        if not args.no_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            try:
                from zmap_react_model import shutdown_servers
                shutdown_servers()
            except ImportError:
                pass


if __name__ == "__main__":
    main()
