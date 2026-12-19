"""Table-driven routing for reference and C4 questions, and the upload-vs-reference source decision.

Old style: a chain of if/elif where the first matching keyword wins, so the order of the checks decided
the answer and anything unmatched silently went to the ZMAP website.

New style:
    1. CUES     — one vocabulary per kind of signal (data source, task, view), in one place.
    2. TABLE    — (source, task) → workflow, or a short explanation when the combination is not offered.
    3. Conflicts (two sources, or two incompatible tasks) are asked about instead of resolved by order.

route_workflow() returns the same outcomes the old chain produced, so Dialog can run either and compare.
"""

from dataclasses import dataclass
import re
from zmap_i18n import T

# ───────────────────────────── 1. vocabulary ─────────────────────────────
# Data sources. "c4" on its own is weak: it also appears when people mention where P32 runs.
SOURCE_CUES = {
    "zmap": r"(?<![a-z0-9_])zmap(?![a-z0-9_])|reference atlas|参考图谱|官网|网站|网页|zmap\.pages\.dev",
    "p32": r"zebrahub|(?<![a-z0-9])p32(?![a-z0-9])",
    "snapshot": r"注册快照|快照|原始\s*umi",
}
WEAK_SNAPSHOT = r"(?<![a-z0-9])c4(?![a-z0-9])"
# Tasks, from most specific to generic. "expression" is generic: a specific task in the same sentence refines it.
TASK_CUES = {
    "report": r"报告|(?<![a-z])report(?![a-z])",
    "trajectory": r"轨迹|时序|走势|(?<![a-z])trajectory(?![a-z])|time.course",
    "promoter": r"启动子|可及性|峰值|峰坐标|(?<![a-z])(?:promoters?|accessibility|peaks?)(?![a-z])",
    "expression": r"表达(?!\s*矩阵)|(?<![a-z])express(?:es|ed|ion|ing)?(?![a-z])(?!\s+matrix)|(?<![a-z])rna levels?(?![a-z])|"
                  r"(?<![a-z])tpm(?![a-z])|表达量|检出率|检出比例|哪些细胞|哪种细胞|(?<![a-z])which cell\s*types?(?![a-z])",
}
DISTRIBUTION = r"分布|在哪(?:里|儿)|(?<![a-z])distribution(?![a-z])"
PAIRED = r"rna.{0,6}atac|atac.{0,6}rna"
REJECT = r"差异表达|富集|因果|调控|pseudobulk|differential expression"

# ───────────────────────────── 2. decision table ─────────────────────────────
# (source, task) → workflow name, or "!" + explanation when the combination is not offered.
# source None = not stated; task None = no task word (a follow-up such as 「只看 14 hpf」).
TABLE = {
    (None, "expression"): "portal",
    ("zmap", "expression"): "portal",
    ("p32", "expression"): "expression",
    ("snapshot", "expression"): "atlas",
    ("zmap", None): "portal",
    ("p32", None): "expression",
    ("snapshot", None): "atlas",
    (None, "umap"): "portal",
    ("zmap", "umap"): "portal",
    ("p32", "umap"): "!表达 UMAP 当前使用 ZMAP 网站的二维坐标和基因轨道。可以说「画 cdx4 的 ZMAP UMAP」。",
    ("snapshot", "umap"): "!表达 UMAP 当前使用 ZMAP 网站的二维坐标和基因轨道。可以说「画 cdx4 的 ZMAP UMAP」。",
    (None, "official"): "portal",
    ("zmap", "official"): "portal",
    ("p32", "groups"): "expression",
    ("p32", "official"): "expression",
    (None, "promoter"): "promoter",
    ("p32", "promoter"): "promoter",
    ("snapshot", "promoter"): "promoter",
    ("zmap", "promoter"): "!ZMAP reference 提供单细胞 RNA 表达。启动子峰和可及性可用 Zebrahub ATAC 查询。",
    (None, "trajectory"): "submit",
    ("zmap", "trajectory"): "portal",
    ("p32", "trajectory"): "expression",
    ("snapshot", "trajectory"): "atlas",
    (None, "report"): "gene-report",
    ("zmap", "report"): "gene-report",
    ("p32", "report"): "gene-report",
    ("snapshot", "report"): "gene-report",
}
# Specific tasks that may appear together, and what the pair means.
COMPATIBLE = {
    frozenset({"report", "trajectory"}): "report",       # 「轨迹报告」: the report contains the trajectories
    frozenset({"promoter", "groups"}): "promoter",       # P32 promoter results drawn as a dot plot
    frozenset({"trajectory", "umap"}): "umap",           # 「在 UMAP 上看走势」
}
TASK_LABEL = {"report": "基因报告", "trajectory": "轨迹", "promoter": "启动子", "umap": "UMAP", "official": "官网气泡图",
              "groups": "分组气泡图", "expression": "表达"}
SOURCE_LABEL = {"zmap": "ZMAP 参考图谱", "p32": "Zebrahub（P32）", "snapshot": "C4 快照"}


@dataclass(frozen=True)
class Cues:
    sources: frozenset
    tasks: frozenset
    view: str = None
    paired: bool = False
    atac: bool = False


def read_cues(lower, view=None, has_gene=False):
    sources = {name for name, pattern in SOURCE_CUES.items() if re.search(pattern, lower)}
    if re.search(WEAK_SNAPSHOT, lower) and not sources:
        sources.add("snapshot")
    tasks = {name for name, pattern in TASK_CUES.items() if re.search(pattern, lower)}
    if has_gene and re.search(DISTRIBUTION, lower):
        tasks.add("expression")
    if view:
        tasks.add(view)
    paired = bool(re.search(PAIRED, lower)) and "trajectory" in tasks
    return Cues(frozenset(sources), frozenset(tasks), view, paired, "atac" in lower)


def route_workflow(cues, previous=None, gene_changed=False):
    """("workflow", name) | ("workflow", None) when no cue at all | ("input", message) to explain or ask."""
    if cues.paired:
        return "workflow", "submit"
    sources = set(cues.sources)
    if "zmap" in sources and cues.atac:
        return "input", T(TABLE[("zmap", "promoter")][1:])
    if len(sources) > 1:
        if "snapshot" in sources and "zmap" in sources:       # 「ZMAP 的 C4 快照」 is one source
            sources.discard("zmap")
        else:
            names = T(" 和 ").join(T(SOURCE_LABEL[s]) for s in sorted(sources))
            return "input", T("这句话同时提到了 {0}。要查哪一个？（目前一次查一个来源）", names)
    source = next(iter(sources), None)
    specific = set(cues.tasks) - {"expression"}
    if len(specific) > 1:
        task = COMPATIBLE.get(frozenset(specific))
        if task is None:
            names = T(" 和 ").join(T(TASK_LABEL[t]) for t in sorted(specific))
            return "input", T("这句话同时提到了 {0}。要做哪一个？（可以分两句问）", names)
    else:
        task = next(iter(specific), None) or ("expression" if "expression" in cues.tasks else None)
    # A bare 「画成气泡图」 redraws or continues the previous result; Dialog's follow-up logic decides.
    if source is None and task == "groups":
        return "workflow", None
    # Follow-up 「它的表达量呢」 after a P32 answer stays on P32 unless a new gene or source is named.
    if source is None and task == "expression" and previous == "expression" and not gene_changed:
        return "workflow", "expression"
    if source is None and task is None:
        return "workflow", None
    outcome = TABLE.get((source, task))
    if outcome is None:
        return "input", T("{0}不提供{1}。", SOURCE_LABEL.get(source, T('这个数据源')), TASK_LABEL.get(task, T('这项查询')))
    if outcome.startswith("!"):
        return "input", T(outcome[1:])
    return "workflow", outcome


# ───────────────────────────── 3. upload or reference ─────────────────────────────
UPLOAD_WORDS = (r"(?:这个|这份|这张|当前|该|我的|我们的|上传的?|本地)\s*(?:h5ad|数据集?|文件|矩阵|样本)|"
                r"(?<![a-z0-9_])(?:obs|var|h5ad)(?![a-z0-9_])|"
                r"(?<![a-z])(?:this|current|uploaded|my|our)\s+(?:file|dataset|data)(?![a-z])")
PRESENCE = (r"在(?:不在)?\s*(?:这个|这份|当前|我的|上传的?)?\s*(?:数据集?|文件|表格?|var|h5ad|矩阵)\s*(?:里|中|内)?\s*(?:吗|么|不|呢)?|"
            r"(?:数据集?|文件|表格?|var|矩阵)\s*(?:里|中|内)?\s*(?:有没有|有|包含|含)|有没有|在不在|是否(?:在|有|包含)|"
            r"(?<![a-z])(?:contains?|includes?|present in|in (?:the|my|this) (?:data|file|dataset))(?![a-z])")
REFERENCE_ONLY_TASKS = {"report", "trajectory", "promoter", "umap", "official", "groups"}
ANSWER_UPLOAD = r"^(?:1|上传|我的|本地|文件|数据|upload|mine|my data|uploaded)"
ANSWER_REFERENCE = r"^(?:2|zmap|参考|图谱|官网|reference|atlas)"
SOURCE_QUESTION = "你选中了上传文件 {0}。这句是想看你上传的数据，还是 ZMAP 参考图谱？回复「上传数据」或「ZMAP」即可，本次对话会记住你的选择。"


def decide_source(lower, cues, has_gene, upload_selected, schema_mention, gene_in_upload, preference=None,
                  previous=None, other_signals=False):
    """'upload' | 'reference' | 'ask' | 'presence' | None (not a question this decision applies to).

    presence: 「X 在数据里吗」 / "is X in my data" — whether the selected file contains the gene.
    other_signals: anything besides the gene was recognised — a column, label or concept of the file
    (高变 / highly variable), an operation (多少 / how many, 哪些 / which, median, > …), a stage or a cell
    type. Recognition comes from bilingual vocabularies, so this never depends on which leftover words
    (呢、吗、what about…) a question happens to contain. With no such signal and no task, we do not know
    what is wanted for the gene, so it is as ambiguous as an expression question — unless it continues a
    previous reference answer (「tbx6 呢」 / "and tbx6?" after a ZMAP query).
    """
    if not upload_selected or not has_gene:
        return None
    reference = bool(cues.sources) or bool(cues.tasks & REFERENCE_ONLY_TASKS)
    if not cues.tasks and not reference and re.search(PRESENCE, lower):
        return "presence"
    if "expression" not in cues.tasks:
        if cues.tasks or reference or previous or other_signals:
            return None
    upload = bool(re.search(UPLOAD_WORDS, lower)) or schema_mention
    if upload and reference:
        return None                     # comparing both is not offered yet; keep the existing behaviour
    if upload:
        return "upload"
    if reference or not gene_in_upload:
        return "reference"
    return preference or "ask"


def source_answer(text):
    """The user's reply to the source question, or None if the message is a new question."""
    lower = re.sub(r"[\s。.!！,，]", "", text.casefold())
    if len(lower) > 12:
        return None
    if re.search(ANSWER_UPLOAD, lower):
        return "upload"
    if re.search(ANSWER_REFERENCE, lower):
        return "reference"
    return None
