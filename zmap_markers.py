"""ZMAP consensus markers: 「PSM 有哪些 marker」「研究 neural crest 应该关注哪些基因」「tbx6 是哪个细胞类型的 marker」.

The tables are the ones zmap-tools uses (zmap.reference.markers): one row per (cell type, gene) with ranks for
specificity, contrast, cross-study consensus and prevalence, the fraction of cells expressing the gene inside
and outside the type, enrichment, how many independent studies support it, and whether it is a marker of this
type only. They are public CSV zips; the first question downloads them into cache/markers and later ones read
the local copy (no C4, no VPN).

Everything said here comes from those tables (and, when an upload is selected, from the file itself); the
recommendation is a ranking rule written out in the reply, not a model's opinion.
"""

import csv
import io
import re
import urllib.request
import zipfile
from functools import lru_cache
from pathlib import Path

from zmap_i18n import T, current

HERE = Path(__file__).resolve().parent
MARKER_DIR = HERE / "cache" / "markers"
EXPORTS = HERE / "exports"
URL = "https://pub-dbadc2c623224cb58d93cfa3b950fef5.r2.dev/csv/consensus_markers/ZMAP_{0}_consensus_report.csv.zip"
LEVELS = ("CellType", "Tissue")
TOP_SHARED = 50          # neighbours: overlap of the top markers
FOCUS = 5
TABLE_ROWS = 30
CHART_ROWS = 20

MARKER_CUE = re.compile(
    r"marker|标记(?:基因|物)|标志(?:基因|物)|特征基因|代表(?:性)?基因|特异(?:性)?(?:表达)?(?:的)?基因|"
    r"(?:关注|专注|重点(?:研究|看)|研究|聚焦).{0,12}(?:哪|什么).{0,6}基因|(?:哪|什么)(?:个|些)?基因.{0,12}(?:关注|专注|研究|代表|特异)|"
    r"(?<![a-z])(?:signature|characteristic|key|specific(?:ally expressed)?)\s+genes?|"
    r"(?<![a-z])focus\s+on|(?<![a-z])genes?\s+(?:should|to)\s+(?:i|we)\s+(?:study|focus|look)|"
    r"(?<![a-z])which\s+genes?\s+(?:should|to|best|mark|define|distinguish)", re.I)
REVERSE = re.compile(
    r"(?:是|属于)?(?:哪|什么)(?:一)?(?:个|种|些|类)?(?:细胞|组织|类型).{0,8}(?:的)?\s*(?:marker|标记|标志)|"
    r"(?:marker|markers)\s+(?:of|for)\s+(?:which|what)|(?:which|what)\s+(?:cell\s*types?|tissues?)\b.{0,40}marker", re.I)
GENES_ASKED = re.compile(   # asks which genes, as opposed to naming one
    r"(?:哪些|哪个|哪几个|什么)基因|推荐.{0,8}基因|基因.{0,8}(?:推荐|建议|入手|开始)|从.{0,6}基因.{0,4}(?:入手|开始)|"
    r"(?<![a-z])(?:which|what)\s+(?:\w+\s+){0,2}genes?(?![a-z])|(?<![a-z])genes?\s+(?:to|should|would|do\s+you|can|worth)(?![a-z])|"
    r"(?<![a-z])(?:recommend|suggest)\w*\b.{0,40}genes?(?![a-z])|(?<![a-z])genes?\b.{0,40}(?:recommend|suggest)", re.I)
EACH = re.compile(r"每(?:个|种|一个|一种)|各(?:个|种)|所有|全部|(?<![a-z])(?:each|every|all|per)(?![a-z])", re.I)
REFERENCE = re.compile(r"(?<![a-z0-9_])(?:zmap|atlas|reference)(?![a-z0-9_])|参考|图谱|研究|关注|专注|聚焦|应该|"
                       r"(?<![a-z])(?:focus|should|study)(?![a-z])", re.I)
DISTINGUISH = re.compile(r"区分|区别|分开|不同|(?<![a-z])(?:distinguish|tell\b.{0,40}\bapart|separate|versus|vs\.?|differ(?:ence|ent)?)(?![a-z])", re.I)
OVERVIEW = re.compile(r"细胞类型|组织|zmap|参考|图谱|(?<![a-z])(?:cell\s*types?|tissues?|atlas|reference)(?![a-z])", re.I)
RANKINGS = (     # a question that asks for one kind of marker sorts by that rank instead of the overall one
    ("rank_specificity", re.compile(r"特异|(?<![a-z])specific(?:ity)?(?![a-z])", re.I)),
    ("rank_contrast", re.compile(r"对比度|反差|(?<![a-z])contrast(?![a-z])", re.I)),
    ("rank_consensus", re.compile(r"共识|可重复|稳定|多(?:项|个)研究|(?<![a-z])(?:consensus|reproducib\w*|robust|across studies)(?![a-z])", re.I)),
    ("rank_prevalence", re.compile(r"普遍|广泛|覆盖|(?<![a-z])(?:prevalen\w*|broad(?:ly)?|most cells)(?![a-z])", re.I)),
)
def rank_name(key):
    return {"overall_rank": T("综合排名"), "rank_specificity": T("特异性排名"), "rank_contrast": T("对比度排名"),
            "rank_consensus": T("共识排名"), "rank_prevalence": T("普遍性排名")}[key]

ALIASES = {   # Chinese and common short names → (level, name); everything else comes from the tables
    "psm": ("CellType", "presomitic_meso"), "前体节中胚层": ("CellType", "presomitic_meso"),
    "未分节中胚层": ("CellType", "presomitic_meso"), "体节前中胚层": ("CellType", "presomitic_meso"),
    "尾芽": ("CellType", "tailbud"), "脊索": ("CellType", "notochord"), "近轴中胚层": ("CellType", "adaxial"),
    "近轴细胞": ("CellType", "adaxial"), "体节": ("CellType", "somites"), "肌节": ("CellType", "myotome"),
    "生骨节": ("CellType", "sclerotome"), "生皮节": ("CellType", "dermatome"), "慢肌": ("CellType", "slow_muscle"),
    "快肌": ("CellType", "fast_muscle"), "心肌": ("CellType", "cardiac_muscle"), "红细胞": ("CellType", "erythroid"),
    "红系": ("CellType", "erythroid"), "巨噬细胞": ("CellType", "macrophage"), "中性粒细胞": ("CellType", "neutrophil"),
    "黑色素细胞": ("CellType", "melanocyte"), "黄色素细胞": ("CellType", "xanthophore"), "虹彩细胞": ("CellType", "iridophore"),
    "肝细胞": ("CellType", "hepatocyte"), "围皮层": ("CellType", "periderm"), "晶状体": ("CellType", "lens"),
    "视网膜": ("CellType", "retina"), "感光细胞": ("CellType", "photoreceptors"), "耳囊": ("CellType", "otic"),
    "听囊": ("CellType", "otic"), "侧线": ("CellType", "lateral_line"), "孵化腺": ("CellType", "hatching_gland"),
    "原始生殖细胞": ("CellType", "pgc_progenitor"), "pgc": ("CellType", "pgc_progenitor"),
    "神经嵴前体": ("CellType", "neural_crest_progenitor"), "神经前体": ("CellType", "neural_progenitor"),
    "脊髓前体": ("CellType", "spinal_cord_progenitor"), "分化中的神经元": ("CellType", "differentiating_neurons"),
    "端脑": ("CellType", "telencephalon"), "间脑": ("CellType", "diencephalon"), "菱脑": ("CellType", "rhombocephalon"),
    "心内膜": ("CellType", "endocardial"), "血管": ("CellType", "vasculature"), "静脉": ("CellType", "vein"),
    "主动脉": ("CellType", "aorta"), "淋巴管": ("CellType", "lymphatic"), "前肾": ("CellType", "pronephros"),
    "离子细胞": ("CellType", "ionocytes"), "卵裂球": ("CellType", "blastomeres"), "先驱细胞": ("CellType", "forerunner_cells"),
    "前索板": ("CellType", "prechordal_plate"), "咽囊": ("CellType", "pharyngeal_pouch"),
    "外分泌胰腺": ("CellType", "exocrine_pancreas"), "内分泌胰腺": ("CellType", "endocrine_pancreas"),
    "肠上皮": ("CellType", "intestinal_epithelium"), "头部间充质": ("CellType", "head_mesenchyme"),
    "施万细胞": ("CellType", "schwann"), "成纤维细胞": ("CellType", "fibroblasts"), "肌腱": ("CellType", "tendon"),
    "基底表皮": ("CellType", "basal_epidermis"), "表层表皮": ("CellType", "superficial_epidermis"),
    "鳍芽间充质": ("CellType", "fin_bud_mesenchyme"),
    "神经嵴": ("Tissue", "neural_crest"), "神经脊": ("Tissue", "neural_crest"), "脊髓": ("Tissue", "spinal_cord"),
    "后脑": ("Tissue", "hindbrain"), "前脑": ("Tissue", "forebrain"), "中脑": ("Tissue", "midbrain"),
    "心脏": ("Tissue", "heart"), "肌肉": ("Tissue", "muscle"), "表皮": ("Tissue", "epidermis"), "眼": ("Tissue", "eye"),
    "肝脏": ("Tissue", "liver"), "胰腺": ("Tissue", "pancreas"), "肠": ("Tissue", "intestine"), "神经元": ("Tissue", "neurons"), "neuron": ("Tissue", "neurons"),
    "基板": ("Tissue", "placodes"), "侧板中胚层": ("Tissue", "lateral_plate"), "体节中胚层": ("Tissue", "somitic_meso"),
    "轴旁中胚层": ("Tissue", "somitic_meso"), "轴中胚层": ("Tissue", "axial_meso"), "中间中胚层": ("Tissue", "intermediate_meso"),
    "造血": ("Tissue", "hematopoietic"), "内皮": ("Tissue", "endothelial"), "咽": ("Tissue", "pharyngeal"), "鳍芽": ("Tissue", "fin_bud"),
}


class MarkersUnavailable(Exception):
    pass


# ───────────────────────────── tables ─────────────────────────────

def _download(level, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(".part")
    with urllib.request.urlopen(URL.format(level), timeout=60) as response:
        partial.write_bytes(response.read())
    zipfile.ZipFile(partial).testzip()
    partial.replace(path)


@lru_cache(maxsize=None)
def table(level):
    """{type: [row, …] sorted by overall rank}; a row is a dict with floats, ints, bools and a list of studies."""
    path = MARKER_DIR / f"ZMAP_{level}_consensus_report.csv.zip"
    if not path.is_file():
        try:
            _download(level, path)
        except Exception as exc:      # noqa: BLE001 — any failure means "not available", said with its reason
            raise MarkersUnavailable(T("ZMAP marker 表还没有下载，现在下载也没有成功（{0}）。可以在终端运行：\n{1}",
                                       type(exc).__name__,
                                       f"mkdir -p {MARKER_DIR} && curl -sSL -o {path} {URL.format(level)}")) from exc
    with zipfile.ZipFile(path) as archive:
        name = next(n for n in archive.namelist() if n.endswith(".csv") and not n.startswith("__MACOSX"))
        text = io.TextIOWrapper(archive.open(name), encoding="utf-8")
        by_type = {}
        for raw in csv.DictReader(text):
            studies = [s.strip(" '\"") for s in raw["supporting_study_names"].strip("[]").split(",") if s.strip(" '\"")]
            row = {"type": raw["celltype"], "gene": raw["gene"], "studies": studies,
                   "unique": raw["is_unique_marker"].strip().lower() == "true",
                   "hvg": raw["gene_is_hvg"].strip().lower() == "true"}
            for key in ("overall_rank", "rank_contrast", "rank_consensus", "rank_specificity", "rank_prevalence",
                        "gene_recurrence"):
                row[key] = int(float(raw[key]))
            for key in ("global_log2fc", "global_padj", "support_ratio", "frac_in_mean", "frac_out_mean", "enrich_mean",
                        "gene_mean"):
                row[key] = float(raw[key]) if raw[key] not in ("", "nan") else float("nan")
            by_type.setdefault(row["type"], []).append(row)
    for rows in by_type.values():
        rows.sort(key=lambda r: (r["overall_rank"], r["rank_specificity"], r["gene"]))
    return by_type


def _studies_total(row):
    return max(len(row["studies"]), round(len(row["studies"]) / row["support_ratio"])) if row["support_ratio"] > 0 else len(row["studies"])


@lru_cache(maxsize=None)
def gene_index(level):
    """casefolded gene → [(type, row)] sorted by the gene's rank in each type."""
    index = {}
    for name, rows in table(level).items():
        for row in rows:
            index.setdefault(row["gene"].casefold(), []).append((name, row))
    for hits in index.values():
        hits.sort(key=lambda hit: hit[1]["overall_rank"])
    return index


# ───────────────────────────── names ─────────────────────────────

@lru_cache(maxsize=1)
def aliases():
    """[(alias, (level, name))], longest first. Table names win over Chinese aliases."""
    names = {level: set(table(level)) for level in LEVELS}
    found = dict(ALIASES)
    first_words = {}
    for level in LEVELS:
        for name in names[level]:
            first_words.setdefault(name.split("_")[0], set()).add((level, name))
    for level in reversed(LEVELS):                  # cell-type names override tissue names when spelled the same
        for name in names[level]:
            spaced = name.replace("_", " ")
            for alias in (name, spaced, spaced + ("" if spaced.endswith("s") else "s")):
                found[alias.casefold()] = (level, name)
            if name.endswith("_progenitor"):
                short = name[: -len("_progenitor")]
                if short not in names["CellType"] and short not in names["Tissue"]:
                    found[short] = found[short.replace("_", " ")] = (level, name)
            if name.endswith("_meso"):
                found[spaced.replace(" meso", " mesoderm")] = (level, name)
    for word, owners in first_words.items():
        if len(owners) == 1 and len(word) >= 5 and word not in found:
            found[word] = next(iter(owners))
    return sorted(found.items(), key=lambda item: -len(item[0]))


def find_types(text):
    """Cell types / tissues named in the text, in order of appearance: [(level, name)]."""
    seen, ordered = set(), []
    for _, _, owner in find_type_spans(text):
        if owner not in seen:
            seen.add(owner)
            ordered.append(owner)
    return ordered


def find_type_spans(text):
    """[(start, end, (level, name))] in order of appearance, without overlaps."""
    lowered = text.casefold()
    hits = []
    for alias, owner in aliases():
        if re.match(r"[a-z0-9]", alias):
            pattern = rf"(?<![a-z0-9_]){re.escape(alias)}(?![a-z0-9_])"
        else:
            pattern = re.escape(alias)
        for match in re.finditer(pattern, lowered):
            if any(start < match.end() and match.start() < stop for start, stop, _ in hits):
                continue
            hits.append((match.start(), match.end(), owner))
    return sorted(hits)


def find_genes(text, level="CellType"):
    index = gene_index(level)
    return [token for token in re.findall(r"[a-z0-9][a-z0-9.\-:_]*[a-z0-9]", text.casefold())
            if token in index and len(token) >= 3]


def _join(items):
    return ("、" if current() == "zh" else ", ").join(items)


def level_word(level):
    return T("细胞类型") if level == "CellType" else T("组织")


# ───────────────────────────── ranking ─────────────────────────────

def _percent(value):
    return f"{100 * value:.0f}%"


def neighbours(level, name, count=3):
    """Types sharing the most top markers with this one: [(name, shared)]."""
    rows = table(level)
    mine = {r["gene"] for r in rows[name][:TOP_SHARED]}
    scored = []
    for other, other_rows in rows.items():
        if other == name:
            continue
        shared = len(mine & {r["gene"] for r in other_rows[:TOP_SHARED]})
        if shared:
            scored.append((other, shared))
    scored.sort(key=lambda item: (-item[1], item[0]))
    return scored[:count]


def focus_genes(rows, count=FOCUS):
    """The genes to study first: reproducible (most studies), detectable (expressed in many cells of the type),
    and specific (rare outside it); within those, the table's own overall order."""
    tiers = ((0.8, 0.3, 4.0), (0.6, 0.2, 2.0), (0.0, 0.0, 0.0))
    chosen = []
    for support, inside, enrich in tiers:
        for row in rows:
            if row in chosen:
                continue
            if row["support_ratio"] >= support and row["frac_in_mean"] >= inside and row["enrich_mean"] >= enrich:
                chosen.append(row)
                if len(chosen) == count:
                    return chosen
    return chosen


def also_marks(level, gene, name, limit=3):
    """Other types where this gene is a top marker too."""
    return [other for other, row in gene_index(level).get(gene.casefold(), [])
            if other != name and row["overall_rank"] <= TOP_SHARED][:limit]


def reason(level, row, name):
    parts = [T("{0}/{1} 项研究支持", len(row["studies"]), _studies_total(row)),
             T("类内 {0} 的细胞表达、类外 {1}（富集 {2:.0f} 倍）", _percent(row["frac_in_mean"]), _percent(row["frac_out_mean"]),
               row["enrich_mean"])]
    if row["unique"]:
        parts.append(T("unique marker，只在这一类里是 marker"))
    else:
        others = also_marks(level, row["gene"], name)
        parts.append(T("common marker，在 {0} 里也是靠前的 marker", _join(others)) if others else T("common marker"))
    return "；".join(parts) if current() == "zh" else "; ".join(parts)


def _ranking(text):
    for key, pattern in RANKINGS:
        if pattern.search(text):
            return key
    return "overall_rank"


def _row_cells(row):
    return [row["overall_rank"], row["gene"], f"{len(row['studies'])}/{_studies_total(row)}", _percent(row["frac_in_mean"]),
            _percent(row["frac_out_mean"]), f"{row['enrich_mean']:.1f}", f"{row['global_log2fc']:.1f}",
            row["rank_specificity"], row["rank_consensus"], row["rank_contrast"], T("是") if row["unique"] else ""]


def _headings():
    return [T("排名"), T("基因"), T("支持研究"), T("类内表达"), T("类外表达"), T("富集倍数"), "log2FC",
            T("特异性排名"), T("共识排名"), T("对比度排名"), T("唯一")]


def _export(level, name, rows):
    EXPORTS.mkdir(exist_ok=True)
    path = EXPORTS / f"ZMAP_{level}_{name}_markers.csv"
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["gene", "overall_rank", "rank_specificity", "rank_consensus", "rank_contrast", "rank_prevalence",
                         "support_ratio", "supporting_studies", "frac_in", "frac_out", "enrichment", "log2fc", "padj",
                         "unique_marker", "hvg", "marker_in_n_types"])
        for r in rows:
            writer.writerow([r["gene"], r["overall_rank"], r["rank_specificity"], r["rank_consensus"], r["rank_contrast"],
                             r["rank_prevalence"], r["support_ratio"], ";".join(r["studies"]), r["frac_in_mean"],
                             r["frac_out_mean"], r["enrich_mean"], r["global_log2fc"], r["global_padj"], r["unique"],
                             r["hvg"], r["gene_recurrence"]])
    try:
        return str(path.relative_to(HERE))
    except ValueError:
        return str(path)


def _chart(level, name, rows, focus, upload):
    return {"kind": "markers", "title": T("{0} 的 marker：表达该基因的细胞比例", name),
            "source": T("ZMAP 共识 marker 表（zmap-tools）"), "scope": level_word(level), "level": level, "type": name, "upload": bool(upload),
            "genes": [r["gene"] for r in rows], "frac_in": [round(r["frac_in_mean"], 4) for r in rows],
            "frac_out": [round(r["frac_out_mean"], 4) for r in rows],
            "support": [f"{len(r['studies'])}/{_studies_total(r)}" for r in rows],
            "rank": [r["overall_rank"] for r in rows], "unique": [r["unique"] for r in rows],
            "mean": [round(r["gene_mean"], 3) for r in rows],
            "focus": [r["gene"] for r in focus]}


# ───────────────────────────── replies ─────────────────────────────

def markers_of(level, name, text="", upload=None):
    rows = table(level)[name]
    ranking = _ranking(text)
    ordered = sorted(rows, key=lambda r: (r[ranking], r["overall_rank"], r["gene"]))
    focus = focus_genes(rows)
    near = neighbours(level, name)
    lines = [T("ZMAP 参考里{0}「{1}」共有 {2:,} 个共识 marker 基因（来自 zmap-tools 的跨研究共识 marker 表）。",
               level_word(level), name, len(rows))]
    if ranking != "overall_rank":
        lines.append(T("按{0}排序：{1}", rank_name(ranking), _join(r["gene"] for r in ordered[:10])))
    else:
        lines.append(T("综合排名前 10：{0}", _join(r["gene"] for r in ordered[:10])))
    lines.append("")
    lines.append(T("建议优先研究的基因（多数研究都支持、这一类里表达的细胞多、其他细胞里很少表达）："))
    for i, row in enumerate(focus, 1):
        lines.append(f"{i}. {row['gene']}：{reason(level, row, name)}" if current() == "zh"
                     else f"{i}. {row['gene']}: {reason(level, row, name)}")
    if near:
        closest, shared = near[0]
        lines.append("")
        lines.append(T("最相近的{0}：{1}（前 {2} 个 marker 里共有的个数）。", level_word(level),
                       _join(f"{other}（{n}）" if current() == "zh" else f"{other} ({n})" for other, n in near), TOP_SHARED))
        theirs = {r["gene"] for r in table(level)[closest]}
        apart = [r for r in rows[:100] if r["gene"] not in theirs][:5]
        if apart:
            lines.append(T("要和 {0} 区分开，可以看不在 {0} marker 表里的：{1}。", closest,
                           _join(f"{r['gene']}（{_percent(r['frac_in_mean'])}/{_percent(r['frac_out_mean'])}）"
                                     if current() == "zh" else f"{r['gene']} ({_percent(r['frac_in_mean'])}/{_percent(r['frac_out_mean'])})"
                                     for r in apart)))
    exported = _export(level, name, rows)
    table_rows = [_row_cells(r) for r in ordered[:TABLE_ROWS]]
    note = T("前 {0} 个，按{1}；完整的 {2:,} 个基因已存为 {3}。类内/类外表达 = 这一类中 / 其他细胞中表达该基因的细胞比例（各研究平均）。",
             len(table_rows), rank_name(ranking), len(rows), exported)
    reply = {"message": "\n".join(lines),
             "table": {"kind": "markers", "headings": _headings(), "rows": table_rows, "note": note},
             "chart": _chart(level, name, ordered[:CHART_ROWS], focus, upload),
             "routing": {"method": "markers", "op": "markers", "level": level, "type": name, "ranking": ranking}}
    reply["message"] += "\n" + T("可以点图下方的基因，在 ZMAP UMAP 上看它的表达；或者问「{0} 和 {1} 怎么区分」。",
                                 name, near[0][0] if near else T("另一个细胞类型"))
    return reply


def distinguish(level, a, level_b, b):
    rows_a, rows_b = table(level)[a], table(level_b)[b]
    genes_a, genes_b = {r["gene"] for r in rows_a}, {r["gene"] for r in rows_b}
    only_a = [r for r in rows_a if r["gene"] not in genes_b][:8]
    only_b = [r for r in rows_b if r["gene"] not in genes_a][:8]
    shared = [r for r in rows_a[:TOP_SHARED] if r["gene"] in {x["gene"] for x in rows_b[:TOP_SHARED]}]
    lines = [T("区分 {0} 和 {1}（ZMAP 共识 marker 表）：", a, b),
             T("· 只是 {0} 的 marker（不在 {1} 的 marker 表里）：{2}", a, b, _join(r["gene"] for r in only_a) or T("无")),
             T("· 只是 {0} 的 marker（不在 {1} 的 marker 表里）：{2}", b, a, _join(r["gene"] for r in only_b) or T("无")),
             T("· 两者前 {0} 个 marker 里共有 {1} 个：{2}", TOP_SHARED, len(shared), _join(r["gene"] for r in shared[:10]) or T("无"))]
    lines.append(T("共有的基因适合确认大类，单独的基因适合把两类分开。"))
    rows = [[a, *(_row_cells(r)[1:6])] for r in only_a] + [[b, *(_row_cells(r)[1:6])] for r in only_b]
    return {"message": "\n".join(lines),
            "table": {"kind": "markers", "headings": [T("属于"), T("基因"), T("支持研究"), T("类内表达"), T("类外表达"), T("富集倍数")],
                      "rows": rows},
            "chart": _chart(level, a, only_a, only_a[:3], False) if only_a else None,
            "routing": {"method": "markers", "op": "distinguish", "types": [a, b]}}


def which_types(gene):
    lines, rows = [], []
    for level in LEVELS:
        hits = gene_index(level).get(gene.casefold())
        if hits:
            gene = hits[0][1]["gene"]
            break
    for level in LEVELS:
        hits = gene_index(level).get(gene.casefold(), [])
        if not hits:
            continue
        lines.append(T("{0} 是 {1} 个{2}的 marker；排名最靠前的：{3}。", gene, len(hits), level_word(level),
                       _join(f"{name}（#{row['overall_rank']}）" if current() == "zh" else f"{name} (#{row['overall_rank']})"
                                 for name, row in hits[:5])))
        if level == "CellType":
            rows = [[name, row["overall_rank"], f"{len(row['studies'])}/{_studies_total(row)}", _percent(row["frac_in_mean"]),
                     _percent(row["frac_out_mean"]), f"{row['enrich_mean']:.1f}", T("是") if row["unique"] else ""]
                    for name, row in hits[:TABLE_ROWS]]
    if not lines:
        return {"message": T("{0} 不在 ZMAP 共识 marker 表里（任何细胞类型或组织都没有把它列为 marker）。可以问「{0} 在 ZMAP 里哪里表达」看它的表达分布。", gene),
                "routing": {"method": "markers", "op": "gene_not_marker", "gene": gene}}
    lines.append(T("排名是它在那一类 marker 中的名次（1 最靠前）。"))
    return {"message": "\n".join(lines),
            "table": {"kind": "markers", "headings": [T("细胞类型"), T("排名"), T("支持研究"), T("类内表达"), T("类外表达"), T("富集倍数"), T("唯一")],
                      "rows": rows} if rows else None,
            "routing": {"method": "markers", "op": "which_types", "gene": gene}}


def overview(level):
    rows = []
    for name in sorted(table(level)):
        focus = focus_genes(table(level)[name], 4)
        rows.append([name, len(table(level)[name]), _join(r["gene"] for r in focus)])
    return {"message": T("ZMAP 共识 marker 表里有 {0} 个{1}。每一类建议优先看的基因见下表；问「X 有哪些 marker」看某一类的详细列表。",
                         len(rows), level_word(level)),
            "table": {"kind": "markers", "headings": [level_word(level), T("marker 数"), T("建议优先研究的基因")], "rows": rows},
            "routing": {"method": "markers", "op": "overview", "level": level}}


# ───────────────────────────── upload check ─────────────────────────────

def _upload_check(root, context, level, name, genes, text=""):
    """Are these markers detected in the selected upload, and inside the matching cell type if it has one?"""
    import h5py
    import numpy as np

    from zmap_analysis import NotAnalysis, choose_matrix, read_rows
    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    try:
        path, file = current_upload(root, "", context)
    except (MetadataInput, OSError):
        return None, None
    if context.get("upload_id") != file["upload_id"] or not file["name"].casefold().endswith(".h5ad"):
        return None, None
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        positions = {g: lexicon.genes.get(g.casefold()) for g in genes}
        present = {g: p for g, p in positions.items() if p is not None}
        missing = [g for g, p in positions.items() if p is None]
        n_cells, n_genes = lexicon.rows.get("obs", 0), lexicon.rows.get("var", 0)
        if not present or not n_cells:
            return T("你选中的 {0} 里没有这些基因（{1}）。", file["name"], _join(genes)), file["name"]
        column, inside, label = None, None, name
        mentions, _ = lexicon.link(text) if text else ([], None)
        # Only a label spelled exactly where the question names the type (「PSM」), not a word inside a longer
        # name ("mesoderm" in "presomitic mesoderm").
        spans = {(start, end) for start, end, (_, owner) in find_type_spans(text) if owner == name}
        typed = [m for m in mentions if m.kind == "value" and m.table == "obs" and (m.start, m.end) in spans]
        if typed:
            column, label = typed[0].column, typed[0].value
        for c in [] if column else sorted(lexicon.columns.get("obs", {}).values(), key=lambda c: (not c.name.startswith("ZMAP_CellType"), c.name)):
            if c.kind == "category" and any(label.casefold() == name.casefold() for label in c.labels):
                column = c.name
                break
        try:
            kind, layer, node = choose_matrix(dataset, n_cells, n_genes)
        except NotAnalysis:
            return None, None
        rng = np.random.default_rng(0)
        rows = np.arange(n_cells) if n_cells <= 50_000 else np.sort(rng.choice(n_cells, 50_000, replace=False))
        try:
            indptr, indices, data = read_rows(node, rows, n_genes)
        except NotAnalysis:
            return None, None
        if column is not None:
            from zmap_analysis import _cell_labels

            labels = np.asarray(_cell_labels(dataset["obs"], n_cells, column), dtype=object)[rows]
            inside = np.asarray([str(v).casefold() == str(label).casefold() for v in labels])
        cell_of = np.repeat(np.arange(len(rows)), np.diff(indptr))
        parts = []
        for gene, position in present.items():
            hit = np.zeros(len(rows), dtype=bool)
            hit[cell_of[(indices == position) & (data > 0)]] = True
            if inside is not None and inside.any() and (~inside).any():
                parts.append(T("{0} 在 {1} 中 {2} 检出、其余细胞 {3}", gene, label, _percent(hit[inside].mean()), _percent(hit[~inside].mean())))
            else:
                parts.append(T("{0} 在 {1} 的细胞中检出", gene, _percent(hit.mean())))
        sep = "；" if current() == "zh" else "; "
        text = T("在你选中的 {0} 里：{1}。", file["name"], sep.join(parts))
        if inside is not None:
            text += T("（按 obs.{0} = {1}，共 {2:,} 个细胞）", column, label, int(inside.sum()))
        if missing:
            text += T(" 文件里没有：{0}。", _join(missing))
        if len(rows) < n_cells:
            text += T(" 按随机 {0:,} 个细胞计算。", len(rows))
        from zmap_provenance import notes

        caution = notes(dataset, [column]) if column else ""
        if caution:
            text += "\n" + caution
        return text, file["name"]


# ───────────────────────────── entry point ─────────────────────────────

def wants_markers(text):
    return bool(MARKER_CUE.search(text) or REVERSE.search(text))


def _defer_to_upload(text, context, types, root):
    """With an upload selected, 「PSM 的 marker」 where PSM is one of the file's own labels, or 「每个 cluster 的
    marker」, is the local differential-expression question; ZMAP words keep it here."""
    if not (isinstance(context, dict) and context.get("upload_id")) or REFERENCE.search(text):
        return False
    if EACH.search(text):
        return True
    try:
        import h5py

        from zmap_lexicon import lexicon_for
        from zmap_metadata import MetadataInput, current_upload

        path, file = current_upload(root, "", context)
        if not file["name"].casefold().endswith(".h5ad"):
            return False
        with h5py.File(path, "r") as dataset:
            mentions, _ = lexicon_for(path, dataset).link(text)
        # A label of the file's own annotation; labels of ZMAP_* columns are ZMAP names, answered here
        # (with a check in the file).
        # A file label that is only part of a longer ZMAP name ("mesoderm" in "presomitic mesoderm") is not the
        # file's own group being named.
        spans = [(start, end) for start, end, _ in find_type_spans(text)]
        inside = lambda m: any(start <= m.start and m.end <= end and (m.start, m.end) != (start, end) for start, end in spans)
        return any(m.kind == "value" and m.table == "obs" and not _zmap_column(m.column) and not inside(m)
                   for m in mentions) or not types
    except (MetadataInput, OSError, ImportError):
        return False


def _zmap_column(name):
    return bool(name) and name.casefold().startswith("zmap_")


def try_markers(root, question, context=None):
    """Answer a ZMAP marker question, or None when it is not one (or belongs to the selected upload)."""
    from zmap_metadata import normalized

    text = normalized(question)
    cue = wants_markers(text)
    asks_genes = bool(GENES_ASKED.search(text))
    if not (cue or asks_genes or DISTINGUISH.search(text)):
        return None
    context = context if isinstance(context, dict) else {}
    try:
        types = find_types(text)
        # Without a marker word, a named type plus a question about genes (「研究脊索该看哪些基因」,
        # "what genes do you recommend for the notochord"), or two named types to tell apart.
        if not cue and not (asks_genes and types) and len(types) < 2:
            return None
        genes = [g for g in find_genes(text) if not any(g == n.casefold() for _, n in types)]
    except MarkersUnavailable as exc:
        return {"message": str(exc), "routing": {"method": "markers", "op": "unavailable"}}
    if _defer_to_upload(text, context, types, root):
        return None
    try:
        if REVERSE.search(text) and genes and not types:
            return which_types(genes[0])
        if len(types) >= 2 and (DISTINGUISH.search(text) or len(types) == 2):
            (level_a, a), (level_b, b) = types[:2]
            return distinguish(level_a, a, level_b, b)
        if types:
            level, name = types[0]
            reply = markers_of(level, name, text, upload=context.get("upload_id"))
            if context.get("upload_id"):
                check, _ = _upload_check(root, context, level, name, list(reply["chart"]["focus"]), text)
                if check:
                    reply["message"] += "\n\n" + check
            return reply
        if EACH.search(text):
            if not OVERVIEW.search(text):
                return None             # 「每个 leiden 的 marker」 is about a file, not ZMAP
            return overview("Tissue" if re.search(r"组织|(?<![a-z])tissues?(?![a-z])", text) else "CellType")
        return {"message": T("要看哪个细胞类型或组织的 marker？例如「presomitic_meso 有哪些 marker」或「研究 neural crest 应该关注哪些基因」。"
                             "ZMAP marker 表里有 {0} 个细胞类型、{1} 个组织；说「每个细胞类型的 marker」可以看总表。",
                             len(table("CellType")), len(table("Tissue"))),
                "routing": {"method": "markers", "op": "which_type"}}
    except MarkersUnavailable as exc:
        return {"message": str(exc), "routing": {"method": "markers", "op": "unavailable"}}
