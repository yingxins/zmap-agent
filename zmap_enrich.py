"""Pathway enrichment for zebrafish genes: KEGG, GO (BP / MF / CC) and Reactome, by over-representation (ORA) on
a list of genes and by preranked GSEA on all the genes of a differential expression, computed here with numpy
(the methods of gseapy, which needs scipy). Like differential expression, the plan is confirmed before it runs.

Inputs
    · the last differential expression table (its CSV in exports/: Wilcoxon here, or pseudobulk from C4): the
      significant genes (FDR, |log2FC|) up and down for ORA against the tested genes, and all tested genes ranked by
      sign(log2FC) · −log10(p) for GSEA;
    · a pasted list of genes (ORA against all genes annotated in the chosen databases);
    · the consensus markers of a ZMAP cell type or tissue (ORA against the genes of the ZMAP reference).

Gene sets are downloaded into cache/genesets/ (refreshed after 90 days); nothing about the user's data is sent
anywhere. Sources (free; KEGG is for academic use and its files are not redistributed: they stay in the cache,
never in the repository):

    KEGG      https://rest.kegg.jp/list/pathway/dre, /link/pathway/dre, /list/dre (NCBI gene id → symbol)
    GO        https://current.geneontology.org/annotations/gaf/DANRE-mod.gaf.gz (ZFIN's annotations) and
              https://current.geneontology.org/ontology/go-basic.obo; annotations are propagated up is_a / part_of
    Reactome  https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt, the Danio rerio rows

Genes are matched by symbol, case-insensitively; Reactome's NCBI gene ids become symbols through KEGG's list.
"""

import csv
import gzip
import io
import json
import math
import re
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

from zmap_i18n import T

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache" / "genesets"
EXPORTS = ROOT / "exports"
MAX_AGE = 90 * 86400
AGENT = "zmap-agent/1.0 (https://github.com/yingxins/zmap-agent)"
FETCH = None                     # tests: FETCH(url) -> bytes
_LOCK = threading.Lock()

URLS = {
    "kegg_pathways": "https://rest.kegg.jp/list/pathway/dre",
    "kegg_links": "https://rest.kegg.jp/link/pathway/dre",
    "kegg_genes": "https://rest.kegg.jp/list/dre",
    "go_gaf": "https://current.geneontology.org/annotations/gaf/DANRE-mod.gaf.gz",
    "go_obo": "https://current.geneontology.org/ontology/go-basic.obo",
    "reactome": "https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt",
}
DATABASES = ("kegg", "go_bp", "go_mf", "go_cc", "reactome")
DB_WORDS = {"kegg": r"kegg", "go_bp": r"(?<![a-z])(?:go[\s_-]*)?bp(?![a-z])|biological\s+process|生物过程",
            "go_mf": r"(?<![a-z])(?:go[\s_-]*)?mf(?![a-z])|molecular\s+function|分子功能",
            "go_cc": r"(?<![a-z])(?:go[\s_-]*)?cc(?![a-z])|cellular\s+component|细胞组分",
            "reactome": r"reactome"}
GO_WORD = r"(?<![a-z])go(?![a-z])|gene\s+ontology"
METHODS = ("ora", "gsea")
DEFAULTS = {"fdr": 0.05, "log2fc": 0.5, "min_size": 15, "max_size": 500, "permutations": 1000, "show_fdr": 0.25,
            "direction": "both", "metric": "signed_p", "seed": 123}
RANGES = {"fdr": (0.0001, 0.5, float), "log2fc": (0.0, 10.0, float), "min_size": (3, 200, int),
          "max_size": (20, 5000, int), "permutations": (100, 10000, int), "show_fdr": (0.001, 1.0, float)}
MIN_GENES = 3                    # a pasted list shorter than this is not a list to enrich
MAX_UNITS = 8                    # cell types of one pseudobulk table run together
TOP_TERMS = 200                  # rows per database and method kept (the CSV has these)
CURVES = 10                      # GSEA running-score curves kept per database
WANTS = re.compile(r"富集|通路分析|(?:pathway|通路)\s*(?:analysis|富集|enrichment)?|kegg|gsea|reactome|"
                   r"(?<![a-z])go\s*(?:富集|分析|terms?|enrichment|analysis)|gene\s+ontology|enrichment|"
                   r"(?<![a-z])ora(?![a-z])|over-?representation|功能注释", re.I)
NOT_ENRICH = re.compile(r"enrich_mean|富集(?:度|程度)?(?:是什么|指什么)|marker\s+enrichment", re.I)


class EnrichmentError(Exception):
    pass


def wants_enrichment(text):
    return bool(WANTS.search(text)) and not NOT_ENRICH.search(text)


def label(db):
    return {"kegg": "KEGG", "go_bp": T("GO 生物过程（BP）"), "go_mf": T("GO 分子功能（MF）"),
            "go_cc": T("GO 细胞组分（CC）"), "reactome": "Reactome"}[db]


def method_label(method):
    return {"ora": T("ORA（超几何检验）"), "gsea": T("GSEA（预排序，置换检验）")}[method]


# ───────────────────────────── gene sets ─────────────────────────────

def _download(key):
    """The raw file for ``key`` (URLS), from the cache when younger than MAX_AGE."""
    path = CACHE / f"{key}{''.join(Path(URLS[key]).suffixes[-1:]) if key.startswith('go_') else '.txt'}"
    with _LOCK:
        if path.is_file() and path.stat().st_size and time.time() - path.stat().st_mtime < MAX_AGE:
            return path.read_bytes()
        CACHE.mkdir(parents=True, exist_ok=True)
        zebrafish = key == "reactome"           # all species: only the Danio rerio rows are kept
        if FETCH is not None:
            data = FETCH(URLS[key])
            if zebrafish:
                data = b"".join(line + b"\n" for line in data.split(b"\n") if line.rstrip(b"\r").endswith(b"\tDanio rerio"))
        else:
            request = urllib.request.Request(URLS[key], headers={"User-Agent": AGENT})
            try:
                with urllib.request.urlopen(request, timeout=120) as response:
                    if zebrafish:
                        data = b"".join(line for line in response if line.rstrip(b"\r\n").endswith(b"\tDanio rerio"))
                    else:
                        data = response.read()
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                if path.is_file():               # an old copy is better than none
                    return path.read_bytes()
                raise EnrichmentError(T("下载 {0} 失败：{1}", URLS[key], exc)) from exc
        partial = path.with_suffix(path.suffix + ".part")
        partial.write_bytes(data)
        partial.replace(path)
        return data


def _text(key):
    data = _download(key)
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data.decode("utf-8", errors="replace")


def kegg_symbols():
    """{NCBI gene id: symbol} from KEGG's zebrafish gene list ("dre:30183\\tCDS\\t…\\tcdx4; caudal type …")."""
    out = {}
    for line in _text("kegg_genes").splitlines():
        parts = line.split("\t")
        if len(parts) < 4 or not parts[0].startswith("dre:"):
            continue
        symbol = re.split(r"[;,]", parts[3], maxsplit=1)[0].strip()
        if symbol and not symbol.startswith(("uncharacterized", "LOC")) and " " not in symbol:
            out[parts[0][4:]] = symbol
    return out


def kegg_sets():
    names = {}
    for line in _text("kegg_pathways").splitlines():
        if "\t" in line:
            ident, name = line.split("\t", 1)
            names[ident.replace("path:", "")] = re.sub(r"\s+-\s+Danio rerio \(zebrafish\)\s*$", "", name).strip()
    symbols = kegg_symbols()
    sets = {}
    for line in _text("kegg_links").splitlines():
        parts = line.split("\t")
        if len(parts) == 2 and parts[0].startswith("dre:"):
            symbol = symbols.get(parts[0][4:])
            if symbol:
                sets.setdefault(parts[1].replace("path:", ""), set()).add(symbol)
    return sets, names


def _obo():
    """{GO id: (name, namespace, parents)} from go-basic.obo (is_a and part_of), obsolete terms left out."""
    terms, current = {}, None
    for line in _text("go_obo").splitlines():
        line = line.strip()
        if line == "[Term]":
            current = {"parents": []}
            continue
        if line.startswith("[") and line.endswith("]"):
            current = None
            continue
        if current is None or ":" not in line:
            continue
        key, value = line.split(":", 1)
        value = value.strip()
        if key == "id":
            current["id"] = value
            terms[value] = current
        elif key == "name":
            current["name"] = value
        elif key == "namespace":
            current["namespace"] = value
        elif key == "is_a":
            current["parents"].append(value.split()[0])
        elif key == "relationship" and value.startswith("part_of "):
            current["parents"].append(value.split()[1])
        elif key == "is_obsolete" and value == "true":
            current["obsolete"] = True
    return {k: v for k, v in terms.items() if not v.get("obsolete") and "name" in v}


NAMESPACE = {"go_bp": "biological_process", "go_mf": "molecular_function", "go_cc": "cellular_component"}


def go_sets(db):
    """{GO id: symbols} for one namespace, each annotation also counted for all the term's ancestors
    (the true-path rule); NOT annotations are left out."""
    terms = _obo()
    ancestors = {}

    def up(term):
        if term in ancestors:
            return ancestors[term]
        ancestors[term] = {term}                 # guards against cycles
        found = {term}
        for parent in terms.get(term, {}).get("parents", ()):
            if parent in terms:
                found |= up(parent)
        ancestors[term] = found
        return found

    sets = {}
    for line in _text("go_gaf").splitlines():
        if line.startswith("!"):
            continue
        parts = line.split("\t")
        if len(parts) < 9 or "NOT" in parts[3].upper().split("|"):
            continue
        symbol, term = parts[2].strip(), parts[4].strip()
        if not symbol or term not in terms:
            continue
        for ancestor in up(term):
            if terms[ancestor].get("namespace") == NAMESPACE[db]:
                sets.setdefault(ancestor, set()).add(symbol)
    roots = {"GO:0008150", "GO:0003674", "GO:0005575"}         # the three roots say nothing
    return ({k: v for k, v in sets.items() if k not in roots},
            {k: terms[k]["name"] for k in sets if k not in roots})


def reactome_sets():
    symbols = kegg_symbols()
    sets, names = {}, {}
    for line in _text("reactome").splitlines():
        parts = line.split("\t")
        if len(parts) < 6 or parts[5].strip() != "Danio rerio":
            continue
        symbol = symbols.get(parts[0].strip())
        if symbol:
            sets.setdefault(parts[1], set()).add(symbol)
            names[parts[1]] = parts[3].strip()
    return sets, names


def gene_sets(db):
    """({id: sorted symbols}, {id: name}) for one database, parsed once and kept next to the downloads."""
    processed = CACHE / f"{db}.json"
    if processed.is_file() and time.time() - processed.stat().st_mtime < MAX_AGE:
        data = json.loads(processed.read_text())
        return data["sets"], data["names"]
    sets, names = kegg_sets() if db == "kegg" else reactome_sets() if db == "reactome" else go_sets(db)
    sets = {k: sorted(v) for k, v in sets.items() if v}
    names = {k: names.get(k, k) for k in sets}
    CACHE.mkdir(parents=True, exist_ok=True)
    processed.write_text(json.dumps({"sets": sets, "names": names}))
    return sets, names


def term_url(db, term):
    if db == "kegg":
        return f"https://www.kegg.jp/pathway/{term}"
    if db == "reactome":
        return f"https://reactome.org/content/detail/{term}"
    return f"https://amigo.geneontology.org/amigo/term/{term}"


def kegg_map_url(term, up, down):
    """KEGG's pathway map with the genes coloured (red up, blue down); the gene names go to KEGG only if the
    user opens the link."""
    marks = [f"{g}%09red" for g in up[:60]] + [f"{g}%09blue" for g in down[:60]]
    return f"https://www.kegg.jp/kegg-bin/show_pathway?map={term}&multi_query=" + "%0A".join(marks)


# ───────────────────────────── inputs ─────────────────────────────

def read_de(path):
    """{unit: [(gene, log2fc, p, fdr)]} from a DE table of this agent (Wilcoxon: gene, log2fc, …, pval, fdr;
    pseudobulk: gene, …, log2fc, …, p, fdr, cell_type). unit is the cell type, or "" for one contrast."""
    units = {}
    with Path(path).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            gene = (row.get("gene") or row.get("") or "").strip()

            def number(*keys):
                for key in keys:
                    value = row.get(key)
                    if value not in (None, "", "nan", "NaN", "NA"):
                        try:
                            return float(value)
                        except ValueError:
                            return None
                return None

            log2fc, p, fdr = number("log2fc", "logFC", "log2FoldChange"), number("p", "pval", "pvalue", "PValue"), \
                number("fdr", "padj", "FDR")
            if gene and log2fc is not None and p is not None:
                units.setdefault(row.get("cell_type") or "", []).append((gene, log2fc, p, fdr if fdr is not None else 1.0))
    return units


def genes_in(text, genes):
    """The genes a pasted list names, in order, once each (genes: casefolded name → name, as the dialog keeps)."""
    found = []
    for token in re.findall(r"[A-Za-z][\w.:-]*", text):
        name = genes.get(token.casefold().rstrip(".,;:"))
        if name and name not in found:
            found.append(name)
    return found


def atlas_genes():
    path = ROOT / "cache" / "atlas_gene_index.json"
    try:
        return [s for s in json.loads(path.read_text()).get("symbols") or [] if s]
    except (OSError, ValueError):
        return []


def need_input():
    return T("通路富集要先有一组基因，可以是：\n"
             "· 刚做完的差异表达（先说「做差异表达」，做完再说「做 KEGG 富集」）；\n"
             "· 直接给基因，例如「对 her1 her7 dlc tbx16 msgn1 做 GO 富集」；\n"
             "· ZMAP 某个细胞类型的 marker，例如「notochord 的 marker 富集在哪些通路」。")


# ───────────────────────────── the plan ─────────────────────────────

def new_plan(source, name, **fields):
    plan = {"kind": "enrich", "source": source, "name": name, "dbs": list(DATABASES),
            "methods": ["ora", "gsea"] if source == "de" else ["ora"], **DEFAULTS}
    plan.update(fields)
    return plan


def plan_from_de(last_de):
    """The plan for the last DE table: every cell type of a pseudobulk table (at most MAX_UNITS, those with the
    most significant genes first)."""
    units = read_de(last_de["csv"])
    if not units:
        raise EnrichmentError(T("上一次差异表达的结果表是空的，没法做富集。"))
    count = lambda rows: sum(1 for _, fc, _, q in rows if q < DEFAULTS["fdr"] and abs(fc) >= DEFAULTS["log2fc"])
    order = sorted(units, key=lambda u: -count(units[u]))
    plan = new_plan("de", last_de.get("label") or Path(last_de["csv"]).stem, csv=str(last_de["csv"]),
                    file=last_de.get("file") or "", de_method=last_de.get("method") or "",
                    units=order[:MAX_UNITS] if order != [""] else [""], all_units=order)
    return plan


def plan_from_genes(genes):
    return new_plan("genes", T("你给的 {0} 个基因", len(genes)), genes=list(genes), methods=["ora"])


def plan_from_markers(level, name, genes):
    return new_plan("markers", T("ZMAP {0} 的 marker", name), level=level, type=name, genes=list(genes), methods=["ora"])


def check(plan):
    if not plan["dbs"]:
        return T("至少要选一个数据库（KEGG、GO、Reactome）。")
    if not plan["methods"]:
        return T("至少要选一种方法（ORA 或 GSEA）。")
    if "gsea" in plan["methods"] and plan["source"] != "de":
        return T("GSEA 要用全部基因的排序，只有差异表达的结果才有；基因列表和 marker 只能做 ORA。")
    if plan["min_size"] >= plan["max_size"]:
        return T("基因集大小的下限要小于上限。")
    return ""


def question(plan):
    """The plan, in words, before it runs."""
    lines = [T("## 通路富集计划"), T("· 输入：{0}", plan["name"])]
    if plan["source"] == "de":
        units = [u for u in plan["units"] if u]
        if units:
            rest = len(plan["all_units"]) - len(units)
            lines.append(T("· 细胞类型：{0}{1}（pseudobulk 每个细胞类型一张表，各自做富集）", "、".join(units),
                           T("；另有 {0} 个没有选", rest) if rest > 0 else ""))
        lines.append(T("· 背景：这次差异表达检验过的所有基因"))
    elif plan["source"] == "genes":
        lines.append(T("· 基因：{0}", "、".join(plan["genes"][:30]) + ("…" if len(plan["genes"]) > 30 else "")))
        lines.append(T("· 背景：所选数据库里有注释的全部基因（没有差异表达的背景，结果偏宽松）"))
    else:
        lines.append(T("· 基因：{0} 个共识 marker", len(plan["genes"])))
        lines.append(T("· 背景：ZMAP 参考图谱里的全部基因"))
    lines.append(T("· 数据库：{0}", "、".join(label(db) for db in plan["dbs"])))
    lines.append(T("· 方法：{0}", "、".join(method_label(m) for m in plan["methods"])))
    if "ora" in plan["methods"] and plan["source"] == "de":
        direction = {"both": T("上调和下调分开做"), "up": T("只看上调"), "down": T("只看下调")}[plan["direction"]]
        lines.append(T("  ORA 的基因：FDR < {0} 且 |log2FC| ≥ {1}，{2}", plan["fdr"], plan["log2fc"], direction))
    if "gsea" in plan["methods"]:
        metric = {"signed_p": T("sign(log2FC) × −log10(p)"), "log2fc": "log2FC"}[plan["metric"]]
        lines.append(T("  GSEA 的排序：{0}；{1} 次置换", metric, plan["permutations"]))
    lines.append(T("· 基因集大小：{0}–{1} 个基因（和背景重叠的部分）；结果显示 FDR < {2} 的通路",
                   plan["min_size"], plan["max_size"], plan["show_fdr"]))
    sources = list(dict.fromkeys("GO" if db.startswith("go_") else label(db) for db in plan["dbs"]))
    lines.append(T("在本机计算（numpy 实现，方法同 gseapy）；第一次会从 {0} 下载基因集到本机缓存，不发送你的数据。",
                   "、".join(sources)))
    from zmap_pitfalls import block, enrichment_plan

    warnings = block(enrichment_plan(plan))
    if warnings:
        lines.append(warnings)
    lines.append(T("回复「确认」开始，或先改，例如「只用 KEGG」「去掉 GO CC」「只做 GSEA」「FDR 0.1」「log2FC 1」"
                   "「置换 2000 次」「最小 10 个基因」「只看上调」「按 log2FC 排序」「全部细胞类型」。"))
    return "\n".join(lines)


CONFIRM = re.compile(r"^\s*(?:确认|好的?|可以|开始|运行|跑吧|yes|ok(?:ay)?|confirm|go|run(?:\s+it)?|start)\s*[。.!！]?\s*$", re.I)
CANCEL = re.compile(r"^\s*(?:取消|算了|不用了|不要了|cancel|never\s*mind|stop)\s*[。.!！]?\s*$", re.I)


def update(plan, text, first=False):
    """Edits to the plan; True when something changed. first: the request itself, where 「做 GO 富集」 means GO only."""
    before = json.dumps(plan, sort_keys=True)
    lower = text.casefold()
    named = [db for db in DATABASES if re.search(DB_WORDS[db], lower, re.I)]
    if re.search(GO_WORD, lower, re.I) and not any(db.startswith("go_") for db in named):
        named += ["go_bp", "go_mf", "go_cc"]
    only = re.search(r"只用|只要|只做|只看|仅用|only|just", lower)
    drop = re.search(r"去掉|不要|删掉|除去|remove|drop|without|no\s", lower)
    add = re.search(r"加上|加入|也要|再加|add|include|also", lower)
    if named:
        if only or (first and not (drop or add)):
            plan["dbs"] = [db for db in DATABASES if db in named]
        elif drop:
            plan["dbs"] = [db for db in plan["dbs"] if db not in named]
        elif add:
            plan["dbs"] = [db for db in DATABASES if db in plan["dbs"] or db in named]
    methods = [m for m in METHODS if re.search(rf"(?<![a-z]){m}(?![a-z])", lower)]
    if methods:
        if only or not (drop or add):
            plan["methods"] = methods
        elif drop:
            plan["methods"] = [m for m in plan["methods"] if m not in methods]
        else:
            plan["methods"] = [m for m in METHODS if m in plan["methods"] or m in methods]
    for key, pattern in (("fdr", r"(?<![a-z_])(?:fdr|padj|q)\s*[=<:：]?\s*(0?\.\d+|\d(?:\.\d+)?e-?\d+)"),
                         ("log2fc", r"log2\s*_?\s*fc\s*[=≥>:：]?\s*(\d+(?:\.\d+)?)|倍数(?:变化)?\s*(\d+(?:\.\d+)?)"),
                         ("permutations", r"(?:置换|permutations?|perm)\D{0,6}(\d{3,5})|(\d{3,5})\s*次置换"),
                         ("min_size", r"(?:最小|至少|下限|min[_\s]?size|minimum)\D{0,8}(\d{1,3})(?:\s*个基因)?"),
                         ("max_size", r"(?:最大|最多|上限|max[_\s]?size|maximum)\D{0,8}(\d{2,4})(?:\s*个基因)?"),
                         ("show_fdr", r"(?:显示|show)\D{0,10}(?:fdr)?\s*[<=]?\s*(0?\.\d+)")):
        match = re.search(pattern, lower, re.I)
        if match:
            low, high, kind = RANGES[key]
            value = kind(float(next(g for g in match.groups() if g)))
            plan[key] = min(max(value, low), high)
    if re.search(r"只看上调|上调的|(?<![a-z])up(?:regulated)?\s*(?:genes\s*)?only|only\s+up", lower):
        plan["direction"] = "up"
    elif re.search(r"只看下调|下调的|(?<![a-z])down(?:regulated)?\s*(?:genes\s*)?only|only\s+down", lower):
        plan["direction"] = "down"
    elif re.search(r"上调和下调|上下调|both\s+directions|up\s+and\s+down", lower):
        plan["direction"] = "both"
    if re.search(r"按\s*log2\s*fc\s*排|rank(?:ed)?\s+by\s+log2\s*fc", lower):
        plan["metric"] = "log2fc"
    elif re.search(r"按\s*p\s*值?\s*排|rank(?:ed)?\s+by\s+p", lower):
        plan["metric"] = "signed_p"
    if plan["source"] == "de" and plan.get("all_units") and plan["all_units"] != [""]:
        if re.search(r"全部细胞类型|所有细胞类型|all\s+cell\s+types", lower):
            plan["units"] = plan["all_units"][:MAX_UNITS]
        else:
            chosen = [u for u in plan["all_units"] if re.search(rf"(?<![\w]){re.escape(u.casefold())}(?![\w])", lower)]
            if chosen:
                plan["units"] = chosen[:MAX_UNITS]
    return json.dumps(plan, sort_keys=True) != before


# ───────────────────────────── the job ─────────────────────────────

def _unit_input(plan, rows, universe_lower):
    """One unit's genes for the job: ranked (GSEA), up / down / list (ORA), background."""
    out = {"background": sorted({g for g, *_ in rows}) if rows else []}
    if rows:
        if "gsea" in plan["methods"]:
            scored = {}
            for gene, fc, p, _ in rows:
                score = fc if plan["metric"] == "log2fc" else math.copysign(-math.log10(max(p, 1e-300)), fc or 1e-12)
                if gene not in scored or abs(score) > abs(scored[gene]):
                    scored[gene] = score
            out["ranked"] = sorted(scored.items(), key=lambda kv: -kv[1])
        if "ora" in plan["methods"]:
            significant = [(g, fc) for g, fc, _, q in rows if q < plan["fdr"] and abs(fc) >= plan["log2fc"]]
            lists = {}
            if plan["direction"] in ("both", "up"):
                lists["up"] = sorted({g for g, fc in significant if fc > 0})
            if plan["direction"] in ("both", "down"):
                lists["down"] = sorted({g for g, fc in significant if fc < 0})
            out["lists"] = lists
    else:
        out["background"] = sorted(universe_lower.values())
        out["lists"] = {"genes": plan["genes"]}
    return out


def build_payload(plan):
    """(payload, summary): per unit the genes, per database the gene sets that have between min_size and max_size
    genes in the unit's background (by symbol, case-insensitively)."""
    sets_by_db = {db: gene_sets(db) for db in plan["dbs"]}
    if plan["source"] == "de":
        units = read_de(plan["csv"])
        chosen = [(u, units.get(u, [])) for u in plan["units"]]
        universe = {}
    else:
        chosen = [("", None)]
        annotated = {g.casefold(): g for sets, _ in sets_by_db.values() for genes in sets.values() for g in genes}
        if plan["source"] == "markers":
            atlas = {g.casefold(): g for g in atlas_genes()}
            universe = {k: v for k, v in atlas.items() if k in annotated} or annotated
        else:
            universe = annotated
    units, summary = [], []
    for unit, rows in chosen:
        genes = _unit_input(plan, rows, universe)
        lower = {g.casefold(): g for g in genes["background"]}
        dbs = {}
        for db, (sets, names) in sets_by_db.items():
            kept = {}
            for term, members in sets.items():
                inside = sorted({lower[m.casefold()] for m in members if m.casefold() in lower})
                if plan["min_size"] <= len(inside) <= plan["max_size"]:
                    kept[term] = inside
            dbs[db] = {"sets": kept, "names": {t: names.get(t, t) for t in kept}}
        if plan["source"] != "de":
            missing = [g for g in plan["genes"] if g.casefold() not in lower]
            genes["lists"] = {"genes": [lower[g.casefold()] for g in plan["genes"] if g.casefold() in lower]}
        else:
            missing = []
        units.append({"unit": unit, **genes, "dbs": dbs})
        summary.append({"unit": unit, "background": len(genes["background"]),
                        "lists": {k: len(v) for k, v in (genes.get("lists") or {}).items()},
                        "ranked": len(genes.get("ranked") or []), "missing": missing,
                        "sets": {db: len(v["sets"]) for db, v in dbs.items()}})
    spec = {key: plan[key] for key in ("methods", "dbs", "min_size", "max_size", "permutations", "seed")}
    return {"spec": spec, "units": units}, summary


def summary_lines(plan, summary):
    lines = []
    for item in summary:
        where = T("{0}：", item["unit"]) if item["unit"] else ""
        counts = "，".join(T("{0} {1} 个", {"up": T("上调"), "down": T("下调"), "genes": T("基因")}[k], n)
                          for k, n in item["lists"].items())
        sets = "、".join(f"{label(db)} {n}" for db, n in item["sets"].items())
        lines.append(T("· {0}背景 {1:,} 个基因{2}{3}；可用的基因集：{4}", where, item["background"],
                       T("，ORA {0}", counts) if counts else "", T("，GSEA 排序 {0:,} 个", item["ranked"]) if item["ranked"] else "",
                       sets))
        if item["missing"]:
            lines.append(T("  没有在数据库里找到注释的基因：{0}", "、".join(item["missing"][:20])
                           + ("…" if len(item["missing"]) > 20 else "")))
    return lines


# ───────────────────────────── the computation (here, numpy only) ─────────────────────────────
# gseapy needs scipy, which does not load on every machine (a missing liblapack); these follow gseapy's methods:
# ORA is the one-sided hypergeometric test (gseapy.enrich), GSEA the preranked test with weight 1 and gene-set
# permutations (gseapy.prerank): NES = ES / mean of the same-signed null ES, FDR as in GSEA (Subramanian 2005).

def bh(p):
    """Benjamini–Hochberg adjusted p-values."""
    import numpy as np

    p = np.asarray(p, dtype=float)
    if not len(p):
        return p
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def hypergeom_tail(x, n_total, n_set, n_drawn):
    """P(X ≥ x) for X ~ Hypergeometric(population n_total, n_set successes, n_drawn draws)."""
    if x <= 0:
        return 1.0
    top = min(n_set, n_drawn)
    if x > top:
        return 0.0
    log = lambda n, k: math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    denominator = log(n_total, n_drawn)
    terms = [log(n_set, k) + log(n_total - n_set, n_drawn - k) - denominator for k in range(x, top + 1)
             if n_drawn - k <= n_total - n_set]
    if not terms:
        return 0.0
    peak = max(terms)
    return min(1.0, math.exp(peak) * sum(math.exp(t - peak) for t in terms))


def ora(genes, background, sets, names):
    """Over-representation of ``genes`` in each set, against ``background``: rows sorted by p."""
    universe = set(background)
    listed = [g for g in dict.fromkeys(genes) if g in universe]
    annotated = set().union(*sets.values()) if sets else set()
    drawn = [g for g in listed if g in annotated]
    if len(drawn) < 3:
        return []
    chosen = set(drawn)
    n_total = len(universe & annotated) or len(universe)
    rows = []
    for term, members in sets.items():
        hits = [g for g in members if g in chosen]
        if not hits:
            continue
        p = hypergeom_tail(len(hits), n_total, len(members), len(drawn))
        rows.append({"term": term, "name": names.get(term, term), "size": len(members), "overlap": f"{len(hits)}/{len(members)}",
                     "ratio": round(len(hits) / len(drawn), 4), "p": p, "genes": sorted(hits)})
    for row, q in zip(rows, bh([r["p"] for r in rows])):
        row["fdr"] = float(q)
    rows.sort(key=lambda r: (r["p"], r["term"]))
    return rows


def _es(positions, weights, n):
    """Enrichment scores of sets given as sorted hit positions (rows of ``positions``, a 2-D array of k columns)
    in a ranked list of n genes with |score| ``weights``; also the index of the peak hit."""
    import numpy as np

    k = positions.shape[1]
    w = weights[positions]
    total = w.sum(axis=1, keepdims=True)
    total[total == 0] = 1.0
    hit = np.cumsum(w, axis=1) / total                       # P_hit just after each hit
    j = np.arange(1, k + 1)
    miss_after = (positions + 1 - j) / (n - k)                 # P_miss at each hit
    miss_before = (positions - (j - 1)) / (n - k)              # P_miss just before each hit
    high = hit - miss_after
    low = np.concatenate([np.zeros((len(hit), 1)), hit[:, :-1]], axis=1) - miss_before
    top, bottom = high.max(axis=1), low.min(axis=1)
    es = np.where(np.abs(top) >= np.abs(bottom), top, bottom)
    peak = np.where(np.abs(top) >= np.abs(bottom), high.argmax(axis=1), low.argmin(axis=1))
    return es, peak


def gsea(ranked, sets, names, permutations=1000, seed=123, curves=10):
    """Preranked GSEA: (rows sorted by FDR then p, {term: running-score curve} for the top ``curves`` terms)."""
    import numpy as np

    genes = [g for g, _ in ranked]
    scores = np.asarray([v for _, v in ranked], dtype=float)
    order = np.argsort(-scores, kind="stable")
    genes = [genes[i] for i in order]
    scores = scores[order]
    weights = np.abs(scores)
    where = {g: i for i, g in enumerate(genes)}
    n = len(genes)
    rng = np.random.default_rng(seed)
    observed, nulls, by_size = {}, {}, {}
    for term, members in sets.items():
        positions = np.asarray(sorted(where[g] for g in members if g in where))
        if len(positions) < 1 or len(positions) >= n:
            continue
        observed[term] = positions
        by_size.setdefault(len(positions), []).append(term)
    if by_size:
        # one random permutation per null draw; its first k positions are a uniform random set of size k, so every
        # set size gets its null distribution from the same matrix
        biggest = max(by_size)
        shuffled = np.argsort(rng.random((permutations, n), dtype=np.float32), axis=1)[:, :biggest].astype(np.int32)
        for size in by_size:
            nulls[size], _ = _es(np.sort(shuffled[:, :size], axis=1), weights, n)
    rows = []
    for term, positions in observed.items():
        (es,), (peak,) = _es(positions[None, :], weights, n)
        null = nulls[len(positions)]
        same = null[null >= 0] if es >= 0 else null[null < 0]
        mean = np.abs(same).mean() if len(same) else 0.0
        nes = es / mean if mean > 0 else 0.0
        p = ((np.sum(same >= es) if es >= 0 else np.sum(same <= es)) + 1) / (len(same) + 1)
        members = [genes[i] for i in positions]
        lead = members[: peak + 1] if es >= 0 else members[peak:]
        rows.append({"term": term, "name": names.get(term, term), "size": len(positions), "es": float(es), "nes": float(nes),
                     "p": float(min(p, 1.0)), "overlap": f"{len(lead)}/{len(positions)}", "genes": lead[:200],
                     "_null": null / mean if mean > 0 else null})
    # FDR (GSEA): among the same sign, the share of normalised null scores at least this extreme over the share of
    # observed ones
    for sign in (1, -1):
        group = [r for r in rows if (r["nes"] >= 0) == (sign > 0)]
        if not group:
            continue
        null = np.concatenate([r["_null"][(r["_null"] >= 0) == (sign > 0)] for r in group]) if group else np.array([])
        observed_nes = np.asarray([r["nes"] for r in group])
        null_sorted = np.sort(sign * null)
        obs_sorted = np.sort(sign * observed_nes)
        for r in group:
            value = sign * r["nes"]
            null_share = (len(null_sorted) - np.searchsorted(null_sorted, value, side="left")) / max(len(null_sorted), 1)
            obs_share = (len(obs_sorted) - np.searchsorted(obs_sorted, value, side="left")) / len(obs_sorted)
            r["fdr"] = float(min(1.0, null_share / obs_share)) if obs_share > 0 else 1.0
    for r in rows:
        r.pop("_null", None)
    rows.sort(key=lambda r: (r["fdr"], r["p"], r["term"]))
    # monotone: a term listed later never has a smaller FDR than one before it on the same side
    out_curves = {}
    for r in rows[:curves]:
        positions = observed[r["term"]]
        w = np.zeros(n)
        w[positions] = weights[positions]
        step = np.where(w > 0, w / (w.sum() or 1.0), -1.0 / (n - len(positions)))
        running = np.cumsum(step)
        keep = sorted(set(range(0, n, max(1, n // 300))) | {n - 1, int(np.argmax(np.abs(running)))})
        out_curves[r["term"]] = {"n": n, "x": keep, "y": [round(float(running[i]), 4) for i in keep],
                                 "hits": [int(h) for h in positions[:600]]}
    return rows, out_curves


def compute(payload, progress=None):
    """The job, here: per unit and database, ORA for each list and GSEA on the ranked genes. Same result shape the
    reply reads."""
    spec = payload["spec"]
    blocks, skipped = [], []
    for unit in payload["units"]:
        for db in spec["dbs"]:
            sets = unit["dbs"].get(db, {}).get("sets") or {}
            names = unit["dbs"].get(db, {}).get("names") or {}
            if not sets:
                skipped.append({"unit": unit["unit"], "db": db, "why": T("没有落在大小范围内的基因集")})
                continue
            if "ora" in spec["methods"]:
                for which, genes in (unit.get("lists") or {}).items():
                    rows = ora(genes, unit["background"], sets, names)
                    if not rows:
                        skipped.append({"unit": unit["unit"], "db": db, "list": which,
                                        "why": T("列表里有注释的基因不到 3 个")})
                        continue
                    blocks.append({"unit": unit["unit"], "db": db, "method": "ora", "list": which,
                                   "rows": rows[:TOP_TERMS], "all_rows": len(rows)})
            if "gsea" in spec["methods"] and unit.get("ranked"):
                rows, curves = gsea(unit["ranked"], sets, names, int(spec["permutations"]), int(spec.get("seed", 123)), CURVES)
                if rows:
                    blocks.append({"unit": unit["unit"], "db": db, "method": "gsea", "list": "", "rows": rows[:TOP_TERMS],
                                   "curves": curves, "ranked": len(unit["ranked"]), "all_rows": len(rows)})
            if progress:
                progress(unit["unit"], db)
    return {"state": "completed", "enrichment": blocks, "skipped": skipped}


def run(plan):
    """(data, summary): build the inputs and compute, here."""
    payload, summary = build_payload(plan)
    return compute(payload), summary


# ───────────────────────────── the result ─────────────────────────────

def _fmt(value):
    return f"{value:.2g}" if isinstance(value, (int, float)) and value == value else "—"


def reply(plan, data, run_id, summary=None):
    """(message, table, chart options, csv path) for a finished job; summary: what went in (summary_lines)."""
    order = {db: i for i, db in enumerate(DATABASES)}
    rank = {("ora", "up"): 0, ("ora", "genes"): 0, ("ora", "down"): 1, ("gsea", ""): 2}
    results = sorted(data.get("enrichment") or [], key=lambda b: (str(b["unit"]), order.get(b["db"], 9),
                                                                    rank.get((b["method"], b.get("list") or ""), 3)))
    folds = {}
    if plan["source"] == "de" and plan.get("csv") and Path(plan["csv"]).is_file():
        for unit, rows in read_de(plan["csv"]).items():
            folds[unit] = {g: fc for g, fc, _, _ in rows}
    EXPORTS.mkdir(exist_ok=True)
    stem = re.sub(r"[^\w.\-]+", "_", f"{run_id}_enrichment")[:80]
    csv_path = EXPORTS / f"{stem}.csv"
    lines = [T("## 通路富集结果"), T("输入：{0}；{1}；{2}", plan["name"], "、".join(label(db) for db in plan["dbs"]),
                                       "、".join(method_label(m) for m in plan["methods"]))]
    lines += summary_lines(plan, summary or [])
    from zmap_pitfalls import block, enrichment_plan

    small = [x for x in enrichment_plan(plan, summary or []) if x["kind"] == "list"]
    if small:
        lines.append(block(small))
    for item in data.get("skipped") or []:
        which = {"up": T("上调"), "down": T("下调"), "genes": ""}.get(item.get("list") or "", "")
        lines.append(T("· {0}{1} · {2}：跳过（{3}）", f"{item['unit']} · " if item.get("unit") else "", label(item["db"]),
                       T("ORA {0}", which).strip() if item.get("list") else
                       "GSEA" if item.get("method") == "gsea" else T("全部方法"), item.get("why", "")))
    options, table_rows = [], []
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["unit", "database", "method", "list", "term", "name", "size", "overlap_or_leading", "es", "nes",
                         "p", "fdr", "genes"])
        for block in results:
            unit, db, method, which = block["unit"], block["db"], block["method"], block.get("list") or ""
            for row in block["rows"]:
                writer.writerow([unit, db, method, which, row["term"], row["name"], row.get("size"), row.get("overlap"),
                                 row.get("es"), row.get("nes"), row.get("p"), row.get("fdr"), ";".join(row.get("genes") or [])])
            shown = [r for r in block["rows"] if (r.get("fdr") if r.get("fdr") is not None else 1) < plan["show_fdr"]]
            where = (f"{unit} · " if unit else "") + label(db) + " · " + ("GSEA" if method == "gsea" else
                                                                      T("ORA {0}", {"up": T("上调"), "down": T("下调"), "genes": ""}.get(which, which)).strip())
            if method == "gsea":
                up = sorted([r for r in shown if (r.get("nes") or 0) > 0], key=lambda r: r["fdr"])
                down = sorted([r for r in shown if (r.get("nes") or 0) < 0], key=lambda r: r["fdr"])
                lines.append(T("· {0}：FDR < {1} 的 {2} 条（正向富集 {3}，负向 {4}）{5}", where, plan["show_fdr"], len(shown), len(up),
                               len(down), T("；最显著：{0}", "、".join(r["name"] for r in (up[:2] + down[:2]))) if shown else ""))
            else:
                lines.append(T("· {0}：FDR < {1} 的 {2} 条{3}", where, plan["show_fdr"], len(shown),
                               T("；最显著：{0}", "、".join(r["name"] for r in sorted(shown, key=lambda r: r["fdr"])[:3])) if shown else ""))
            for r in sorted(shown, key=lambda r: r["fdr"])[:5]:
                table_rows.append([unit or "—", label(db), "GSEA" if method == "gsea" else f"ORA {which}".strip(), r["name"],
                                   _fmt(r.get("nes")) if method == "gsea" else str(r.get("overlap") or ""), _fmt(r.get("fdr"))])
            if block["rows"]:
                options.append({"label": where, "chart": chart(plan, block, where, folds.get(unit) or {})})
    if not results:
        lines.append(T("没有可以报告的结果（基因太少，或者没有基因集落在大小范围内）。"))
    lines.append(T("完整结果：{0}", csv_path.relative_to(ROOT) if csv_path.is_relative_to(ROOT) else csv_path))
    lines.append(T("点图里的一条通路，可以看它包含的基因{0}，并打开数据库里的页面。",
                   T("和 GSEA 的 running score 曲线") if "gsea" in plan["methods"] else ""))
    lines.append(T("来源 本机 · 超几何检验 / 预排序 GSEA（{0} 次置换）· {1}", plan["permutations"], run_id))
    table = {"kind": "metadata_summary", "headings": [T("细胞类型"), T("数据库"), T("方法"), T("通路"), T("NES / 重叠"), "FDR"],
             "rows": table_rows, "note": T("每组列出 FDR 最小的前 5 条；全部结果在 CSV 里。")} if table_rows else None
    return "\n".join(lines), table, options, csv_path


def chart(plan, block, where, fold=None):
    """The dot plot of one database × method × list: the 25 most significant terms. fold: gene → log2FC of the
    DE, to colour the genes of a term (and KEGG's map) by direction."""
    method = block["method"]
    rows = sorted(block["rows"], key=lambda r: (r.get("fdr") if r.get("fdr") is not None else 1, r.get("p") or 1))[:25]
    fold = fold or {}
    out = {"kind": "enrichment", "method": method, "db": block["db"], "title": where,
           "source": label(block["db"]), "scope": T("前 {0} 条通路", len(rows)),
           "show_fdr": plan["show_fdr"],
           "reading": (T("每行一条通路：横轴 NES（正 = 在上调一侧富集），点的大小 = leading edge 基因数，颜色 = FDR。")
                       if method == "gsea" else
                       T("每行一条通路：横轴 gene ratio（列表里落在这条通路的基因 / 列表里有注释的基因），点的大小 = 重叠基因数，颜色 = FDR。")),
           "rows": []}
    for r in rows:
        genes = r.get("genes") or []
        item = {"term": r["term"], "name": r["name"], "fdr": r.get("fdr"), "p": r.get("p"), "size": r.get("size"),
                "genes": genes[:80], "n_genes": len(genes), "url": term_url(block["db"], r["term"])}
        if method == "gsea":
            item.update(nes=r.get("nes"), es=r.get("es"))
            curve = (block.get("curves") or {}).get(r["term"])
            if curve:
                item["curve"] = curve
        else:
            item.update(ratio=r.get("ratio"), overlap=r.get("overlap"))
        if block["db"] == "kegg" and fold:
            up = [g for g in genes if fold.get(g, 0) > 0]
            down = [g for g in genes if fold.get(g, 0) < 0]
            item["map_url"] = kegg_map_url(r["term"], up, down)
        if fold:
            item["log2fc"] = [round(fold[g], 2) if g in fold else None for g in genes[:80]]
        out["rows"].append(item)
    return out


__all__ = ["wants_enrichment", "plan_from_de", "plan_from_genes", "plan_from_markers", "question", "update", "check",
           "run", "compute", "build_payload", "summary_lines", "reply", "ora", "gsea", "bh", "gene_sets", "read_de", "genes_in", "CONFIRM", "CANCEL",
           "EnrichmentError", "need_input", "MIN_GENES"]
