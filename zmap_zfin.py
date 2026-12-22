"""ZFIN's curated wild-type expression annotations, next to ZMAP and the papers (literature P4b).

ZFIN curators record, from published figures (mostly in situ hybridisation), where and when a gene is expressed:
gene, anatomy (super / sub structure), start and end stage, assay and publication. The two free download files
used here are fetched once into cache/zfin/ and refreshed after 90 days; nothing about the user is sent:

    https://zfin.org/downloads/wildtype-expression_fish.txt   Gene ID, Gene Symbol, Fish Name, Super Structure ID,
        Super Structure Name, Sub Structure ID, Sub Structure Name, Start Stage, End Stage, Assay, Assay MMO ID,
        Publication ID, Probe ID, Antibody ID, Fish ID
    https://zfin.org/downloads/stage_ontology.txt              Stage ID, Stage OBO ID, Stage Name, Begin Hours,
        End Hours

Only annotations that overlap ZMAP's time span (3–120 hpf) are compared with it. Anatomy names are mapped to ZMAP
cell types and tissues with zmap_markers.find_types, as the abstract sentences are.
"""

import re
import threading
import time
import urllib.error
import urllib.request
from functools import lru_cache
from pathlib import Path

from zmap_i18n import T

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache" / "zfin"
EXPRESSION_URL = "https://zfin.org/downloads/wildtype-expression_fish.txt"
STAGES_URL = "https://zfin.org/downloads/stage_ontology.txt"
MAX_AGE = 90 * 86400
MAX_BYTES = 300_000_000
ZMAP_HOURS = (3.0, 120.0)
AGENT = "zmap-agent/1.0 (https://github.com/yingxins/zmap-agent)"
FETCH = None                 # tests: FETCH(url) -> bytes
WANTS = re.compile(r"(?<![a-z])zfin(?![a-z])", re.I)
_LOCK = threading.Lock()


class ZfinError(Exception):
    pass


def wants_zfin(text):
    return bool(WANTS.search(text))


def _download(url, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")
    if FETCH is not None:
        temporary.write_bytes(FETCH(url))
    else:
        request = urllib.request.Request(url, headers={"User-Agent": AGENT})
        try:
            with urllib.request.urlopen(request, timeout=60) as response, temporary.open("wb") as out:
                total = 0
                while True:
                    block = response.read(1 << 20)
                    if not block:
                        break
                    total += len(block)
                    if total > MAX_BYTES:
                        raise ZfinError(T("ZFIN 的下载文件比预期大很多，已停止。"))
                    out.write(block)
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            temporary.unlink(missing_ok=True)
            raise ZfinError(T("下载 ZFIN 数据失败（{0}）。请检查这台电脑能否上网。", getattr(exc, "reason", exc))) from exc
    temporary.replace(path)


def _fresh(path):
    try:
        return time.time() - path.stat().st_mtime < MAX_AGE
    except OSError:
        return False


def ensure_files():
    """Download the two ZFIN files if they are missing or older than 90 days (an old copy is kept if the network
    fails). Returns (expression path, stages path)."""
    with _LOCK:
        paths = (CACHE / "wildtype-expression_fish.txt", CACHE / "stage_ontology.txt")
        for url, path in zip((EXPRESSION_URL, STAGES_URL), paths):
            if not _fresh(path):
                try:
                    _download(url, path)
                except ZfinError:
                    if not path.is_file():
                        raise
        return paths


def _rows(path):
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields and fields[0] in ("Gene ID", "Stage ID"):
                continue                         # a header line, if the file has one
            yield fields


def stage_hours(path):
    """{stage name (case-folded): (begin hours, end hours)}."""
    hours = {}
    for fields in _rows(path):
        if len(fields) >= 5:
            try:
                hours[fields[2].strip().casefold()] = (float(fields[3]), float(fields[4]))
            except ValueError:
                continue
    return hours


@lru_cache(maxsize=2)
def _index(expression_path, stages_path, stamp):
    """{gene symbol (case-folded): [annotation]} with each annotation's stage span in hours; read once per file."""
    hours = stage_hours(Path(stages_path))
    by_gene = {}
    for fields in _rows(Path(expression_path)):
        if len(fields) < 12 or not fields[1]:
            continue
        start = hours.get(fields[7].strip().casefold())
        end = hours.get(fields[8].strip().casefold())
        by_gene.setdefault(fields[1].strip().casefold(), []).append({
            "gene_id": fields[0].strip(), "gene": fields[1].strip(), "fish": fields[2].strip(),
            "super": fields[4].strip(), "sub": fields[6].strip(), "start": fields[7].strip(), "end": fields[8].strip(),
            "begin_hours": start[0] if start else None, "end_hours": end[1] if end else None,
            "assay": fields[9].strip(), "publication": fields[11].strip()})
    return by_gene


def annotations(gene):
    """ZFIN's wild-type annotations of a gene (downloading the files the first time); [] if ZFIN has none."""
    expression, stages = ensure_files()
    stamp = (expression.stat().st_mtime, stages.stat().st_mtime)
    return list(_index(str(expression), str(stages), stamp).get(gene.casefold(), []))


def in_zmap_time(row):
    begin, end = row.get("begin_hours"), row.get("end_hours")
    if begin is None or end is None:
        return True
    return begin <= ZMAP_HOURS[1] and end >= ZMAP_HOURS[0]


def anatomy(row):
    return f"{row['super']} / {row['sub']}" if row.get("sub") else row["super"]


def by_anatomy(rows):
    """[(anatomy, publications, stage span text, assays)] — the terms ordered by how many publications show them."""
    grouped = {}
    for row in rows:
        entry = grouped.setdefault(anatomy(row), {"pubs": set(), "begin": None, "end": None, "assays": set(),
                                                   "start": row["start"], "stop": row["end"]})
        entry["pubs"].add(row["publication"])
        entry["assays"].add(row["assay"])
        if row.get("begin_hours") is not None and (entry["begin"] is None or row["begin_hours"] < entry["begin"]):
            entry["begin"], entry["start"] = row["begin_hours"], row["start"]
        if row.get("end_hours") is not None and (entry["end"] is None or row["end_hours"] > entry["end"]):
            entry["end"], entry["stop"] = row["end_hours"], row["end"]
    ordered = sorted(grouped.items(), key=lambda item: (-len(item[1]["pubs"]), item[1]["begin"] or 0, item[0]))
    return [(name, len(e["pubs"]), _span(e), sorted(a for a in e["assays"] if a)) for name, e in ordered]


def _span(entry):
    if entry["begin"] is None:
        return f"{entry['start']} – {entry['stop']}"
    return f"{entry['start']} – {entry['stop']} ({_hours(entry['begin'])}–{_hours(entry['end'])} hpf)"


def _hours(value):
    return f"{value:g}"


@lru_cache(maxsize=1)
def _zmap_names():
    """[(level, name, pattern)] for every ZMAP cell type and tissue, with the words papers use (zmap_literature)."""
    try:
        from zmap_literature import _type_pattern
        from zmap_portal import reference

        descriptor = reference()[0]
    except Exception:  # noqa: BLE001 — without the portal index only zmap_markers' names are used
        return []
    return [(level, name, _type_pattern(name)) for level, key in (("CellType", "cell_types"), ("Tissue", "tissues"))
            for name in descriptor.get(key, []) if name and name != "未注释"]


def zmap_cells(rows):
    """{ZMAP cell type or tissue (level, name): set of publications} from the annotations' anatomy names
    (「tail bud」→ tailbud, 「Kupffer's vesicle」→ forerunner_cells)."""
    try:
        from zmap_markers import find_types
    except Exception:  # noqa: BLE001
        find_types = None
    named = {}
    for row in rows:
        words = anatomy(row).replace("/", " ")
        owners = set(find_types(words)) if find_types else set()
        spans = [((level, name), match.span()) for level, name, pattern in _zmap_names()
                 for match in [pattern.search(words)] if match]
        for owner, (start, end) in spans:      # 「presomitic mesoderm」 is not also 「mesoderm」
            if not any(s <= start and end <= e and (e - s) > (end - start) for _, (s, e) in spans):
                owners.add(owner)
        for owner in owners:
            named.setdefault(owner, set()).add(row["publication"])
    return named


def gene_page(rows):
    return f"https://zfin.org/{rows[0]['gene_id']}/expression" if rows and rows[0].get("gene_id") else "https://zfin.org"


def summary_line(gene, rows):
    """One line for the literature reply: how much ZFIN has, the top terms, and a link."""
    if not rows:
        return T("· ZFIN 里没有 {0} 的野生型表达注释。", gene)
    timed = [r for r in rows if in_zmap_time(r)]
    terms = [name for name, _, _, _ in by_anatomy(timed or rows)[:5]]
    pubs = len({r["publication"] for r in rows})
    return T("· ZFIN：{0} 有 {1} 条野生型表达注释，来自 {2} 篇论文；在 ZMAP 的时间范围内最常见的部位：{3} — [ZFIN 页面]({4})",
             gene, len(rows), pubs, ", ".join(terms) or "—", gene_page(rows))


def answer(gene):
    """「ZFIN 里 cdx4 在哪里表达」: the annotations grouped by anatomy, as text and a table."""
    rows = annotations(gene)
    if not rows:
        return {"message": T("ZFIN 里没有 {0} 的野生型表达注释。", gene)}
    grouped = by_anatomy(rows)
    timed = sum(1 for r in rows if in_zmap_time(r))
    lines = [T("ZFIN 里 {0} 的野生型表达注释：{1} 条，来自 {2} 篇论文，{3} 个部位；其中 {4} 条在 ZMAP 的时间范围（3–120 hpf）内。",
               gene, len(rows), len({r["publication"] for r in rows}), len(grouped), timed),
             T("这些是 ZFIN 人工从论文的图里整理的注释（多数是原位杂交）。完整页面：[ZFIN]({0})", gene_page(rows))]
    table = {"kind": "literature", "sortable": True, "show_first": 20,
             "headings": [T("部位"), T("论文数"), T("时期"), T("方法")],
             "rows": [[name, str(n), span, ", ".join(assays) or "—"] for name, n, span, assays in grouped]}
    return {"message": "\n".join(lines), "table": table}
