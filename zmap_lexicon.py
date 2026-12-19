"""Schema-grounded lexicon: recognise the selected file's own columns, labels and genes inside a question.

The old router matched whole sentences against hand-written word lists. This module instead builds a
vocabulary from the file itself (column names, observed category labels, var gene names) plus a small
table of everyday synonyms, and reports every piece it can find in the question. zmap_query assembles
those pieces into one structured query, so coverage grows by composition rather than one regex per
phrasing.
"""

from collections import OrderedDict
from dataclasses import dataclass, field
import re
from threading import Lock

from zmap_metadata import boolean_flag, normalized, visible_value

CATEGORY_LIMIT = 64          # columns with at most this many labels have their labels indexed
GENE_STOPWORDS = {"obs", "var", "true", "false", "hvg", "hvgs", "mt", "cell", "cells", "gene", "genes", "sample",
                  "samples", "rna", "atac", "zmap", "umap", "count", "counts", "mean", "median", "type", "types",
                  "per", "and", "the", "with", "file", "data", "is", "in", "of", "how", "many", "which", "a", "an"}
BOUNDARY = r"(?<![a-z0-9_]){}(?![a-z0-9_])"

# Everyday words for the things people ask about, each with the column names that usually hold them.
# A role resolves to a column only if the selected file has one; the first matching name wins.
ROLES = {
    "doublet": (r"双细胞|(?<![a-z0-9_])doublets?(?![a-z0-9_])", "obs", "bool",
                ("predicted_doublets", "predicted_doublet", "is_doublet", "doublet", "doublets"), "doublet"),
    "ribo": (r"核糖体(?:蛋白)?(?:基因)?|(?<![a-z0-9_])(?:ribosomal|ribo)(?![a-z0-9_])", "var", "bool",
             ("ribo", "ribosomal", "is_ribo", "ribosomal_gene"), "ribo"),
    "mito": (r"线粒体(?:基因)?|(?<![a-z0-9_])(?:mitochondri(?:a|al)|mito|mt)(?![a-z0-9_])", "var", "bool",
             ("mt", "mito", "mitochondrial", "is_mitochondrial", "mitochondrial_gene"), None),
    "hvg": (r"高(?:度)?(?:可)?变(?:异)?(?:基因)?|(?<![a-z0-9_])(?:hvgs?|highly[\s_-]+variable(?:[\s_-]+genes?)?)(?![a-z0-9_])",
            "var", "bool", ("highly_variable", "is_highly_variable", "hvg", "is_hvg"), None),
    "sample": (r"样本|样品|(?<![a-z0-9_])samples?(?![a-z0-9_])", "obs", "category",
               ("sample", "sample_id", "sample_name", "orig.ident"), None),
    "condition": (r"处理组|处理条件|实验条件|实验组|处理|条件|[两各每]组|(?<![a-z0-9_])(?:treatments?|treated|conditions?|perturb(?:ed|ations?))(?![a-z0-9_])",
                  "obs", "category", ("condition", "treatment", "treatment_group", "perturbation", "group"), None),
    "celltype": (r"细胞类型|细胞群|(?<![a-z0-9_])cell[\s_-]*types?(?![a-z0-9_])", "obs", "category",
                 ("cell_type", "celltype", "harmony_annot", "ZMAP_CellType", "annotation"), None),
    "tissue": (r"组织|(?<![a-z0-9_])tissues?(?![a-z0-9_])", "obs", "category",
               ("tissue", "tissue name", "tissue_type", "ZMAP_Tissue"), None),
    "batch": (r"批次|(?<![a-z0-9_])batch(?:es)?(?![a-z0-9_])", "obs", "category", ("batch",), None),
    "species": (r"物种|(?<![a-z0-9_])(?:species|organism)(?![a-z0-9_])", "obs", "category",
                ("species", "organism"), None),
    "cluster": (r"聚类|簇|(?<![a-z0-9_])(?:clusters?|leiden|louvain)(?![a-z0-9_])", "obs", "category",
                ("leiden", "louvain", "cluster", "clusters"), None),
    "individual": (r"(?<!斑马)鱼|个体|胚胎|幼鱼|(?<![a-z0-9_])(?:fish|individuals?|embryos?|larvae|larva|animals?)(?![a-z0-9_])",
                   "obs", "category", ("fish_id", "fish_identifier", "fish_number", "fish", "individual_id", "individual",
                                       "animal_id", "embryo_id", "embryo", "specimen_id", "subject_id", "donor_id"), None),
    "mito_share": (r"线粒体(?:基因)?(?:的)?(?:比例|占比|百分比|含量|比率)|(?<![a-z0-9_])(?:percent|pct|fraction)[\s_-]*(?:of[\s_-]*)?(?:mito(?:chondrial)?|mt)(?![a-z0-9_])|"
                   r"(?<![a-z0-9_])mito(?:chondrial)?[\s_-]*(?:percent(?:age)?|fraction|ratio)(?![a-z0-9_])", "obs", "numeric",
                   ("pct_counts_mt", "pct_counts_mito", "percent_mito", "percent.mt", "pct_mt", "mito_frac", "frac_mito"), None),
    "ribo_share": (r"核糖体(?:基因)?(?:的)?(?:比例|占比|百分比|含量)|(?<![a-z0-9_])(?:percent|pct|fraction)[\s_-]*(?:of[\s_-]*)?ribo(?:somal)?(?![a-z0-9_])",
                   "obs", "numeric", ("pct_counts_ribo", "percent_ribo", "pct_ribo"), None),
    "stage": (r"发育阶段|阶段|时期|时间点|(?<![a-z0-9_])(?:stages?|timepoints?)(?![a-z0-9_])", "obs", "category",
              ("stage", "stage_id", "timepoint", "time_id", "hpf"), None),
}
# 「ZMAP 预测的细胞类型」 "the predicted stage": the columns this tool's ZMAP annotation wrote, when the file has them.
# These phrases name a column of the upload, not the reference atlas.
PREDICTED_QUALIFIER = r"(?:(?<![a-z0-9_])zmap\s*(?:预测|注释|predicted|annotat(?:ed|ion))?|预测|(?<![a-z0-9_])predicted)\s*(?:的|出的|出来的|得到的)?\s*"
PREDICTED = {
    "ZMAP_CellType_predicted": r"(?:细胞类型|细胞群|类型|标签|注释|(?<![a-z0-9_])(?:cell[\s_-]*types?|celltypes?|labels?)(?![a-z0-9_]))",
    "ZMAP_Tissue_predicted": r"(?:组织|(?<![a-z0-9_])tissues?(?![a-z0-9_]))",
    "ZMAP_stage_predicted": r"(?:发育阶段|阶段|时期|(?<![a-z0-9_])stages?(?![a-z0-9_]))",
    "ZMAP_time_predicted": r"(?:发育时间|时间|(?<![a-z0-9_])(?:developmental\s+)?time(?![a-z0-9_]))",
    "ZMAP_CellType_predicted_prob": r"(?:概率|置信度|可信度|(?<![a-z0-9_])(?:probabilit(?:y|ies)|confidence)(?![a-z0-9_]))",
}
# What is being counted when no column is named.
ENTITIES = {
    "cells": (r"细胞|观测|(?<![a-z0-9_])(?:cells?|observations?|n_obs)(?![a-z0-9_])", "obs"),
    "genes": (r"基因|特征|(?<![a-z0-9_])(?:genes?|features?|n_vars)(?![a-z0-9_])", "var"),
}


@dataclass(frozen=True)
class Column:
    table: str
    name: str
    kind: str                     # bool, category, numeric, text, id
    distinct: int
    missing: int
    labels: tuple = ()            # observed labels (visible text) for bool/category columns
    has_true: bool = False


@dataclass(frozen=True)
class Mention:
    kind: str                     # column, value, gene, role, entity
    start: int
    end: int
    table: str
    column: str = None
    value: str = None
    role: str = None
    candidates: tuple = ()        # other columns that could also be meant (ambiguous labels or roles)

    @property
    def span(self):
        return self.end - self.start


@dataclass
class Lexicon:
    rows: dict
    columns: dict                 # table -> {name: Column}
    index_names: dict             # table -> index column name
    genes: dict = field(default_factory=dict)   # casefolded var index -> position

    def column(self, table, name):
        return self.columns.get(table, {}).get(name)

    def resolve_role(self, role):
        """All columns in this file that can stand for a role, best first."""
        _, table, kind, names, contains = ROLES[role]
        available = self.columns.get(table, {})
        found = [available[name] for name in names if name in available]
        if contains:
            found += [column for name, column in available.items()
                      if contains in name.casefold() and column not in found]
        found = [column for column in found if kind != "bool" or column.kind == "bool"]
        if kind == "bool" and len(found) > 1:
            # Prefer a flag that is actually set somewhere (a column that is all False tells nothing).
            informative = [column for column in found if column.has_true]
            found = informative + [column for column in found if column not in informative]
        if kind == "category":
            found = [column for column in found if column.kind in ("category", "bool", "text")]
        if kind == "numeric":
            found = [column for column in found if column.kind == "numeric"]
        return found

    def link(self, question):
        """Every recognisable piece of the question, longest first and never overlapping."""
        text = normalized(question)
        candidates = []
        for table, columns in self.columns.items():
            for name, column in columns.items():
                for variant in {name.casefold(), name.casefold().replace("_", " ")}:
                    for prefix in ("", f"{table}."):
                        pattern = BOUNDARY.format(re.escape(prefix + variant))
                        for match in re.finditer(pattern, text):
                            candidates.append(Mention("column", match.start(), match.end(), table, name))
        for name, noun in PREDICTED.items():
            if name in self.columns.get("obs", {}):
                for match in re.finditer(PREDICTED_QUALIFIER + noun, text):
                    candidates.append(Mention("column", match.start(), match.end(), "obs", name))
        labels = {}
        for table, columns in self.columns.items():
            for name, column in columns.items():
                if column.kind != "category":
                    continue
                for label in column.labels:
                    key = normalized(label)
                    if len(key) < 2 or re.fullmatch(r"[\d.\s-]+", key):
                        continue
                    labels.setdefault(key, []).append((table, name, label))
        for key, owners in labels.items():
            for match in re.finditer(BOUNDARY.format(re.escape(key)), text):
                table, name, label = owners[0]
                candidates.append(Mention("value", match.start(), match.end(), table, name, label,
                                          candidates=tuple((t, n) for t, n, _ in owners[1:])))
        for role, (pattern, table, *_rest) in ROLES.items():
            for match in re.finditer(pattern, text):
                resolved = self.resolve_role(role)
                column = resolved[0].name if resolved else None
                candidates.append(Mention("role", match.start(), match.end(), table, column, role=role,
                                          candidates=tuple((c.table, c.name) for c in resolved[1:])))
        for entity, (pattern, table) in ENTITIES.items():
            for match in re.finditer(pattern, text):
                candidates.append(Mention("entity", match.start(), match.end(), table, value=entity))
        if self.genes:
            for match in re.finditer(r"[a-z][a-z0-9_.:-]*[a-z0-9]", text):
                token = match[0]
                if token in self.genes and token not in GENE_STOPWORDS and len(token) >= 3:
                    candidates.append(Mention("gene", match.start(), match.end(), "var", value=token))
        priority = {"column": 0, "value": 1, "role": 2, "gene": 3, "entity": 4}
        candidates.sort(key=lambda m: (-m.span, priority[m.kind], m.start))
        taken, chosen = [], []
        for mention in candidates:
            if any(mention.start < end and start < mention.end for start, end in taken):
                continue
            taken.append((mention.start, mention.end))
            chosen.append(mention)
        return sorted(chosen, key=lambda m: m.start), text


def describe_column(node, table, name, n_rows):
    from zmap_h5ad import count_frame_values

    counts, missing = count_frame_values(node, name, n_rows)
    labels = [visible_value(value) for value, _ in counts.most_common()]
    flags = {boolean_flag(value) for value in counts}
    if counts and None not in flags:
        return Column(table, name, "bool", len(counts), missing, tuple(labels), True in flags)
    numeric = counts and all(isinstance(value, (int, float)) or hasattr(value, "dtype") and value.dtype.kind in "iuf"
                             for value in counts)
    if numeric and len(counts) > CATEGORY_LIMIT:
        return Column(table, name, "numeric", len(counts), missing)
    if len(counts) <= CATEGORY_LIMIT and len(counts) < max(2, n_rows - missing):
        return Column(table, name, "category", len(counts), missing, tuple(labels))
    if numeric:
        return Column(table, name, "numeric", len(counts), missing)
    return Column(table, name, "id" if len(counts) == n_rows - missing else "text", len(counts), missing)


_CACHE = OrderedDict()
_CACHE_LOCK = Lock()


def lexicon_for(path, dataset):
    """Build (or reuse) the lexicon of one uploaded file. Rebuilt whenever the file changes."""
    from zmap_h5ad import child, frame_info, frame_values

    key = (str(path), path.stat().st_mtime_ns)
    with _CACHE_LOCK:
        if key in _CACHE:
            _CACHE.move_to_end(key)
            return _CACHE[key]
    rows, columns, index_names = {}, {}, {}
    for table in ("obs", "var"):
        node = child(dataset, table)
        n_rows, index, fields = frame_info(node)
        if n_rows is None:
            continue
        rows[table], index_names[table], columns[table] = n_rows, index, {}
        for name in fields:
            try:
                columns[table][name] = describe_column(node, table, name, n_rows)
            except (TypeError, ValueError, KeyError, IndexError, OSError):
                continue
    genes = {}
    var = child(dataset, "var")
    if "var" in rows and index_names.get("var"):
        names = frame_values(var, index_names["var"], slice(0, rows["var"]))
        for position, name in enumerate(names):
            key_name = normalized(visible_value(name))
            genes[key_name] = None if key_name in genes else position   # None marks a duplicated name
    lexicon = Lexicon(rows, columns, index_names, {k: v for k, v in genes.items() if v is not None})
    with _CACHE_LOCK:
        _CACHE[key] = lexicon
        while len(_CACHE) > 4:
            _CACHE.popitem(last=False)
    return lexicon
