"""Compare gene sets from an uploaded var table with the registered ZMAP atlas."""

import json
import re
from dataclasses import dataclass
from pathlib import Path

from zmap_h5ad import frame_blocks, missing_value, text
from zmap_metadata import MetadataInput, boolean_flag, normalized, role_column
from zmap_i18n import T


REFERENCE_INDEX = Path(__file__).with_name("cache") / "atlas_gene_index.json"
ENSEMBL_GENE = re.compile(r"ens[a-z]*g\d+(?:\.\d+)?", re.I)
GENE_FEATURE_TYPES = {"gene expression", "gene", "rna", "gex"}


@dataclass
class GeneSets:
    identifier_column: str
    flag_columns: tuple
    all_names: dict
    selected_names: dict
    selected_rows: int = 0
    unknown_flags: int = 0


def read_gene_sets(node, info, flags):
    row_total, index, fields = info
    if row_total is None:
        raise MetadataInput(T("这份文件的 var 表暂时无法读取。"))
    identifier = (role_column(fields, ("gene_symbol", "gene_symbols", "gene_name", "symbol", "feature_name"))
                  or index or role_column(fields, ("gene_id", "gene_ids", "ensembl_id")))
    if identifier is None:
        raise MetadataInput(T("var 缺少可用于比较的基因符号或基因 ID。"))
    marker_columns = []
    for _, aliases, label in flags:
        name = role_column(fields, aliases)
        if not name:
            raise MetadataInput(T("这份文件的 var 缺少{0}标记列。", label))
        marker_columns.append(name)

    feature_type = role_column(fields, ("feature_types", "feature_type"))
    columns = tuple(dict.fromkeys(name for name in (identifier, feature_type, *marker_columns) if name))
    result = GeneSets(identifier, tuple(marker_columns), {}, {})
    for block in frame_blocks(node, columns, row_total):
        for values in zip(*block):
            row = dict(zip(columns, values))
            if feature_type and normalized(text(row[feature_type])) not in GENE_FEATURE_TYPES:
                continue
            value = row[identifier]
            name = "" if missing_value(value) else text(value).strip()
            key = normalized(name)
            if key:
                result.all_names.setdefault(key, name)
            states = [boolean_flag(row[column]) for column in marker_columns]
            if False in states:
                continue
            if None in states:
                result.unknown_flags += 1
                continue
            result.selected_rows += 1
            if key:
                result.selected_names.setdefault(key, name)
    return result


def reference_gene_sets(path=REFERENCE_INDEX):
    try:
        reference = json.loads(path.read_text(encoding="utf-8"))
        if not reference["symbols"] or len(reference["symbols"]) != len(reference["gene_ids"]):
            raise ValueError("Invalid gene index")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise MetadataInput(T("本机暂时无法读取已登记 ZMAP 参考的基因清单。")) from exc
    return reference


def gene_overlap(sets, reference):
    id_matches = sum(bool(ENSEMBL_GENE.fullmatch(name)) for name in sets.all_names)
    match_ids = id_matches > len(sets.all_names) / 2
    if match_ids:
        def key(value):
            return normalized(value).split(".", 1)[0]

        values = reference["gene_ids"]
        method = T("Ensembl 基因 ID（去掉版本号）")
    else:
        key = normalized
        values = reference["symbols"]
        method = T("基因符号（忽略大小写）")

    atlas = {key(name) for name in values if normalized(name)}
    totals = []
    for names in (sets.all_names, sets.selected_names):
        genes = {key(name) for name in names}
        totals.append((len(genes & atlas), len(genes)))
    return totals, method, len(atlas)
