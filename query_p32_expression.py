"""Read a gene's RNA or promoter accessibility from Zebrahub P32 summaries."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import h5py
import numpy as np


DATASET_ID = "ds_zebrahub_multiome"
MEASURES = {
    "rna": ("P6_ZMAP_RNA_GROUPMEANS", "mean_cell_log1p_rna"),
    "promoter": ("P6_ZMAP_PROMOTER_GROUPMEANS", "mean_cell_log1p_atac"),
}
LINKS_ASSET = "MULTIOME_ATAC_PEAK_GENE_LINKS"


class QueryBlocked(Exception):
    pass


def registered_asset(asset_id):
    registry = Path.cwd()
    with (registry / "integrity_manifest.tsv").open(encoding="utf-8", newline="") as handle:
        record = next((row for row in csv.DictReader(handle, delimiter="\t")
                       if row.get("registry_id") == asset_id), None)
    if record is None:
        raise QueryBlocked(f"Registry 中缺少 {asset_id}。")
    source = Path(record["path"])
    if not source.is_file() or source.stat().st_size != int(record["size_bytes"]):
        raise QueryBlocked(f"C4 上的 {asset_id} 与登记记录不符。")
    return source, record


def column_values(group, key):
    item = group[key]
    if isinstance(item, h5py.Group):
        categories = item["categories"].asstr()[:]
        return [categories[index] if index >= 0 else None for index in item["codes"][:]]
    return item.asstr()[:] if h5py.check_string_dtype(item.dtype) else item[:]


def gene_index(var, gene):
    target = gene.casefold()
    symbols = column_values(var, "gene_symbol")
    ids = column_values(var, "gene_id")
    versioned = column_values(var, "gene_id_versioned")
    matches = [i for i, row in enumerate(zip(symbols, ids, versioned))
               if any(value and value.casefold() == target for value in row)]
    if len(matches) != 1:
        raise QueryBlocked("P32 汇总中无法唯一定位这个基因。请核对基因 ID 与数据覆盖。")
    index = matches[0]
    return index, symbols[index], ids[index]


def sparse_column(node, index):
    if node.attrs.get("encoding-type") != "csr_matrix":
        raise QueryBlocked("当前 P32 表达汇总的矩阵存储格式需要确认。")
    pointers = node["indptr"][:]
    positions = np.flatnonzero(node["indices"][:] == index)
    rows = np.searchsorted(pointers, positions, side="right") - 1
    values = np.zeros(len(pointers) - 1, dtype=float)
    if len(positions):
        np.add.at(values, rows, node["data"][positions])
    return values


def promoter_peaks(gene_id):
    path, record = registered_asset(LINKS_ASSET)
    peaks = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["gene_id"] == gene_id and row["is_promoter_overlap"] == "true":
                peaks.append({
                    "peak_id": row["peak_id"], "start0": int(row["start0"]),
                    "end0": int(row["end0"]), "seqname": row["seqname"],
                    "overlap_bp": int(row["promoter_overlap_bp"]),
                })
    return peaks, {"asset_id": LINKS_ASSET, "registered_sha256": record["sha256"]}


def query(gene, stages, cell_type, measure):
    asset_id, mean_key = MEASURES[measure]
    path, record = registered_asset(asset_id)
    with h5py.File(path, "r") as source:
        index, symbol, gene_id = gene_index(source["var"], gene)
        obs = source["obs"]
        groups = zip(column_values(obs, "stage_id"), column_values(obs, "timepoint"),
                     column_values(obs, "cell_type"), column_values(obs, "n_cells"),
                     sparse_column(source["X"], index),
                     sparse_column(source["layers"]["fraction_detected"], index))
        selected = []
        for stage_id, timepoint, label, cells, mean, fraction in groups:
            if stages and stage_id.casefold() not in stages and timepoint.casefold() not in stages:
                continue
            if cell_type and label.casefold() != cell_type.casefold():
                continue
            selected.append({
                "stage_id": stage_id, "timepoint": timepoint, "cell_type": label,
                "hpf": float(timepoint.lower().replace("hpf", "")),
                "n_cells": int(cells), mean_key: float(mean),
                "fraction_detected": float(fraction),
            })
    if not selected:
        raise QueryBlocked("Zebrahub P32 汇总未覆盖所选的阶段和细胞类型。")
    selected.sort(key=lambda row: (row["hpf"], -row[mean_key], row["cell_type"]))
    result = {
        "state": "completed", "analysis": "rna_expression_pattern", "dataset_id": DATASET_ID,
        "source_analysis": "P32", "asset_id": asset_id, "registered_sha256": record["sha256"],
        "gene": {"gene_id": gene_id, "gene_symbol": symbol},
        "value_definition": "Mean of per-cell log1p depth-normalized RNA counts, target sum 1e6",
        "detection_definition": "Fraction of cells with positive observed RNA counts",
        "groups": selected,
    }
    if measure == "promoter":
        peaks, link_asset = promoter_peaks(gene_id)
        result.update(
            analysis="promoter_accessibility", promoter_peaks=peaks, peak_links_asset=link_asset,
            coordinate_system="GRCz11 BED0", promoter_contract="Ensembl 99 TSS −2 kb / +500 bp",
            value_definition="Mean per-cell log1p(sum of overlapping peak counts / all-peak library * 1e6), including zeros.",
            detection_definition="Fraction of cells with a positive sum of overlapping peak counts.",
        )
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene", required=True)
    parser.add_argument("--measure", choices=MEASURES, default="rna")
    parser.add_argument("--stage", action="append", default=[])
    parser.add_argument("--cell-type")
    args = parser.parse_args()
    try:
        result = query(args.gene, {stage.casefold() for stage in args.stage}, args.cell_type, args.measure)
    except QueryBlocked as exc:
        result = {"state": "blocked", "message": str(exc)}
    print(json.dumps(result, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
