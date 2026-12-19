"""Summarize measured RNA from the registered ZMAP reference on a compute node."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

ASSET_ID = "ZMAP_MASTER_251209"
RUNS = Path.cwd() / "runs" / "atlas_expression"
PYTHON = sys.executable   # this script is run on the cluster by remote_python; the job uses the same one


def write_json(path, data):
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        json.dump(data, stream, ensure_ascii=False, allow_nan=False)
    Path(stream.name).replace(path)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def asset_record():
    with Path("integrity_manifest.tsv").open(encoding="utf-8", newline="") as handle:
        record = next(row for row in csv.DictReader(handle, delimiter="\t")
                      if row["registry_id"] == ASSET_ID)
    path = Path(record["path"])
    if not path.is_file() or path.stat().st_size != int(record["size_bytes"]):
        raise ValueError("ZMAP reference 文件与 Registry 记录不符。")
    return {"asset_id": ASSET_ID, "path": str(path), "registered_sha256": record["sha256"]}


def lookup_gene(source, name):
    var = source["var"]
    symbols = var[var.attrs["_index"]].asstr()[:]
    ids = var["gene_ids"].asstr()[:]
    key = name.casefold()
    matches = [i for i, (symbol, gene_id) in enumerate(zip(symbols, ids))
               if key in (symbol.casefold(), gene_id.casefold())]
    if len(matches) != 1:
        raise ValueError("ZMAP reference 里无法唯一定位该基因，请核对基因名或 Ensembl ID。")
    index = matches[0]
    return {"gene_symbol": str(symbols[index]), "gene_id": str(ids[index]), "column": index}


def plan_for_gene(name, code):
    import h5py

    asset = asset_record()
    with h5py.File(asset["path"], "r") as source:
        gene = lookup_gene(source, name)
        layer = source["layers/raw_nolog"]
        if layer.attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("ZMAP reference 的原始 UMI 层需要核对矩阵布局。")
    identity = {"asset": asset, "gene": gene, "code_sha256": sha256(code).hexdigest()}
    run_id = "atlas-" + sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:24]
    return dict(identity, analysis="atlas_expression", run_id=run_id)


def compute(run_dir):
    import h5py
    import numpy as np

    plan = read_json(run_dir / "plan.json")
    asset, gene = plan["asset"], plan["gene"]
    if asset != asset_record():
        raise ValueError("ZMAP reference 的登记版本在提交后发生变化。")
    with h5py.File(asset["path"], "r") as source:
        obs = source["obs"]
        cell_labels = obs["ZMAP_CellType"]["categories"].asstr()[:]
        cell_codes = obs["ZMAP_CellType"]["codes"][:]
        times = obs["time_id"][:]
        valid = np.isfinite(times) & (cell_codes >= 0)
        hours, time_codes = np.unique(times[valid], return_inverse=True)
        group_ids = time_codes * len(cell_labels) + cell_codes[valid]
        group_sizes = np.bincount(group_ids, minlength=len(hours) * len(cell_labels))
        raw = source["layers/raw_nolog"]
        pointers = raw["indptr"][:]
        if len(pointers) != len(times) + 1:
            raise ValueError("细胞注释与计数矩阵行数不一致。")
        detected = np.zeros(len(times), dtype=bool)
        expression = np.zeros(len(times), dtype=np.float64)
        for start in range(0, len(times), 4096):
            end = min(start + 4096, len(times))
            first, last = int(pointers[start]), int(pointers[end])
            indices = raw["indices"][first:last]
            hits = np.flatnonzero(indices == gene["column"])
            if not len(hits):
                continue
            values = raw["data"][first:last]
            offsets = pointers[start:end + 1].astype(np.int64) - first
            nonempty = offsets[1:] > offsets[:-1]
            totals = np.zeros(end - start, dtype=np.float64)
            totals[nonempty] = np.add.reduceat(values, offsets[:-1][nonempty], dtype=np.float64)
            rows = np.searchsorted(offsets, hits, side="right") - 1
            gene_counts = np.bincount(rows, weights=values[hits], minlength=end - start)
            positive = (gene_counts > 0) & (totals > 0)
            detected[start:end] = positive
            expression[start + np.flatnonzero(positive)] = np.log1p(
                gene_counts[positive] * 1_000_000.0 / totals[positive]
            )
        observed = np.bincount(group_ids, weights=detected[valid], minlength=len(group_sizes))
        means = np.bincount(group_ids, weights=expression[valid], minlength=len(group_sizes))
        groups = []
        for i in np.flatnonzero(group_sizes):
            hour, label = divmod(int(i), len(cell_labels))
            cells = int(group_sizes[i])
            groups.append({
                "timepoint": f"{hours[hour]:g}hpf", "hpf": float(hours[hour]),
                "cell_type": str(cell_labels[label]), "n_cells": cells,
                "n_detected": int(observed[i]), "fraction_detected": float(observed[i] / cells),
                "mean_cell_log1p_rna": float(means[i] / cells),
            })
    write_json(run_dir / "result.json", {
        "state": "completed", "analysis": "atlas_expression", "run_id": plan["run_id"],
        "dataset_id": "ZMAP reference", "asset_id": ASSET_ID, "source_asset": asset,
        "gene": gene, "n_cells": int(valid.sum()),
        "value_definition": "Mean per-cell log1p(raw UMI / full-cell raw UMI * 1e6), including zeros.",
        "detection_definition": "Cells with positive raw UMI / annotated cells in each recorded time.",
        "group_fields": ["time_id", "ZMAP_CellType"], "groups": groups,
    })


def status(run_dir, plan):
    if (run_dir / "result.json").is_file():
        return read_json(run_dir / "result.json")
    if (run_dir / "failure.json").is_file():
        return read_json(run_dir / "failure.json")
    if not (run_dir / "job.json").is_file():
        return dict(plan, state="submission_pending" if run_dir.exists() else "planned")
    job = read_json(run_dir / "job.json")
    outcome = subprocess.run(
        ["squeue", "-h", "-j", job["slurm_job_id"], "-o", "%T"], capture_output=True, text=True
    )
    state = outcome.stdout.strip().splitlines()
    if not state:
        history = subprocess.run(
            ["sacct", "-X", "-j", job["slurm_job_id"], "-n", "-o", "State"],
            capture_output=True, text=True,
        )
        state = history.stdout.strip().splitlines()
    label = state[0].split()[0].casefold().rstrip("+") if state else "submission_pending"
    if label in {"failed", "cancelled", "timeout", "out_of_memory", "node_fail"}:
        return dict(plan, state="blocked", **job, message=f"ZMAP 作业状态为 {label}。")
    return dict(plan, state="running" if label == "running" else "queued", **job)


def submit(run_dir, plan, code):
    RUNS.mkdir(parents=True, exist_ok=True)
    try:
        run_dir.mkdir()
    except FileExistsError:
        return status(run_dir, plan)
    write_json(run_dir / "plan.json", plan)
    script = run_dir / "worker.py"
    script.write_bytes(code)
    command = [
        "sbatch", "--parsable", "--job-name=zmap-rna-" + plan["run_id"].split("-")[1][:12],
        "--chdir=" + str(Path.cwd()), "--output=" + str(run_dir / "slurm.out"),
        "--error=" + str(run_dir / "slurm.err"), "--time=00:20:00",
        "--cpus-per-task=1", "--mem=2G",
        "--wrap=" + shlex.join([PYTHON, "-B", str(script), "--compute", str(run_dir)]),
    ]
    submitted = subprocess.run(command, capture_output=True, text=True)
    slurm_id = submitted.stdout.strip().split(";")[0]
    if submitted.returncode or not slurm_id.isdigit():
        # Keep the reserved run directory for reconciliation after an uncertain submission.
        return dict(plan, state="submission_pending", message=submitted.stderr.strip() or "提交状态需核对。")
    write_json(run_dir / "job.json", {"slurm_job_id": slurm_id})
    return status(run_dir, plan)


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--gene")
    mode.add_argument("--run-id")
    mode.add_argument("--compute", type=Path)
    parser.add_argument("--submit", action="store_true")
    args = parser.parse_args()
    if args.compute:
        try:
            compute(args.compute)
        except Exception as exc:
            plan = read_json(args.compute / "plan.json")
            write_json(args.compute / "failure.json", dict(plan, state="blocked", message=str(exc)))
            raise
        return
    try:
        if args.run_id:
            if not re.fullmatch(r"atlas-[a-f0-9]{24}", args.run_id):
                raise ValueError("ZMAP RNA 作业编号无效。")
            directory = RUNS / args.run_id
            reply = status(directory, read_json(directory / "plan.json"))
        else:
            code = globals().get("SCRIPT_SOURCE")
            if code is None:
                code = Path(__file__).read_bytes()
            plan = plan_for_gene(args.gene, code)
            directory = RUNS / plan["run_id"]
            reply = submit(directory, plan, code) if args.submit else status(directory, plan)
    except (ValueError, KeyError, StopIteration, FileNotFoundError) as exc:
        reply = {"state": "blocked", "message": str(exc) or "Registry 中缺少所需资产。"}
    print(json.dumps(reply, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
