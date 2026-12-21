"""ZMAP label transfer (and, with --projection, placement on the ZMAP UMAP) for an uploaded H5AD, run on C4
with zmap-tools: baseline2 classifiers, apply_encoder + zmap_projection with the package's own models.

The dialogue sends this file over ssh and runs it with the C4 base Python, in the agent's registry directory:

    --plan --sha256 S --size N --name F [--count-layer L] --tools-python P [--projection]   → run record (no side effects)
    --receive RUN_ID                     (H5AD bytes on stdin after the program) → stores runs/zmap_annotate/RUN_ID/input.h5ad
    --submit RUN_ID                      → sbatch the worker
    --run-id RUN_ID                      → status
    --fetch RUN_ID                       → status plus the predictions (gzip + base64)
    --compute RUN_DIR                    (inside the SLURM job, with the zmap-tools Python) → predictions.tsv.gz, result.json

With --analysis doublets the same steps run Scrublet (scanpy.pp.scrublet) and/or scDblFinder (R, run from a
clean R environment) per sample, and the predictions hold per-cell doublet scores and calls.
With --analysis embedding it runs the standard scanpy PCA (and neighbours + UMAP) and returns the coordinates.

Every reply is one JSON object on stdout; "state" is planned | queued | running | completed | blocked.
"""
import argparse
import base64
import gzip
from hashlib import sha256
import json
from pathlib import Path
import os
import re
import shlex
import subprocess
import sys
import tempfile

RUNS = Path.cwd() / "runs" / "zmap_annotate"
RUN_ID = re.compile(r"(?:annot|dbl|emb|bat|dif|pre)-[0-9a-f]{24}")
PREFIX = {"annotate": "annot-", "doublets": "dbl-", "embedding": "emb-", "batch": "bat-", "differential": "dif-", "preprocess": "pre-"}
DOUBLET_METHODS = ("scrublet", "scdblfinder")
R_SCRIPT = r"""
suppressPackageStartupMessages({library(Matrix); library(SingleCellExperiment); library(scDblFinder)})
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
counts <- as(readMM(file.path(dir, "counts.mtx")), "CsparseMatrix")
cells <- readLines(file.path(dir, "cells.txt"))
colnames(counts) <- cells
rownames(counts) <- readLines(file.path(dir, "genes.txt"))
sce <- SingleCellExperiment(list(counts = counts))
samples <- if (file.exists(file.path(dir, "samples.txt"))) readLines(file.path(dir, "samples.txt")) else NULL
set.seed(123)
sce <- scDblFinder(sce, samples = samples)
write.table(data.frame(cell = cells, score = sce$scDblFinder.score, class = as.character(sce$scDblFinder.class)),
            file.path(dir, "scdblfinder.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(as.character(packageVersion("scDblFinder")), file = file.path(dir, "scdblfinder.version"))
"""


def clean_r_env():
    """R without the user's ~/.Renviron and personal library (packages built for another R break loading)."""
    import os

    env = {k: v for k, v in os.environ.items() if not k.startswith(("R_LIBS", "R_ENVIRON", "R_PROFILE"))}
    env["R_LIBS_USER"] = "/nonexistent"
    return env
MODELS = (("celltype", "baseline2"), ("tissue", "baseline_tissue"))
COLUMNS = ("cell_id", "celltype", "celltype_prob", "celltype_thr", "tissue", "tissue_prob", "tissue_thr",
           "time", "time_prob", "stage", "stage_prob")


def write_json(path, data):
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        json.dump(data, stream, ensure_ascii=False, allow_nan=False)
    Path(stream.name).replace(path)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def file_sha256(path):
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def check_tools(python, analysis="annotate", rscript=""):
    """The job's tools must load; each answer is cached per interpreter."""
    # zmap/predict/__init__.py re-exports a *function* named baseline2, so `import zmap.predict.baseline2 as b`
    # binds that function; look the module up in sys.modules instead.
    probe = {"annotate": "import sys; from zmap.predict.baseline2 import predict_baseline2; "
                         "print(sys.modules['zmap.predict.baseline2'].__file__)",
             "doublets": "import scanpy as sc; assert hasattr(sc.pp, 'scrublet'); print(sc.__file__)",
             "embedding": "import scanpy as sc, umap; print(sc.__version__, umap.__version__)",
             "preprocess": "import scanpy as sc, importlib.metadata as m; print(m.version('scanpy'))",
             "harmony": "import scanpy as sc, umap, harmonypy, importlib.metadata as m; "
                        "print(sc.__version__, umap.__version__, m.version('harmonypy'))",
             "scanorama": "import scanpy as sc, umap, scanorama, importlib.metadata as m; "
                          "print(sc.__version__, umap.__version__, m.version('scanorama'))",
             # scvi-tools and torch are only looked up here (importing them on the login node is slow)
             "scvi": "import importlib.metadata as m, importlib.util as u; "
                     "assert all(u.find_spec(p) for p in ('scvi', 'torch', 'scanpy', 'umap', 'skmisc')); "
                     "assert tuple(map(int, m.version('scvi-tools').split('.')[:2])) >= (1, 2), 'scvi-tools too old'; "
                     "print(m.version('scvi-tools'), m.version('torch'), m.version('scanpy'))",
             # Checked without importing: scib-metrics pulls in JAX, whose jaxlib needs AVX, and the C4 login node
             # (where this check runs) has no AVX. The job itself runs on a compute node.
             # differential expression / abundance: looked up without importing (pertpy pulls in JAX: no AVX here)
             "pydeseq2": "import importlib.metadata as m, importlib.util as u; "
                         "assert all(u.find_spec(p) for p in ('pydeseq2', 'anndata', 'pandas')); print(m.version('pydeseq2'))",
             "edger": "import importlib.metadata as m, importlib.util as u; "
                      "assert all(u.find_spec(p) for p in ('anndata', 'pandas')); print(m.version('anndata'))",
             "milo": "import importlib.metadata as m, importlib.util as u; "
                     "assert all(u.find_spec(p) for p in ('pertpy', 'pydeseq2', 'scanpy', 'mudata')); print(m.version('pertpy'))",
             "sccoda": "import importlib.metadata as m, importlib.util as u; "
                       "assert all(u.find_spec(p) for p in ('pertpy', 'numpyro', 'jax', 'mudata')); print(m.version('pertpy'))",
             "batch": "import importlib.metadata as m, importlib.util as u; "
                      "assert all(u.find_spec(p) for p in ('scib_metrics', 'scanpy', 'jax')); "
                      "print(m.version('scib-metrics'), m.version('scanpy'), m.version('jaxlib'))"}[analysis]
    checks = [(python, [python, "-c", probe], None)]
    if rscript:
        package = "edgeR" if analysis == "edger" else "scDblFinder"
        checks.append((rscript, [rscript, "--vanilla", "-e", f"suppressPackageStartupMessages(library({package})); "
                                 f"cat(as.character(packageVersion('{package}')))"], clean_r_env()))
    RUNS.mkdir(parents=True, exist_ok=True)
    cache_path = RUNS / "tools_check.json"
    cache = read_json(cache_path) if cache_path.is_file() else {}
    for program, command, env in checks:
        path = Path(program)
        if not path.is_file() and (analysis in ("scanorama", "scvi") or (analysis in DIFFERENTIAL and program != rscript)):
            raise ValueError(integrate_install(program, missing=True))
        if not path.is_file():
            raise ValueError(f"C4 上找不到 {program}。请在 config.json 里改成正确路径。")
        key = f"{' '.join(command)}:{path.stat().st_mtime_ns}"
        if cache.get(key):
            continue
        probe = subprocess.run(command, capture_output=True, text=True, timeout=180, env=env)
        if probe.returncode and analysis == "harmony" and "harmonypy" in probe.stderr:
            raise ValueError(f"{program} 里还没有 harmonypy。在终端运行一次（几十秒）：\n"
                             f"ssh c4 '{program} -m pip install harmonypy'\n装好后再说一次「去除批次效应」。")
        if probe.returncode and analysis in ("scanorama", "scvi"):
            raise ValueError(integrate_install(program, missing=False))
        if probe.returncode and analysis in DIFFERENTIAL:
            raise ValueError(differential_install(program, analysis, r_side=program == rscript))
        if probe.returncode:
            raise ValueError(f"{program} 无法加载所需的包：" + (probe.stderr.strip().splitlines() or ["?"])[-1])
        cache[key] = probe.stdout.strip()[-200:] or "ok"
    write_json(cache_path, cache)


INSTALL_MARK = "[[integrate-env]]"      # the dialog turns this into a message in the user's language


DIFFERENTIAL = ("pydeseq2", "edger", "milo", "sccoda")


def differential_install(program, method, r_side):
    """What to add for differential expression / abundance: Python packages to the integrate environment, or
    edgeR to the R environment (the one scDblFinder uses)."""
    path = Path(program)
    env = path.parent.parent
    conda = env.parent.parent / "bin" / "conda"
    if r_side:
        command = f"{conda} install -y -n {env.name} -c conda-forge -c bioconda bioconductor-edger"
    else:
        command = f"{env / 'bin' / 'pip'} install pydeseq2 \"pertpy[jax]\" mudata"
    return INSTALL_MARK + json.dumps({"missing": False, "program": program, "command": f"ssh c4 '{command}'",
                                      "kind": "edger" if r_side else "differential"})


def integrate_install(program, missing):
    """The command that (re)makes the environment for Scanorama and scVI: Python 3.12 (newer scanpy and
    scvi-tools than 3.11 gets), CPU-only torch to keep it small."""
    python = Path(program)
    env = python.parent.parent                                  # …/envs/<name>
    conda = env.parent.parent / "bin" / "conda"
    pip = env / "bin" / "pip"
    command = (("" if missing else f"{conda} env remove -y -n {env.name} && ")
               + f"{conda} create -y -n {env.name} -c conda-forge python=3.12 && "
               f"{pip} install \"torch<2.10\" --index-url https://download.pytorch.org/whl/cpu && "
               f"{pip} install \"scvi-tools>=1.2\" \"scanpy>=1.12\" scanorama scikit-misc pydeseq2 \"pertpy[jax]\" mudata")
    return INSTALL_MARK + json.dumps({"missing": missing, "program": program, "command": f"ssh c4 '{command}'"})


def plan(args, code):
    if not re.fullmatch(r"[0-9a-f]{64}", args.sha256) or args.size <= 0:
        raise ValueError("文件校验信息无效。")
    doublets = args.analysis == "doublets"
    methods = [m for m in args.methods.split(",") if m] if doublets else []
    if doublets and (not methods or any(m not in DOUBLET_METHODS for m in methods)):
        raise ValueError("双细胞方法只能是 scrublet、scdblfinder 或两者。")
    rscript = args.rscript if "scdblfinder" in methods else ""
    correction = json.loads(args.embedding or "{}").get("harmony") if args.analysis == "embedding" else None
    difference = json.loads(args.differential or "{}") if args.analysis == "differential" else None
    if difference is not None:
        validate_differential(difference)
        rscript = args.rscript if difference["method"] == "edger" else ""
        check_tools(args.tools_python, difference["method"], rscript)
    else:
        check_tools(args.tools_python, (correction.get("method") or "harmony") if correction else args.analysis, rscript)
    identity = {"input_sha256": args.sha256, "count_layer": args.count_layer, "tools_python": args.tools_python,
                "code_sha256": sha256(code).hexdigest(), "projection": bool(args.projection)}
    if doublets:
        identity = dict(identity, projection=False, methods=methods, sample_key=args.sample_key, rscript=rscript)
    if args.analysis == "embedding":
        spec = json.loads(args.embedding or "{}")
        grid = spec.get("grid") or []
        if not grid or len(grid) > 12 or not all(e.get("pca_key") or e.get("umap_key") or e.get("harmony_key") for e in grid):
            raise ValueError("PCA/UMAP 参数组合无效（1–12 组）。")
        if spec.get("harmony"):
            h = spec["harmony"]
            method = h.get("method") or "harmony"
            valid = {
                "harmony": lambda: 0 <= float(h["theta"]) <= 10 and 0 < float(h["lambda"]) <= 10
                and 0 < float(h["sigma"]) <= 1 and 1 <= int(h["max_iter"]) <= 100,
                "scanorama": lambda: 5 <= int(h["knn"]) <= 100 and 1 <= float(h["sigma"]) <= 100
                and 0 <= float(h["alpha"]) <= 1 and 500 <= int(h["batch_size"]) <= 100000,
                "scvi": lambda: 2 <= int(h["n_latent"]) <= 100 and 1 <= int(h["n_layers"]) <= 5
                and 16 <= int(h["n_hidden"]) <= 1024 and 0 <= int(h["max_epochs"]) <= 1000
                and spec.get("matrix_kind") == "counts",
            }
            try:
                ok = method in valid and len(grid) == 1 and isinstance(h.get("batch_key"), str) and valid[method]()
            except (KeyError, TypeError, ValueError):
                ok = False
            if not ok:
                raise ValueError("去批次参数无效（scVI 还需要原始计数）。")
        identity = dict(identity, projection=False, embedding=spec)
    if args.analysis == "batch":
        spec = json.loads(args.batch or "{}")
        keys = spec.get("embeddings") or []
        metrics = spec.get("metrics") or []
        needs_labels = bool(set(metrics) & {"scib_batch", "bio"})
        if (not spec.get("batch_key") or (needs_labels and not spec.get("label_key")) or len(keys) > 8
                or not all(isinstance(k, str) for k in keys) or not metrics
                or not isinstance(spec.get("reference") or "", str)
                or not set(metrics) <= {"ilisi", "kbet", "scib_batch", "bio", "pcr", "aggregate"}):
            raise ValueError("批次效应评估的参数无效（需要批次列、所选指标，以及最多 8 个嵌入；生物信号和其余批次指标还需要细胞类型列）。")
        identity = dict(identity, projection=False, batch=spec)
    if difference is not None:
        identity = dict(identity, projection=False, differential=difference, rscript=rscript)
    if args.analysis == "preprocess":
        spec = json.loads(args.preprocess or "{}")
        validate_preprocess(spec)
        identity = dict(identity, projection=False, preprocess=spec)
    run_id = PREFIX[args.analysis] + sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:24]
    record = dict(identity, analysis="zmap_annotate" if args.analysis == "annotate" else args.analysis, run_id=run_id,
                  name=args.name, size=args.size, partition=args.partition)
    run_dir = RUNS / run_id
    if not (run_dir / "plan.json").is_file():
        return dict(record, state="planned", uploaded=(run_dir / "input.h5ad").is_file())
    return status(run_dir)


def receive(run_id, stream):
    run_dir = RUNS / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    partial = run_dir / "input.h5ad.part"
    digest, size = sha256(), 0
    with partial.open("wb") as target:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
            size += len(block)
            target.write(block)
    partial.replace(run_dir / "input.h5ad")
    return {"state": "received", "run_id": run_id, "sha256": digest.hexdigest(), "size": size}


def submit(run_id, record, code):
    run_dir = RUNS / run_id
    source = run_dir / "input.h5ad"
    if (run_dir / "job.json").is_file() or (run_dir / "result.json").is_file():
        return status(run_dir)
    if not source.is_file() or file_sha256(source) != record["input_sha256"]:
        return dict(record, state="planned", uploaded=False, message="C4 上的输入文件缺失或与本机不一致，需要重新上传。")
    write_json(run_dir / "plan.json", record)
    # scIB and scVI (trained on CPU) get more cores and time than the other jobs
    heavy = "batch" if record.get("analysis") in ("batch", "differential") else \
        "scvi" if ((record.get("embedding") or {}).get("harmony") or {}).get("method") == "scvi" else ""
    script = run_dir / "worker.py"
    script.write_bytes(code)
    command = ["sbatch", "--parsable", "--job-name=zmap-" + run_id.split("-")[0] + "-" + run_id.split("-")[1][:12],
               "--chdir=" + str(Path.cwd()), "--output=" + str(run_dir / "slurm.out"),
               "--error=" + str(run_dir / "slurm.err"),
               "--time=" + ("06:00:00" if heavy == "scvi" else "04:00:00" if heavy else "02:00:00"),
               "--cpus-per-task=" + ("8" if heavy else "4"),
               "--mem=" + ("64G" if record.get("projection") or record.get("analysis") == "batch" else "32G")]
    if record.get("partition"):
        command.append("--partition=" + record["partition"])
    if record.get("analysis") == "batch":
        command.append("--constraint=cpu_avx")      # JAX (scib-metrics) needs AVX; C4 tags those nodes cpu_avx
    command.append("--wrap=" + shlex.join([record["tools_python"], "-B", str(script), "--compute", str(run_dir)]))
    submitted = subprocess.run(command, capture_output=True, text=True)
    slurm_id = submitted.stdout.strip().split(";")[0]
    if submitted.returncode or not slurm_id.isdigit():
        return dict(record, state="blocked", message=submitted.stderr.strip() or "SLURM 没有接受作业。")
    write_json(run_dir / "job.json", {"slurm_job_id": slurm_id})
    return status(run_dir)


def status(run_dir):
    record = read_json(run_dir / "plan.json")
    if (run_dir / "result.json").is_file():
        return dict(record, **read_json(run_dir / "result.json"))
    if (run_dir / "failure.json").is_file():
        return dict(record, **read_json(run_dir / "failure.json"))
    if not (run_dir / "job.json").is_file():
        return dict(record, state="planned", uploaded=(run_dir / "input.h5ad").is_file())
    job = read_json(run_dir / "job.json")
    queue = subprocess.run(["squeue", "-h", "-j", job["slurm_job_id"], "-o", "%T"], capture_output=True, text=True)
    state = queue.stdout.strip().splitlines()
    if not state:
        history = subprocess.run(["sacct", "-X", "-j", job["slurm_job_id"], "-n", "-o", "State"],
                                 capture_output=True, text=True)
        state = history.stdout.strip().splitlines()
    label = state[0].split()[0].casefold().rstrip("+") if state else "pending"
    if label in {"failed", "cancelled", "timeout", "out_of_memory", "node_fail", "completed"}:
        tail = (run_dir / "slurm.err").read_text(errors="replace")[-800:] if (run_dir / "slurm.err").is_file() else ""
        return dict(record, **job, state="blocked", message=f"C4 作业状态为 {label}。{tail}")
    return dict(record, **job, state="running" if label == "running" else "queued")


def fetch(run_dir):
    reply = status(run_dir)
    if reply.get("state") == "completed":
        if (run_dir / "predictions.tsv.gz").is_file():
            reply["predictions_gzip_b64"] = base64.b64encode((run_dir / "predictions.tsv.gz").read_bytes()).decode("ascii")
        if (run_dir / "embedding.npz").is_file():
            reply["embedding_npz_b64"] = base64.b64encode((run_dir / "embedding.npz").read_bytes()).decode("ascii")
        if (run_dir / "differential.csv.gz").is_file():
            reply["differential_csv_gzip_b64"] = base64.b64encode((run_dir / "differential.csv.gz").read_bytes()).decode("ascii")
        if (run_dir / "preprocess.npz").is_file():
            reply["preprocess_npz_b64"] = base64.b64encode((run_dir / "preprocess.npz").read_bytes()).decode("ascii")
        if (run_dir / "background.npz").is_file():
            reply["background_npz_b64"] = base64.b64encode((run_dir / "background.npz").read_bytes()).decode("ascii")
    return reply


def compute_doublets(run_dir, record):
    """Inside the job: the chosen doublet detectors, per sample, on raw counts."""
    import anndata as ad
    import numpy as np

    adata = ad.read_h5ad(run_dir / "input.h5ad")
    adata.obs_names = adata.obs_names.astype(str)
    layer = record.get("count_layer") or ""
    counts = adata.layers[layer] if layer else adata.X
    adata = ad.AnnData(X=counts.copy(), obs=adata.obs[[record["sample_key"]]] if record.get("sample_key") else None,
                       var=adata.var[[]])
    adata.obs_names = adata.obs_names.astype(str)
    samples = adata.obs[record["sample_key"]].astype(str).to_numpy() if record.get("sample_key") else None
    columns, values, info = ["cell_id"], [list(adata.obs_names)], {}
    if "scrublet" in record["methods"]:
        import scanpy as sc

        try:
            work = adata.copy()
            sc.pp.scrublet(work, batch_key=record.get("sample_key") or None, random_state=0)
            columns += ["scrublet_score", "scrublet_call"]
            values += [[f"{v:.5f}" for v in work.obs["doublet_score"]], [str(bool(v)) for v in work.obs["predicted_doublet"]]]
            info["scrublet"] = {"version": sc.__version__}
        except Exception as exc:
            info["scrublet"] = {"error": f"{type(exc).__name__}: {exc}"[-800:]}
    if "scdblfinder" in record["methods"]:
        try:
            from scipy import io as spio, sparse

            work_dir = run_dir / "scdblfinder"
            work_dir.mkdir(exist_ok=True)
            matrix = sparse.csr_matrix(adata.X).T.tocoo()          # genes × cells, as R expects
            matrix.data = np.rint(matrix.data)
            spio.mmwrite(str(work_dir / "counts.mtx"), matrix, field="integer")
            (work_dir / "cells.txt").write_text("\n".join(adata.obs_names) + "\n")
            (work_dir / "genes.txt").write_text("\n".join(f"g{i}" for i in range(adata.n_vars)) + "\n")
            if samples is not None:
                (work_dir / "samples.txt").write_text("\n".join(samples) + "\n")
            (work_dir / "run.R").write_text(R_SCRIPT)
            done = subprocess.run([record["rscript"], "--vanilla", str(work_dir / "run.R"), str(work_dir)],
                                  capture_output=True, text=True, env=clean_r_env(), timeout=6000)
            if done.returncode:
                raise RuntimeError(done.stderr.strip()[-800:])
            table = [line.split("\t") for line in (work_dir / "scdblfinder.tsv").read_text().splitlines()[1:]]
            by_cell = {row[0]: row for row in table}
            columns += ["scdblfinder_score", "scdblfinder_class"]
            values += [[f"{float(by_cell[c][1]):.5f}" for c in adata.obs_names], [by_cell[c][2] for c in adata.obs_names]]
            info["scdblfinder"] = {"version": (work_dir / "scdblfinder.version").read_text().strip()}
        except Exception as exc:
            info["scdblfinder"] = {"error": f"{type(exc).__name__}: {exc}"[-800:]}
    if len(columns) == 1:
        raise RuntimeError("; ".join(f"{k}: {v.get('error')}" for k, v in info.items()))
    rows = ["\t".join(row) for row in zip(*values)]
    (run_dir / "predictions.tsv.gz").write_bytes(gzip.compress(("\t".join(columns) + "\n" + "\n".join(rows) + "\n").encode()))
    write_json(run_dir / "result.json", {"state": "completed", "n_cells": len(rows), "methods_run": info})


def sparse_compat():
    """scipy's sparse *arrays* (csr_array, which newer anndata hands out) have no .getnnz(); older scanpy still calls
    it (neighbours, gene filters). Give them one that counts stored entries, as the sparse matrices do."""
    import numpy as np
    import scipy.sparse as sp

    def getnnz(self, axis=None):
        if axis is None:
            return self.nnz
        other = self.tocsr() if axis in (1, -1) else self.tocsc()
        return np.diff(other.indptr)

    for kind in ("csr_array", "csc_array", "coo_array"):
        cls = getattr(sp, kind, None)
        if cls is not None and not hasattr(cls, "getnnz"):
            cls.getnnz = getnnz


def run_scanorama(basis, batches, h):
    """Scanorama on the PCA (scanpy.external.pp.scanorama_integrate, which wants each batch's cells together)."""
    import importlib.metadata

    import anndata as ad
    import numpy as np
    import scanpy as sc

    order = np.argsort(batches.to_numpy(), kind="stable")
    holder = ad.AnnData(X=np.zeros((len(order), 1), dtype=np.float32))
    holder.obs["batch"] = batches.to_numpy()[order]
    holder.obsm["X_basis"] = np.ascontiguousarray(basis[order], dtype=np.float32)
    sc.external.pp.scanorama_integrate(holder, key="batch", basis="X_basis", adjusted_basis="X_scanorama",
                                       knn=int(h["knn"]), sigma=float(h["sigma"]), alpha=float(h["alpha"]),
                                       batch_size=int(h["batch_size"]), verbose=0,
                                       # exact neighbours give the same result whatever the cell order; the
                                       # approximate search (annoy) is only used where exact would be too slow
                                       approx=len(order) > 50000)
    corrected = np.empty_like(holder.obsm["X_scanorama"], dtype=np.float32)
    corrected[order] = holder.obsm["X_scanorama"]
    return corrected, importlib.metadata.version("scanorama")


def run_scvi(adata, layer, batches, h, n_top_genes):
    """scVI on the raw counts of the highly variable genes (seurat_v3, per batch); CPU training with early stopping."""
    import importlib.metadata
    import os

    import anndata as ad
    import numpy as np
    import scanpy as sc
    import scvi
    import torch

    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    scvi.settings.seed = 0
    counts = adata.layers[layer] if layer else adata.X
    work = ad.AnnData(X=counts.copy(), obs={"batch": batches.to_numpy()}, var=adata.var[[]])
    work.obs_names = adata.obs_names
    sc.pp.filter_genes(work, min_cells=3)          # genes seen in almost no cell break the HVG fit and add nothing
    hvg = "all genes"
    if work.n_vars > n_top_genes:
        # seurat_v3 per batch is scVI's usual choice; its loess fit fails on small batches, so fall back step by step
        for how, kwargs in (("seurat_v3 by batch", {"flavor": "seurat_v3", "batch_key": "batch"}),
                            ("seurat_v3", {"flavor": "seurat_v3"})):
            try:
                sc.pp.highly_variable_genes(work, n_top_genes=n_top_genes, **kwargs)
                hvg = how
                break
            except ValueError:
                continue
        else:
            logged = work.copy()
            sc.pp.normalize_total(logged, target_sum=1e4)
            sc.pp.log1p(logged)
            sc.pp.highly_variable_genes(logged, n_top_genes=n_top_genes, flavor="seurat")
            work.var["highly_variable"] = logged.var["highly_variable"].to_numpy()
            hvg = "seurat on log-normalised counts"
        work = work[:, work.var["highly_variable"].to_numpy()].copy()
    scvi.model.SCVI.setup_anndata(work, batch_key="batch")
    model = scvi.model.SCVI(work, n_latent=int(h["n_latent"]), n_layers=int(h["n_layers"]),
                            n_hidden=int(h["n_hidden"]), gene_likelihood="nb")
    model.train(max_epochs=int(h["max_epochs"]) or None, accelerator="cpu", early_stopping=True)
    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    epochs = len(model.history.get("elbo_train", [])) if hasattr(model, "history") else None
    return latent, {"scvi": importlib.metadata.version("scvi-tools"), "epochs_trained": epochs, "n_genes_used": int(work.n_vars),
                    "hvg": hvg}


def compute_embedding(run_dir, record):
    """Inside the job: scanpy PCA → neighbours → UMAP for every parameter set of the grid.

    Arrays are named by the obsm key they become: obsm__<key>, plus varratio__<key> / variance__<key> for PCAs.
    PCAs are shared between grid entries with the same HVG count and number of components."""
    import anndata as ad
    import numpy as np
    import scanpy as sc

    spec = record["embedding"]
    adata = ad.read_h5ad(run_dir / "input.h5ad")
    layer = record.get("count_layer")
    kind = spec.get("matrix_kind", "counts")
    normalised, pcas, arrays, runs = None, {}, {}, []

    def pca_for(n_top, n_comps):
        nonlocal normalised
        if (n_top, n_comps) in pcas:
            return pcas[(n_top, n_comps)]
        if normalised is None:
            normalised = ad.AnnData(X=(adata.layers[layer] if layer else adata.X).copy(), obs=adata.obs[[]], var=adata.var[[]])
            if kind == "counts":
                sc.pp.normalize_total(normalised, target_sum=1e4)
                sc.pp.log1p(normalised)
            elif kind == "tpm":
                normalised.X = normalised.X / 100.0
                sc.pp.log1p(normalised)
        work = normalised.copy()
        n_top = min(int(n_top), work.n_vars)
        sc.pp.highly_variable_genes(work, n_top_genes=n_top, flavor="seurat")
        work = work[:, work.var["highly_variable"]].copy()
        sc.pp.scale(work, max_value=10)
        n_comps = min(int(n_comps), work.n_obs - 1, work.n_vars - 1)
        sc.pp.pca(work, n_comps=n_comps, random_state=0)
        pcas[(n_top, n_comps)] = (work.obsm["X_pca"].astype(np.float32), work.uns["pca"])
        return pcas[(n_top, n_comps)]

    harmony = spec.get("harmony")
    method = (harmony or {}).get("method") or "harmony"
    for entry in spec["grid"]:
        done = dict(entry)
        if harmony and method == "scvi":
            basis = None                           # scVI learns from the counts, not from a PCA
        elif spec.get("pca_source"):
            basis = np.asarray(adata.obsm[spec["pca_source"]], dtype=np.float32)
        else:
            basis, uns = pca_for(entry["n_top_genes"], entry["n_comps"])
            if entry.get("pca_key") and f"obsm__{entry['pca_key']}" not in arrays:
                arrays[f"obsm__{entry['pca_key']}"] = basis
                arrays[f"varratio__{entry['pca_key']}"] = np.asarray(uns["variance_ratio"], dtype=np.float32)
                arrays[f"variance__{entry['pca_key']}"] = np.asarray(uns["variance"], dtype=np.float32)
        if harmony and entry.get("harmony_key"):
            batches = adata.obs[harmony["batch_key"]].astype(str)
            if batches.nunique() < 2:
                raise ValueError(f"obs.{harmony['batch_key']} 只有一个批次，没有可校正的。")
        if harmony and entry.get("harmony_key") and method == "scanorama":
            corrected, version = run_scanorama(basis, batches, harmony)
            arrays[f"obsm__{entry['harmony_key']}"] = basis = corrected
            done["harmony"] = dict(harmony, scanorama=version)
        elif harmony and entry.get("harmony_key") and method == "scvi":
            corrected, info = run_scvi(adata, layer, batches, harmony, int(entry["n_top_genes"]))
            arrays[f"obsm__{entry['harmony_key']}"] = basis = corrected
            done["harmony"] = dict(harmony, **info)
        elif harmony and entry.get("harmony_key"):
            # Harmony on the PCA: the corrected components replace the PCA as the basis of the UMAP
            import importlib.metadata

            import harmonypy

            out = harmonypy.run_harmony(basis, batches.to_frame(), [harmony["batch_key"]], theta=float(harmony["theta"]),
                                        lamb=float(harmony["lambda"]), sigma=float(harmony["sigma"]),
                                        max_iter_harmony=int(harmony["max_iter"]), random_state=0, verbose=False)
            corrected = np.asarray(out.Z_corr, dtype=np.float32)
            if corrected.shape[0] != adata.n_obs:
                corrected = corrected.T
            arrays[f"obsm__{entry['harmony_key']}"] = corrected
            basis = corrected
            done["harmony"] = dict(harmony, harmonypy=importlib.metadata.version("harmonypy"),
                                   iterations=int(getattr(out, "max_iter_harmony", harmony["max_iter"])))
        if entry.get("umap_key"):
            holder = ad.AnnData(X=np.zeros((adata.n_obs, 1), dtype=np.float32))
            holder.obsm["X_basis"] = basis
            n_pcs = min(int(entry["n_pcs"]), basis.shape[1])
            sc.pp.neighbors(holder, n_neighbors=int(entry["n_neighbors"]), n_pcs=n_pcs, use_rep="X_basis", random_state=0)
            sc.tl.umap(holder, min_dist=float(entry["min_dist"]), random_state=0)
            arrays[f"obsm__{entry['umap_key']}"] = holder.obsm["X_umap"].astype(np.float32)
            done["n_pcs"] = n_pcs
        runs.append(done)
    steps = {"counts": "normalize_total(1e4) + log1p", "tpm": "log1p(TPM/100)", "log": "log values from the file"}[kind]
    params = {"steps": [] if spec.get("pca_source") else [steps], "grid": runs, "scanpy": sc.__version__,
              "pca_source": spec.get("pca_source"), "random_state": 0}
    np.savez_compressed(run_dir / "embedding.npz", cell_ids=np.asarray([str(v) for v in adata.obs_names], dtype=str), **arrays)
    write_json(run_dir / "result.json", {"state": "completed", "n_cells": int(adata.n_obs), "embedding_params": params})


def compute_batch(run_dir, record):
    """Inside the job: scIB metrics (scib-metrics Benchmarker) for each embedding, plus how much of each
    embedding's variance the batch labels explain (principal component regression).

    Only the file's own embeddings are scored; nothing is recomputed. The file's uncorrected PCA (spec["reference"],
    usually X_pca) is the pre-integration reference for PCR comparison; without one, PCR comparison is skipped.
    Cells without a batch or a label (missing, unassigned) are left out and counted."""
    import importlib.metadata

    import anndata as ad
    import numpy as np
    try:
        import scib_metrics
        from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation
        from scib_metrics.utils import principal_component_regression
    except RuntimeError as exc:
        if "AVX" not in str(exc):
            raise
        import socket

        raise RuntimeError(f"计算节点 {socket.gethostname()} 的 CPU 不支持 AVX，scib-metrics 依赖的 JAX 无法运行。"
                           "请在 config.json 里把 annotate_partition 设成有 AVX 节点的分区后重试。") from exc

    spec = record["batch"]
    chosen = set(spec.get("metrics") or ["ilisi", "kbet", "scib_batch", "bio", "pcr"])
    label_key = spec.get("label_key") or None
    adata = ad.read_h5ad(run_dir / "input.h5ad")
    n_input = int(adata.n_obs)
    batch = adata.obs[spec["batch_key"]].astype(str)
    missing = {"nan", "none", "", "unassigned", "unknown", "na"}
    keep = ~batch.str.casefold().isin(missing).values
    if label_key:
        keep &= ~adata.obs[label_key].astype(str).str.casefold().isin(missing).values
    sample, usable = None, int(keep.sum())
    if usable > int(spec.get("max_cells") or 100_000):
        rng = np.random.default_rng(0)
        picked = np.sort(rng.choice(np.flatnonzero(keep), int(spec["max_cells"]), replace=False))
        keep = np.zeros(n_input, dtype=bool)
        keep[picked] = True
        sample = int(keep.sum())
    adata = adata[keep].copy()
    if adata.obs[spec["batch_key"]].astype(str).nunique() < 2:
        raise ValueError("批次列在保留的细胞里只有一个取值，无法评估批次效应。")
    keys = [k for k in spec["embeddings"] if k in adata.obsm]
    if not keys:
        raise ValueError("文件里没有要评估的嵌入。")
    reference = spec.get("reference") if spec.get("reference") in adata.obsm else None
    for key in set(keys) | ({reference} - {None}):
        adata.obsm[key] = np.asarray(adata.obsm[key], dtype=np.float32)
    jobs = max(1, min(8, os.cpu_count() or 1, int(os.environ.get("SLURM_CPUS_PER_TASK") or 8)))
    batches = adata.obs[spec["batch_key"]].astype(str).values
    results, kinds = {key: {} for key in keys}, {}
    if label_key:
        # The official pipeline, with only the chosen metrics switched on.
        import dataclasses

        wanted = {"bras": "scib_batch" in chosen, "ilisi_knn": "ilisi" in chosen, "kbet_per_label": "kbet" in chosen,
                  "graph_connectivity": "scib_batch" in chosen,
                  "pcr_comparison": "scib_batch" in chosen and reference is not None}
        # Switch every field off that is not asked for: newer scib-metrics adds metrics (e.g. sbee, 0.6) that
        # older ones (0.5.10 on C4) do not know.
        batch_metrics = BatchCorrection(**{field.name: wanted.get(field.name, False)
                                           for field in dataclasses.fields(BatchCorrection)})
        bio_metrics = BioConservation() if "bio" in chosen else None
        if not any(vars(batch_metrics).values()):
            batch_metrics = None
        if batch_metrics is not None or bio_metrics is not None:
            bench = Benchmarker(adata, batch_key=spec["batch_key"], label_key=label_key, embedding_obsm_keys=keys,
                                pre_integrated_embedding_obsm_key=reference or keys[0], bio_conservation_metrics=bio_metrics,
                                batch_correction_metrics=batch_metrics, n_jobs=jobs, progress_bar=False)
            bench.benchmark()
            table = bench.get_results(min_max_scale=False)
            kinds = table.loc["Metric Type"].to_dict() if "Metric Type" in table.index else {}
            scores = table.drop(index="Metric Type", errors="ignore")
            for key, row in scores.iterrows():
                results[key] = {metric: (None if value != value else float(value)) for metric, value in row.items()}
    elif chosen & {"ilisi", "kbet"}:
        # No cell-type column: iLISI on 90 neighbours as in the Benchmarker, and kBET over all cells
        # (scib_metrics.kbet) instead of per cell type.
        from scib_metrics.nearest_neighbors import pynndescent

        for key in keys:
            neighbours = pynndescent(adata.obsm[key], n_neighbors=90, random_state=0, n_jobs=jobs)
            if "ilisi" in chosen:
                results[key]["iLISI"] = float(scib_metrics.ilisi_knn(neighbours.subset_neighbors(n=90), batches))
                kinds["iLISI"] = "Batch correction"
            if "kbet" in chosen:
                results[key]["KBET"] = float(scib_metrics.kbet(neighbours.subset_neighbors(n=50), batches)[0])
                kinds["KBET"] = "Batch correction"
    if "pcr" in chosen:
        for key in keys:
            try:
                results[key]["PCR batch variance"] = float(principal_component_regression(adata.obsm[key], batches, categorical=True))
            except ValueError as exc:
                results[key]["PCR batch variance"] = None
                results[key]["PCR error"] = str(exc)
    write_json(run_dir / "result.json", {
        "state": "completed", "n_cells": int(adata.n_obs), "n_input": n_input, "subsampled": sample,
        "left_out": n_input - usable,
        "metric_types": {k: str(v) for k, v in kinds.items()}, "scores": results, "embeddings": keys,
        "reference": reference,
        "n_batches": int(adata.obs[spec["batch_key"]].astype(str).nunique()),
        "n_labels": int(adata.obs[label_key].astype(str).nunique()) if label_key else 0, "metrics": sorted(chosen),
        "versions": {name: importlib.metadata.version(dist) for name, dist in
                     (("scib_metrics", "scib-metrics"), ("scanpy", "scanpy"), ("umap", "umap-learn"), ("jax", "jax"))}})


def validate_differential(spec):
    """The differential job's settings, checked before anything runs."""
    ok = (isinstance(spec, dict) and spec.get("method") in DIFFERENTIAL
          and all(isinstance(spec.get(k), str) and spec.get(k) for k in ("condition_key", "sample_key"))
          and isinstance(spec.get("groups"), list) and len(spec["groups"]) == 2
          and all(isinstance(g, str) and g for g in spec["groups"]) and spec["groups"][0] != spec["groups"][1]
          and isinstance(spec.get("celltype_key") or "", str))
    if ok and spec["method"] in ("pydeseq2", "edger"):
        ok = 1 <= int(spec.get("min_cells", 10)) <= 1000 and spec.get("matrix_kind") == "counts" \
            and 5 <= int(spec.get("top_n", 20)) <= 100 and isinstance(spec.get("heatmap", False), bool)
    only = spec.get("only") if isinstance(spec, dict) else None
    if ok and only is not None:
        ok = isinstance(only, dict) and len(only) <= 5 and all(
            isinstance(k, str) and isinstance(v, list) and v and all(isinstance(x, str) for x in v) for k, v in only.items())
    if ok and spec["method"] in ("milo", "sccoda"):
        ok = bool(spec.get("celltype_key"))
    if ok and spec["method"] == "milo":
        ok = isinstance(spec.get("embedding"), str) and 5 <= int(spec.get("k", 30)) <= 200 \
            and 0.01 <= float(spec.get("prop", 0.1)) <= 0.5
    if ok and spec["method"] == "sccoda":
        ok = 1000 <= int(spec.get("num_samples", 10000)) <= 100000 and 0 < float(spec.get("fdr", 0.2)) <= 0.5
    if not ok:
        raise ValueError("差异分析的参数无效。")


def _groups_of(adata, spec):
    """Cells of the two compared groups only, the condition as a two-level category (reference first)."""
    import pandas as pd

    cond, (reference, test) = spec["condition_key"], spec["groups"]
    keys = [cond, spec["sample_key"]] + ([spec["celltype_key"]] if spec.get("celltype_key") else [])
    keep = adata.obs[keys].notna().all(axis=1).to_numpy().copy()   # cells without a sample or label take no part
    text = lambda key: adata.obs[key].astype(object).astype(str)
    keep &= text(cond).isin([reference, test]).to_numpy()
    for column, values in (spec.get("only") or {}).items():             # 「神经嵴里 RA 和 WT」: only those cells
        keep &= text(column).isin(values).to_numpy()
    adata = adata[keep].copy()
    for key in keys:
        adata.obs[key] = adata.obs[key].astype(object).astype(str)
    adata.obs[cond] = pd.Categorical(adata.obs[cond], categories=[reference, test])
    return adata


def pseudobulk(adata, counts, spec):
    """{cell type: (counts DataFrame samples x genes, metadata DataFrame)} — summed raw counts per sample and cell
    type, kept where both groups have at least two samples with enough cells. Also which were skipped and why."""
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    cond, sample, ct = spec["condition_key"], spec["sample_key"], spec.get("celltype_key") or ""
    min_cells = int(spec.get("min_cells", 10))
    types = adata.obs[ct].to_numpy() if ct else np.full(adata.n_obs, "all cells", dtype=object)
    samples = adata.obs[sample].to_numpy()
    groups_of_sample = adata.obs.groupby(sample, observed=True)[cond].agg(lambda v: v.iloc[0]).astype(str)
    out, skipped = {}, {}
    genes = adata.var_names.astype(str)
    for name in sorted(set(types)):
        in_type = types == name
        rows, meta = [], []
        for s in sorted(set(samples[in_type])):
            cells = np.flatnonzero(in_type & (samples == s))
            if len(cells) < min_cells:
                continue
            block = counts[cells]
            rows.append(np.asarray(block.sum(axis=0)).ravel() if sp.issparse(block) else block.sum(axis=0))
            meta.append({"sample": s, "condition": groups_of_sample[s], "n_cells": int(len(cells))})
        meta = pd.DataFrame(meta)
        per_group = meta["condition"].value_counts() if len(meta) else pd.Series(dtype=int)
        if any(per_group.get(g, 0) < 2 for g in spec["groups"]):
            skipped[name] = {g: int(per_group.get(g, 0)) for g in spec["groups"]}
            continue
        frame = pd.DataFrame(np.vstack(rows).round().astype(np.int64), index=meta["sample"].to_numpy(), columns=genes)
        frame = frame.loc[:, frame.sum(axis=0) >= 10]                     # genes with almost no counts tell nothing
        meta.index = meta["sample"].to_numpy()
        out[name] = (frame, meta)
    return out, skipped


def run_pydeseq2(frame, meta, spec, cpus):
    """PyDESeq2 on one pseudobulk table: Wald test of test vs reference, BH-adjusted."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    reference, test = spec["groups"]
    meta = meta.assign(condition=meta["condition"].astype("category").cat.set_categories([reference, test]))
    dds = DeseqDataSet(counts=frame, metadata=meta[["condition"]], design="~condition", quiet=True, n_cpus=cpus)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", test, reference], quiet=True, n_cpus=cpus)
    stats.summary()
    table = stats.results_df.rename(columns={"log2FoldChange": "log2fc", "pvalue": "p", "padj": "fdr",
                                             "baseMean": "base_mean"})
    return table[["base_mean", "log2fc", "lfcSE", "stat", "p", "fdr"]]


EDGER_SCRIPT = r"""
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
counts <- read.csv(args[1], row.names = 1, check.names = FALSE)
meta <- read.csv(args[2], row.names = 1, check.names = FALSE)
group <- factor(meta$condition, levels = c(args[4], args[5]))
y <- DGEList(counts = t(as.matrix(counts)), group = group)
keep <- filterByExpr(y, group = group)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
design <- model.matrix(~group)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
res <- glmQLFTest(fit, coef = 2)
tab <- topTags(res, n = Inf, sort.by = "none")$table
write.csv(tab, args[3])
cat(as.character(packageVersion("edgeR")))
"""


def run_edger(frame, meta, spec, rscript, work):
    """edgeR quasi-likelihood F-test on one pseudobulk table (filterByExpr, TMM)."""
    import pandas as pd

    work.mkdir(parents=True, exist_ok=True)
    (work / "edger.R").write_text(EDGER_SCRIPT)
    frame.to_csv(work / "counts.csv")
    meta[["condition"]].to_csv(work / "meta.csv")
    done = subprocess.run([rscript, "--vanilla", str(work / "edger.R"), str(work / "counts.csv"), str(work / "meta.csv"),
                           str(work / "result.csv"), *spec["groups"]], capture_output=True, text=True, env=clean_r_env())
    if done.returncode:
        raise RuntimeError("edgeR: " + (done.stderr.strip().splitlines() or ["?"])[-1])
    table = pd.read_csv(work / "result.csv", index_col=0)
    table = table.rename(columns={"logFC": "log2fc", "PValue": "p", "FDR": "fdr", "logCPM": "log_cpm", "F": "stat"})
    return table[["log_cpm", "log2fc", "stat", "p", "fdr"]], done.stdout.strip()[-20:]


def _num(value):
    """A float for JSON, None for NaN / infinity / missing."""
    import math

    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def run_milo(adata, spec):
    """Milo (pertpy): neighbourhoods on the chosen embedding, counted per sample, tested test vs reference."""
    import numpy as np
    import pertpy as pt
    import scanpy as sc

    cond, sample, ct = spec["condition_key"], spec["sample_key"], spec["celltype_key"]
    basis = spec["embedding"]
    if basis not in adata.obsm:
        raise ValueError(f"文件里没有 obsm.{basis}，Milo 需要一个嵌入来建近邻图。")
    sc.pp.neighbors(adata, use_rep=basis, n_neighbors=int(spec.get("k", 30)))
    milo = pt.tl.Milo()
    mdata = milo.load(adata)
    milo.make_nhoods(mdata["rna"], prop=float(spec.get("prop", 0.1)))
    milo.count_nhoods(mdata, sample_col=sample)
    reference, test = spec["groups"]
    milo.da_nhoods(mdata, design=f"~{cond}", model_contrasts=f"{cond}{test}-{cond}{reference}", solver="pydeseq2")
    milo.annotate_nhoods(mdata, anno_col=ct)
    var = mdata["milo"].var
    umap = adata.obsm.get("X_umap")
    rows = []
    for _, row in var.iterrows():
        entry = {"cell_type": str(row.get("nhood_annotation")), "log2fc": _num(row.get("logFC", np.nan)),
                 "p": _num(row.get("PValue", np.nan)), "spatial_fdr": _num(row.get("SpatialFDR", np.nan)),
                 "purity": _num(row.get("nhood_annotation_frac", np.nan))}
        index = row.get("index_cell")
        if umap is not None and index is not None and str(index) in adata.obs_names:
            x, y = umap[adata.obs_names.get_loc(str(index))][:2]
            entry["x"], entry["y"] = float(x), float(y)
        rows.append(entry)
    import importlib.metadata

    return rows, importlib.metadata.version("pertpy")


def run_sccoda(adata, spec):
    """scCODA (pertpy): Bayesian composition model on cell counts per sample, test vs reference condition."""
    import importlib.metadata

    import pertpy as pt

    cond, sample, ct = spec["condition_key"], spec["sample_key"], spec["celltype_key"]
    reference, test = spec["groups"]
    model = pt.tl.Sccoda()
    data = model.load(adata, type="cell_level", generate_sample_level=True, cell_type_identifier=ct,
                      sample_identifier=sample, covariate_obs=[cond])
    data = model.prepare(data, modality_key="coda", formula=f"C({cond}, Treatment('{reference}'))",
                         reference_cell_type="automatic")
    model.run_nuts(data, modality_key="coda", num_samples=int(spec.get("num_samples", 10000)),
                   num_warmup=max(500, int(spec.get("num_samples", 10000)) // 10), rng=0)
    model.set_fdr(data, est_fdr=float(spec.get("fdr", 0.2)), modality_key="coda")
    effects = model.get_effect_df(data, modality_key="coda").reset_index()
    # the credible interval's columns are named after its kind and width (「ETI 89% lower」, 「HDI 3%」 in older versions)
    low = next((c for c in effects.columns if c.endswith("lower") or c.startswith("HDI 3")), None)
    high = next((c for c in effects.columns if c.endswith("upper") or c.startswith("HDI 97")), None)
    rows = []
    for _, row in effects.iterrows():
        rows.append({"cell_type": str(row.get("Cell Type")), "effect": _num(row.get("Final Parameter")),
                     "log2fc": _num(row.get("log2-fold change")), "inclusion": _num(row.get("Inclusion probability")),
                     "low": _num(row.get(low)) if low else None, "high": _num(row.get(high)) if high else None,
                     "expected": _num(row.get("Expected Sample"))})
    params = data["coda"].uns.get("scCODA_params", {})
    ref_name = params.get("reference_cell_type")
    ref_name = str(ref_name) if ref_name is not None else None
    return rows, ref_name, importlib.metadata.version("pertpy")


def compute_differential(run_dir, record):
    """Inside the job: pseudobulk DE (PyDESeq2 / edgeR) per cell type, or DA (Milo / scCODA)."""
    import gzip
    import os

    import anndata as ad
    import numpy as np

    spec = record["differential"]
    adata = ad.read_h5ad(run_dir / "input.h5ad")
    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names = adata.var_names.astype(str)
    adata = _groups_of(adata, spec)
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
    method = spec["method"]
    extra = {"state": "completed", "method": method, "n_cells": int(adata.n_obs)}
    if method in ("pydeseq2", "edger"):
        layer = record.get("count_layer") or ""
        counts = adata.layers[layer] if layer else adata.X
        tables, skipped = pseudobulk(adata, counts, spec)
        if not tables:
            raise ValueError("没有哪个细胞类型在两组里都有至少 2 个样本（每个样本至少 "
                             f"{spec.get('min_cells', 10)} 个细胞），做不了 pseudobulk。")
        summaries, frames = [], []
        for name, (frame, meta) in tables.items():
            try:
                if method == "pydeseq2":
                    table = run_pydeseq2(frame, meta, spec, cpus)
                else:
                    table, version = run_edger(frame, meta, spec, record["rscript"], run_dir / "edger" / str(len(frames)))
                    extra["edger"] = version
            except Exception as exc:                  # one cell type failing does not lose the others
                skipped[name] = f"{type(exc).__name__}: {exc}"[-200:]
                continue
            table = table.assign(cell_type=name).reset_index().rename(columns={"index": "gene"})
            table = table.rename(columns={table.columns[0]: "gene"}) if "gene" not in table else table
            frames.append(table)
            significant = table[table["fdr"] < 0.05]
            top = significant.sort_values("fdr").head(15)
            heatmap = None
            if spec.get("heatmap"):
                half = max(int(spec.get("top_n", 20)) // 2, 1)
                ranked = table.dropna(subset=["fdr"]).sort_values("fdr")
                chosen = list(ranked[ranked["log2fc"] > 0]["gene"].head(half)) + \
                    list(ranked[ranked["log2fc"] < 0]["gene"].head(half))
                if chosen:
                    cpm = frame.div(frame.sum(axis=1).clip(lower=1), axis=0) * 1e6
                    order = meta.sort_values("condition", key=lambda c: c.map({spec["groups"][0]: 0}).fillna(1)).index
                    block = np.log2(cpm.loc[order, chosen] + 1)
                    heatmap = {"genes": [str(g) for g in chosen], "samples": [str(x) for x in order],
                               "conditions": [str(meta.loc[x, "condition"]) for x in order],
                               "values": [[round(float(v), 4) for v in block[g]] for g in chosen]}
            summaries.append({"cell_type": name, "samples": meta["condition"].value_counts().to_dict(),
                              "n_cells": int(meta["n_cells"].sum()), "tested": int(len(table)),
                              "up": int((significant["log2fc"] > 0).sum()), "down": int((significant["log2fc"] < 0).sum()),
                              "top": [{"gene": r.gene, "log2fc": round(float(r.log2fc), 3), "fdr": float(r.fdr)}
                                      for r in top.itertuples()], "heatmap": heatmap})
        import pandas as pd

        if frames:
            combined = pd.concat(frames, ignore_index=True)
            (run_dir / "differential.csv.gz").write_bytes(gzip.compress(combined.to_csv(index=False).encode()))
        extra.update(summaries=summaries, skipped=skipped)
        if method == "pydeseq2":
            import importlib.metadata

            extra["pydeseq2"] = importlib.metadata.version("pydeseq2")
    elif method == "milo":
        rows, version = run_milo(adata, spec)
        extra.update(nhoods=rows, pertpy=version)
    else:
        rows, reference_type, version = run_sccoda(adata, spec)
        extra.update(effects=rows, reference_cell_type=reference_type, pertpy=version)
    write_json(run_dir / "result.json", extra)


def validate_preprocess(spec):
    """The preprocessing job's settings (zmap_preprocess.job_spec), checked before anything runs."""
    hvg, scale = spec.get("hvg") or {}, spec.get("scale") or {}
    try:
        ok = (isinstance(spec, dict) and 1e2 <= float(spec.get("target_sum", 1e6)) <= 1e8
              and isinstance(spec.get("log1p"), bool)
              and hvg.get("mode") in ("compute", "reuse", "skip")
              and (hvg.get("mode") != "compute" or (200 <= int(hvg.get("n_top_genes", 2000)) <= 20000
                                                    and hvg.get("flavor") in ("seurat", "cell_ranger", "seurat_v3")))
              and isinstance(hvg.get("batch_key") or "", str)
              and isinstance(scale.get("do"), bool)
              and (scale.get("max_value") is None or 0 < float(scale.get("max_value")) <= 100)
              and isinstance(scale.get("zero_center", True), bool)
              and not (scale.get("do") and hvg.get("mode") == "skip"))
    except (TypeError, ValueError):
        ok = False
    if not ok:
        raise ValueError("预处理的参数无效。")


def compute_preprocess(run_dir, record):
    """Inside the job: the ZMAP query preprocessing (each cell scaled to target_sum, natural log1p; zmap-tools
    preprocess_adata_query), then the highly variable genes and the scaling statistics of those genes.
    Only the numbers go back (per-cell totals, the HVG table, per-gene mean and sd): the local side rebuilds the
    normalised matrix from them, so the full matrix never has to cross the network twice."""
    import importlib.metadata

    import anndata as ad
    import numpy as np
    import scanpy as sc
    import scipy.sparse as sp

    spec = record["preprocess"]
    adata = ad.read_h5ad(run_dir / "input.h5ad")
    layer = record.get("count_layer") or ""
    counts = adata.layers[layer] if layer else adata.X
    counts = sp.csr_matrix(counts, dtype=np.float32) if not sp.issparse(counts) else counts.tocsr().astype(np.float32)
    values = counts.data
    if values.size and (values < 0).any():
        raise ValueError(f"{'layers/' + layer if layer else 'X'} 里有负数，不是原始计数。")
    non_integer = float(np.mean(np.abs(values - np.round(values)) > 1e-3)) if values.size else 0.0
    totals = np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()
    batch = (spec.get("hvg") or {}).get("batch_key") or ""
    obs = adata.obs[[batch]].astype(str) if batch else None
    work = ad.AnnData(X=counts.copy(), obs=obs, var=adata.var[[]])
    target = float(spec.get("target_sum", 1e6))
    scale_rows = np.divide(target, totals, out=np.ones_like(totals), where=totals > 0)   # empty cells stay zero
    work.X = sp.diags(scale_rows.astype(np.float32)) @ work.X
    if spec.get("log1p"):
        work.X = work.X.log1p()
    arrays = {"cell_ids": np.asarray(adata.obs_names, dtype=str), "gene_ids": np.asarray(adata.var_names, dtype=str),
              "totals": totals}
    hvg = spec.get("hvg") or {}
    info = {"state": "completed", "scanpy": importlib.metadata.version("scanpy"), "non_integer_fraction": non_integer,
            "zero_libraries": int((totals == 0).sum()), "median_total": float(np.median(totals)),
            "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars)}
    mask = None
    if hvg.get("mode") == "reuse":
        mask = adata.var["highly_variable"].to_numpy().astype(bool)
        info["hvg_flavor"] = "reused"
    elif hvg.get("mode") == "compute":
        flavor, n_top = hvg["flavor"], int(hvg.get("n_top_genes", 2000))
        kwargs = {"n_top_genes": n_top, "flavor": flavor}
        if batch:
            kwargs["batch_key"] = batch
        # seurat_v3 reads the counts (as Seurat v3 does), the others the log-normalised values
        source = ad.AnnData(X=counts.copy(), obs=obs, var=adata.var[[]]) if flavor == "seurat_v3" else work
        sc.pp.highly_variable_genes(source, **kwargs)
        table = source.var
        mask = table["highly_variable"].to_numpy().astype(bool)
        for column in ("means", "dispersions_norm", "variances_norm", "highly_variable_rank",
                       "highly_variable_nbatches"):
            if column in table:
                arrays[f"hvg__{column}"] = table[column].to_numpy(dtype=np.float64)
        info["hvg_flavor"] = flavor
    if mask is not None:
        arrays["hvg"] = mask
        info["n_hvg"] = int(mask.sum())
    scale = spec.get("scale") or {}
    if scale.get("do") and mask is not None and mask.any():
        part = work.X[:, np.flatnonzero(mask)]
        n = part.shape[0]
        mean = np.asarray(part.mean(axis=0), dtype=np.float64).ravel()
        square = np.asarray(part.multiply(part).mean(axis=0), dtype=np.float64).ravel()
        variance = np.maximum(square - mean ** 2, 0) * (n / max(n - 1, 1))     # scanpy: unbiased (ddof=1)
        std = np.sqrt(variance)
        std[std == 0] = 1.0
        arrays["scale_mean"], arrays["scale_std"] = mean, std
    np.savez_compressed(run_dir / "preprocess.npz", **arrays)
    write_json(run_dir / "result.json", info)


def compute(run_dir):
    """Inside the job: both baseline2 classifiers on the uploaded file, one TSV of per-cell predictions."""
    record = read_json(run_dir / "plan.json")
    sparse_compat()
    if record.get("analysis") == "batch":
        return compute_batch(run_dir, record)
    if record.get("analysis") == "doublets":
        return compute_doublets(run_dir, record)
    if record.get("analysis") == "embedding":
        return compute_embedding(run_dir, record)
    if record.get("analysis") == "differential":
        return compute_differential(run_dir, record)
    if record.get("analysis") == "preprocess":
        return compute_preprocess(run_dir, record)
    from zmap.predict.baseline2 import predict_baseline2

    layer = record.get("count_layer") or None
    outputs, coverage = {}, {}
    for key, model in MODELS:
        pred, hvg = predict_baseline2(run_dir / "input.h5ad", model=model, count_layer=layer, device="cpu")
        outputs[key] = pred
        present = hvg["is_present"].astype(bool) if "is_present" in hvg else None
        coverage[key] = {"hvg_present": int(present.sum()), "hvg_total": int(len(present))} if present is not None else {}
        coverage[key]["threshold"] = pred.attrs.get("zmap_baseline2", {}).get("threshold")
        coverage[key]["count_layer"] = pred.attrs.get("zmap_baseline2", {}).get("count_layer")
    cells, tissue = outputs["celltype"], outputs["tissue"].set_index("cell_id")
    rows = []
    for row in cells.itertuples(index=False):
        other = tissue.loc[row.cell_id] if row.cell_id in tissue.index else None
        rows.append([row.cell_id, row.pred_label, f"{row.pred_max_proba:.4f}", row.pred_label_thr,
                     other.pred_label if other is not None else "", f"{other.pred_max_proba:.4f}" if other is not None else "",
                     other.pred_label_thr if other is not None else "", row.pred_time, f"{row.pred_time_prob:.4f}",
                     row.pred_stage, f"{row.pred_stage_prob:.4f}"])
    columns = list(COLUMNS)
    extra = {"state": "completed", "n_cells": len(rows), "coverage": coverage}
    if record.get("projection"):
        try:
            xy, info = project(run_dir, layer, [row[0] for row in rows])
            columns += ["umap_x", "umap_y"]
            rows = [row + [f"{x:.5f}", f"{y:.5f}"] for row, (x, y) in zip(rows, xy)]
            extra["projection"] = info
        except Exception as exc:                      # labels are still useful without the map
            extra["projection"] = {"error": f"{type(exc).__name__}: {exc}"[-1200:]}
    clean = lambda value: str(value).replace("\t", " ").replace("\n", " ")
    text = "\t".join(columns) + "\n" + "".join("\t".join(clean(v) for v in row) + "\n" for row in rows)
    (run_dir / "predictions.tsv.gz").write_bytes(gzip.compress(text.encode("utf-8")))
    write_json(run_dir / "result.json", extra)


def project(run_dir, layer, cell_ids, background=60000):
    """zmap-tools encoder + the prefit ZMAP UMAP reducer → query coordinates, plus a reference background sample
    taken from the reducer's own embedding (so both are in exactly the same space)."""
    import anndata as ad
    import numpy as np
    from zmap.predict import encoder_pipeline as enc

    adata = ad.read_h5ad(run_dir / "input.h5ad")
    adata.obs_names = adata.obs_names.astype(str)
    enc.apply_encoder(adata, layer_key=layer or "X", device="cpu")
    enc.zmap_projection(adata, out_umap_key="X_umap_zmap")
    xy = np.asarray(adata.obsm["X_umap_zmap"], dtype=float)[:, :2]
    order = adata.obs_names.get_indexer(cell_ids)
    if (order < 0).any():
        raise ValueError("投影结果和预测的细胞编号对不上。")
    info = {k: v for k, v in adata.uns.get("zmap_projection", {}).items() if isinstance(v, (str, int, float))}
    info.update({f"encoder_{k}": v for k, v in adata.uns.get("zmap_encoder", {}).items() if isinstance(v, (str, int, float))})

    reducer_path, _ = enc._resolve_umap_reducer_path(None)
    reducer, _ = enc._load_umap_reducer_with_compat(reducer_path, mmap_mode="r")
    embedding = np.asarray(reducer.embedding_, dtype=np.float32)
    pick = np.sort(np.random.default_rng(0).choice(len(embedding), min(background, len(embedding)), replace=False))
    names, codes = np.asarray([], dtype=object), np.full(len(pick), -1, dtype=np.int16)
    try:                                              # labels only when the reference UMAP is the reducer's embedding
        ref_path, _ = enc._resolve_ref_h5ad_path()
        if ref_path is not None:
            import h5py

            with h5py.File(ref_path, "r") as ref:
                umap = ref["obsm/X_umap"]
                if umap.shape[0] == len(embedding) and np.allclose(umap[pick[:200], :2], embedding[pick[:200], :2], atol=1e-3):
                    labels = ref["obs/ZMAP_CellType"]
                    names = np.asarray([v.decode() if isinstance(v, bytes) else str(v) for v in labels["categories"][:]], dtype=object)
                    codes = np.asarray(labels["codes"][:], dtype=np.int16)[pick]
                    info["background_labels"] = "ZMAP_CellType"
    except Exception as exc:
        info["background_labels_error"] = f"{type(exc).__name__}: {exc}"[-300:]
    np.savez_compressed(run_dir / "background.npz", x=embedding[pick, 0], y=embedding[pick, 1], codes=codes,
                        names=np.asarray(names, dtype=str))
    info["background_cells"] = int(len(pick))
    info["reference_cells"] = int(len(embedding))
    return xy[order], info


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--receive")
    mode.add_argument("--submit")
    mode.add_argument("--run-id")
    mode.add_argument("--fetch")
    mode.add_argument("--compute", type=Path)
    parser.add_argument("--sha256", default="")
    parser.add_argument("--size", type=int, default=0)
    parser.add_argument("--name", default="")
    parser.add_argument("--count-layer", default="")
    parser.add_argument("--tools-python", default="")
    parser.add_argument("--partition", default="")
    parser.add_argument("--projection", action="store_true")
    parser.add_argument("--analysis", default="annotate",
                        choices=("annotate", "doublets", "embedding", "batch", "differential", "preprocess"))
    parser.add_argument("--preprocess", default="")
    parser.add_argument("--differential", default="")
    parser.add_argument("--batch", default="")
    parser.add_argument("--embedding", default="")
    parser.add_argument("--methods", default="")
    parser.add_argument("--sample-key", default="")
    parser.add_argument("--rscript", default="")
    args = parser.parse_args()
    code = globals().get("SCRIPT_SOURCE") or Path(__file__).read_bytes()
    if args.compute:
        try:
            compute(args.compute)
        except Exception as exc:
            import traceback

            frames = traceback.extract_tb(exc.__traceback__)[-3:]       # where it broke, for the bug report
            where = " ← ".join(f"{Path(f.filename).name}:{f.lineno} {f.name}" for f in reversed(frames))
            write_json(args.compute / "failure.json", {"state": "blocked", "message": f"{type(exc).__name__}: {exc}"[-1200:],
                                                       "where": where[-400:]})
            raise
        return
    try:
        run_id = args.receive or args.submit or args.run_id or args.fetch
        if run_id is not None and not RUN_ID.fullmatch(run_id):
            raise ValueError("ZMAP 注释作业编号无效。")
        if args.plan:
            reply = plan(args, code)
        elif args.receive:
            reply = receive(args.receive, globals().get("INPUT_STREAM") or sys.stdin.buffer)
        elif args.submit:
            record = plan(args, code) if not (RUNS / args.submit / "plan.json").is_file() else read_json(RUNS / args.submit / "plan.json")
            if record["run_id"] != args.submit:
                raise ValueError("作业编号与文件不一致。")
            reply = submit(args.submit, record, code)
        elif args.fetch:
            reply = fetch(RUNS / args.fetch)
        else:
            reply = status(RUNS / args.run_id)
    except (ValueError, KeyError, FileNotFoundError, subprocess.TimeoutExpired) as exc:
        reply = {"state": "blocked", "message": str(exc) or "C4 上缺少所需文件。"}
    print(json.dumps(reply, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
