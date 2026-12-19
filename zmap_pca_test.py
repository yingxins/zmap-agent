"""「PCA 置换检验」: how many principal components explain more variance than chance (computed on this computer).

Horn's parallel analysis. The cells' expression is normalised like scanpy (counts → per 10,000 → log1p), the highly
variable genes are kept and scaled (zero mean, unit variance, clipped at 10), and PCA gives each component's share of
the variance. Then every gene's values are shuffled across cells on its own — that keeps each gene's distribution and
destroys the correlations between genes, which is all PCA can find — and PCA is run again. Repeating this gives,
per component, the variance a structureless dataset of the same shape would show. A component counts when its
observed share is above the permutation mean (as asked) and, more strictly, above the 95th percentile.

Observed and permuted PCA are computed the same way here, so they are comparable; the file's own uns/pca (from
scanpy, possibly other settings) is not used for the test.
"""

import re
from base64 import b64encode

import numpy as np

from zmap_i18n import T
from zmap_metadata import normalized

CUE = re.compile(r"置换检验|随机置换|排列检验|打乱|parallel\s+analysis|permutation|permute|shuffl|"
                 r"(?:几个|多少个?|多少)\s*(?:pc|主成分).{0,12}(?:显著|有意义|重要|保留|够)|"
                 r"how\s+many\s+(?:pcs|principal\s+components).{0,30}(?:significant|keep|meaningful|use|retain)")
MAX_CELLS = 5000
DEFAULT_PERMUTATIONS = 20
DEFAULT_PCS = 100
HVG_COUNT = 2000


class NotTestable(Exception):
    pass


def wants_permutation_test(text):
    lower = normalized(text)
    # the test is about principal components: a shuffle of anything else (labels, cells) is not this tool
    return bool(CUE.search(lower)) and bool(re.search(r"(?<![a-z])pcs?(?![a-z])|pca|主成分|principal|parallel\s+analysis", lower))


def options_in(text):
    lower = normalized(text)
    perms = re.search(r"(\d{1,4})\s*(?:次|个?置换|轮|permutations?|times|rounds|shuffles?)", lower)
    pcs = re.search(r"(?:前|first|top)\s*(\d{1,3})\s*(?:个)?\s*(?:pcs?|主成分|components?)|(\d{1,3})\s*(?:个)?\s*(?:pcs|主成分)", lower)
    n_perm = int(perms.group(1)) if perms else DEFAULT_PERMUTATIONS
    n_pcs = int((pcs.group(1) or pcs.group(2))) if pcs else DEFAULT_PCS
    return max(5, min(n_perm, 200)), max(2, min(n_pcs, 100))


def randomized_pca(matrix, k, rng, power=4, oversample=10):
    """Variances of the top k components of a centred matrix (Halko et al.), without forming covariance."""
    n, m = matrix.shape
    k = min(k, n - 1, m)
    probe = rng.standard_normal((m, k + oversample)).astype(matrix.dtype)
    sketch = matrix @ probe
    for _ in range(power):
        sketch, _ = np.linalg.qr(sketch)
        sketch, _ = np.linalg.qr(matrix.T @ sketch)
        sketch = matrix @ sketch
    basis, _ = np.linalg.qr(sketch)
    singular = np.linalg.svd(basis.T @ matrix, compute_uv=False)[:k]
    return singular ** 2 / (n - 1)


def _hvg(lexicon, dataset, log_values, n_genes):
    """Indices of the genes to use: the file's highly_variable flag when it has a sensible one, else top dispersion."""
    from zmap_h5ad import child, frame_values
    from zmap_metadata import HVG_FIELDS, boolean_flag

    var = child(dataset, "var")
    for field in HVG_FIELDS:
        if lexicon.column("var", field) is not None:
            flags = np.asarray([boolean_flag(v) is True for v in frame_values(var, field, slice(0, n_genes))])
            if 200 <= flags.sum() <= 6000:
                return np.flatnonzero(flags), T("var.{0}（{1:,} 个基因）", field, int(flags.sum()))
    mean, variance = log_values
    dispersion = np.divide(variance, mean, out=np.zeros_like(variance), where=mean > 0)
    dispersion[mean < 0.0125] = -np.inf
    chosen = np.sort(np.argsort(-dispersion)[:HVG_COUNT])
    chosen = chosen[np.isfinite(dispersion[chosen])]
    return chosen, T("按离散度选出的前 {0:,} 个基因", len(chosen))


def prepare(dataset, lexicon, rng):
    """(scaled cells × genes matrix, notes) — normalised, highly variable genes, scaled like scanpy."""
    from zmap_analysis import NotAnalysis, choose_matrix, normalise, read_rows, unit_text

    n_cells, n_genes = lexicon.rows["obs"], lexicon.rows["var"]
    try:
        kind, path, node = choose_matrix(dataset, n_cells, n_genes)
    except NotAnalysis as exc:
        raise NotTestable(str(exc)) from exc
    rows = np.arange(n_cells)
    if n_cells > MAX_CELLS:
        rows = np.sort(rng.choice(n_cells, MAX_CELLS, replace=False))
    try:
        indptr, indices, data = read_rows(node, rows, n_genes)
    except NotAnalysis as exc:
        raise NotTestable(str(exc)) from exc
    data = normalise(kind, indptr, data)
    n = len(rows)
    total = np.bincount(indices, weights=data, minlength=n_genes)
    squares = np.bincount(indices, weights=data ** 2, minlength=n_genes)
    mean = total / n
    variance = squares / n - mean ** 2
    genes, hvg_note = _hvg(lexicon, dataset, (mean, variance), n_genes)
    if len(genes) < 10:
        raise NotTestable(T("可用的高变基因太少（{0} 个），无法做 PCA。", len(genes)))
    position = np.full(n_genes, -1)
    position[genes] = np.arange(len(genes))
    dense = np.zeros((n, len(genes)), dtype=np.float32)
    cells = np.repeat(np.arange(n), np.diff(indptr))
    keep = position[indices] >= 0
    dense[cells[keep], position[indices[keep]]] = data[keep]
    dense -= dense.mean(axis=0)
    std = dense.std(axis=0, ddof=1)
    std[std == 0] = 1
    dense /= std
    np.clip(dense, -10, 10, out=dense)
    dense -= dense.mean(axis=0)
    notes = {"cells": n, "of_cells": n_cells, "genes": len(genes), "hvg": hvg_note, "matrix": path,
             "unit": unit_text(kind)}
    return dense, notes


def permutation_test(dataset, file, lexicon, n_perm=DEFAULT_PERMUTATIONS, n_pcs=DEFAULT_PCS, seed=0):
    rng = np.random.default_rng(seed)
    matrix, notes = prepare(dataset, lexicon, rng)
    total = float((matrix ** 2).sum() / (matrix.shape[0] - 1))
    observed = randomized_pca(matrix, n_pcs, rng) / total
    k = len(observed)
    permuted = np.zeros((n_perm, k))
    for i in range(n_perm):
        shuffled = rng.permuted(matrix, axis=0)
        permuted[i] = randomized_pca(shuffled, k, rng) / total
    mean = permuted.mean(axis=0)
    upper = np.quantile(permuted, 0.95, axis=0)
    above_mean = observed > mean
    leading = int(np.argmin(above_mean)) if not above_mean.all() else k       # PC1…PCn all above, then the first below
    leading95 = int(np.argmin(observed > upper)) if not (observed > upper).all() else k
    return {"observed": observed, "mean": mean, "upper": upper, "leading": leading, "leading95": leading95,
            "above_total": int(above_mean.sum()), "n_perm": n_perm, "k": k, **notes}


def _encode(values):
    return b64encode(np.ascontiguousarray(values, dtype=np.float32).tobytes()).decode("ascii")


def reply(dataset, file, lexicon, text):
    n_perm, n_pcs = options_in(text)
    result = permutation_test(dataset, file, lexicon, n_perm, n_pcs)
    k, leading, leading95 = result["k"], result["leading"], result["leading95"]
    cells = T("{0:,} 个细胞", result["cells"]) + (T("（从 {0:,} 个中随机抽样）", result["of_cells"]) if result["cells"] < result["of_cells"] else "")
    reading = T("在 {0}、{1} 上重算 PCA（{2}，标准化后裁剪到 ±10），再把每个基因在细胞间独立打乱 {3} 次重算，比较每个 PC 解释的方差比例。",
                cells, result["hvg"], result["unit"], result["n_perm"])
    lines = [T("解读：{0}", reading)]
    if leading == 0:
        lines.append(T("PC1 解释的方差就没有超过置换的平均值，数据里看不出明显超过随机的主成分结构。"))
    else:
        lines.append(T("前 {0} 个 PC 解释的方差都高于置换的平均值（PC1–PC{0}）；其中前 {1} 个还高于置换的 95% 分位数，更稳妥。",
                       leading, leading95))
        if leading == k:
            lines.append(T("检验的 {0} 个 PC 全都高于平均值，可以说「用前 {1} 个 PC 做置换检验」看看在哪里交叉。", k, min(k * 2, 100)))
        if result["above_total"] > leading:
            lines.append(T("另有 {0} 个靠后的 PC 零星高于平均值，通常不计入。", result["above_total"] - leading))
    top = "、".join(f"PC{i + 1} {result['observed'][i]:.1%}" for i in range(min(5, k)))
    lines.append(T("观测到的方差比例：{0}；前 {1} 个 PC 合计 {2:.1%}。", top, max(leading, 1),
                   float(result["observed"][:max(leading, 1)].sum())))
    lines.append(T("建议 UMAP / 聚类用的 PC 数可以参考 {0}–{1}。", max(leading95, 1), max(leading, 1)) if leading else "")
    lines.append(T("来源 {0} · {1} · 本机计算（随机种子 0）", file["name"], result["matrix"]))
    chart = {"kind": "pca_permutation", "title": T("{0}：PCA 置换检验", file["name"]), "source": file["name"],
             "scope": cells, "reading": reading, "observed": _encode(result["observed"]), "mean": _encode(result["mean"]),
             "upper": _encode(result["upper"]), "leading": leading, "leading95": leading95, "n_perm": result["n_perm"]}
    return {"message": "\n".join(line for line in lines if line), "chart": chart,
            "routing": {"method": "query", "op": "pca_permutation",
                        "query": {"permutations": result["n_perm"], "pcs": k, "leading": leading, "leading95": leading95}},
            "dataset_context": {**file, "table": "obs"}}


def try_permutation_test(root, question, context):
    import h5py

    from zmap_lexicon import lexicon_for
    from zmap_metadata import MetadataInput, current_upload

    if not wants_permutation_test(question):
        return None
    context = context if isinstance(context, dict) else {}
    if not context.get("upload_id"):
        return None
    try:
        path, file = current_upload(root, normalized(question), context)
    except (MetadataInput, OSError):
        return None
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        try:
            return reply(dataset, file, lexicon, question)
        except NotTestable as exc:
            return {"message": str(exc), "routing": {"method": "query", "op": "pca_permutation_declined"},
                    "dataset_context": file}
