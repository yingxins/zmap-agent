"""「去除批次效应」: Harmony, Scanorama or scVI on C4, with the parameters confirmed first.

The plan is an embedding plan (zmap_embedding) with a ``harmony`` part — the batch-correction settings, whose
``method`` is harmony (default), scanorama or scvi — so it runs as the same C4 job (the method, then neighbours +
UMAP on the corrected embedding) and its result is written, plotted and kept the same way. Nothing runs before the
user confirms the parameters and then the plan.

* Harmony (harmonypy) and Scanorama (scanpy.external.pp.scanorama_integrate) correct the PCA;
* scVI (scvi-tools) learns a latent space from the raw counts of the highly variable genes.

Parameters (all shown before anything runs; change them by writing them, e.g. 「theta 1」「批次用 condition」):

* batch column — the file's batch / sample column (as for the scIB evaluation);
* PCA — recomputed from the counts (normalise, log1p, 2,000 HVGs, scale, 50 PCs), or an existing X_pca;
* theta (diversity penalty, default 2), lambda (ridge penalty, default 1), sigma (soft-cluster width, default 0.1),
  max_iter (Harmony rounds, default 10);
* the UMAP drawn from the corrected components (knn 15, n_pcs 30, min_dist 0.5), or none.
"""

import re

from zmap_i18n import T
from zmap_metadata import normalized

WANTS = re.compile(
    r"(?:去除|去掉|移除|消除|去|校正|矫正|纠正|修正)\s*(?:一下|掉)?\s*(?:这个|数据的?|样本间的?)?\s*批次(?:效应)?|"
    r"批次(?:效应)?\s*(?:校正|矫正|去除|整合|消除)|去批次|整合(?:一下)?(?:这些|各个|不同的?)?\s*(?:样本|批次)|"
    r"(?<![a-z])(?:remove|correct(?:\s+for)?|regress\s+out|get\s+rid\s+of|fix|eliminate)\s+(?:the\s+)?(?:batch(?:es)?|"
    r"batch\s+effects?|sample\s+effects?)(?![a-z])|"
    r"(?<![a-z])batch(?:[\s-]+effects?)?[\s-]+(?:correction|correct|removal|remove|removing|integration)(?![a-z])|"
    r"(?<![a-z])integrate\s+(?:the\s+|my\s+)?(?:batches|samples)(?![a-z])|(?<![a-z_])(?:harmony|scanorama|scvi)(?![a-z_])",
    re.I)
EVALUATE = re.compile(r"评估|计算|算一下|有多强|多大|效果|好不好|怎么样|如何|有没有用|成功|有效|你觉得|lisi|kbet|scib|"
                      r"(?<![a-z])(?:successful|success|succeeded|worked|do\s+you\s+think|is\s+it|was\s+it)(?![a-z])|"
                      r"(?<![a-z])(?:evaluate|assess|measure|quantify|how\s+(?:strong|well|good)|score|did\s+.{0,30}"
                      r"(?:work|remove|help)|effective)(?![a-z])", re.I)

HARMONY = {   # name → default, range, kind, words (both languages)
    "theta": {"default": 2.0, "range": (0.0, 10.0), "kind": float, "words": r"theta|θ|多样性惩罚"},
    "lambda": {"default": 1.0, "range": (0.01, 10.0), "kind": float, "words": r"lambda|lamb|λ|岭惩罚|ridge"},
    "sigma": {"default": 0.1, "range": (0.01, 1.0), "kind": float, "words": r"sigma|σ|软聚类宽度"},
    "max_iter": {"default": 10, "range": (1, 100), "kind": int,
                 "words": r"max[_\s-]?iter(?:_harmony)?|iterations?|迭代(?:次数|轮数)?|轮数"},
}
SCANORAMA = {
    "knn": {"default": 20, "range": (5, 100), "kind": int, "words": r"(?:scanorama|对齐|alignment)[_\s-]*(?:knn|近邻数?)|mnn[_\s-]*knn"},
    "sigma": {"default": 15.0, "range": (1.0, 100.0), "kind": float, "words": r"sigma|σ|平滑宽度"},
    "alpha": {"default": 0.1, "range": (0.0, 1.0), "kind": float, "words": r"alpha|α|对齐阈值"},
    "batch_size": {"default": 5000, "range": (500, 100000), "kind": int, "words": r"batch[_\s-]?size|批大小"},
}
SCVI = {
    "n_latent": {"default": 30, "range": (2, 100), "kind": int, "words": r"n[_\s-]?latent|latent|潜变量(?:维度|维数)?|隐变量(?:维度|维数)?"},
    "n_layers": {"default": 2, "range": (1, 5), "kind": int, "words": r"n[_\s-]?layers|层数"},
    "n_hidden": {"default": 128, "range": (16, 1024), "kind": int, "words": r"n[_\s-]?hidden|hidden|隐藏层(?:宽度|大小|节点数)?"},
    "max_epochs": {"default": 0, "range": (0, 1000), "kind": int,     # 0 = scvi-tools' own: min(400, 20000/细胞数×400)
                   "words": r"max[_\s-]?epochs?|epochs?|训练轮数"},
}
METHODS = {   # name → label, the names its results are saved under, its parameters, where it runs
    "harmony": {"label": "Harmony", "key": "X_pca_harmony", "umap": "X_umap_harmony", "params": HARMONY,
                "words": r"harmony", "python": "zmap_tools_python", "basis": "pca"},
    "scanorama": {"label": "Scanorama", "key": "X_scanorama", "umap": "X_umap_scanorama", "params": SCANORAMA,
                  "words": r"scanorama", "python": "integrate_python", "basis": "pca"},
    "scvi": {"label": "scVI", "key": "X_scVI", "umap": "X_umap_scVI", "params": SCVI,
             "words": r"scvi(?:[\s-]?tools)?", "python": "integrate_python", "basis": "counts"},
}


def method_of(h):
    return (h or {}).get("method") or "harmony"


def label_of(h):
    return METHODS[method_of(h)]["label"]


def settings(method, batch_key, batches=None):
    return {"method": method, "batch_key": batch_key, "batches": batches,
            **{name: spec["default"] for name, spec in METHODS[method]["params"].items()}}


def describe(h, versions=True):
    """「Harmony：批次列 obs.batch，theta 2、lambda 1、sigma 0.1、max_iter 10（harmonypy 0.2.0）」."""
    method = method_of(h)
    shown = []
    for name, spec in METHODS[method]["params"].items():
        value = h.get(name, spec["default"])
        if method == "scvi" and name == "max_epochs" and not value:
            shown.append(T("max_epochs 自动"))
        else:
            shown.append(f"{name} {value:g}" if isinstance(value, float) else f"{name} {value}")
    text = T("{0}：批次列 obs.{1}，{2}", label_of(h), h.get("batch_key", "?"), "、".join(shown))
    version = h.get("harmonypy") or h.get("scanorama") or h.get("scvi")
    if versions and version:
        text += "（{0} {1}）".format({"harmony": "harmonypy", "scanorama": "scanorama", "scvi": "scvi-tools"}[method], version)
    return text


EXPLAIN = re.compile(
    r"区别|不同|差别|差异在哪|比较一下|对比|哪个好|哪种好|哪个更好|选哪个|怎么选|优缺点|是什么|什么意思|原理|解释|介绍|"
    r"differen|differ\b|compare|comparison|versus|\bvs\.?\b|which (?:one|method|is better)|pros and cons|"
    r"what(?:'s| is| are| does)|explain|how does|how do|tell me about")
METHOD_NAMES = re.compile(r"(?<![a-z_])(?:harmony|scanorama|scvi)(?![a-z_])|三种方法|这几种方法|这几个方法|these (?:three )?methods")


ALL_METHODS = re.compile(
    r"三种(?:方法)?都|三个(?:方法)?都|都试|都跑|全部(?:方法|三种)|所有(?:的)?方法|每种(?:方法)?都|一起试|"
    r"(?<![a-z])(?:all\s+(?:three|3|of\s+them|the\s+(?:three\s+)?methods|methods)|each\s+(?:of\s+the\s+)?methods?|"
    r"every\s+method|try\s+them\s+all|both|all\s+of\s+these)(?![a-z])", re.I)


def wants_all_methods(text):
    """「三种都试一下」"can I try all three methods?": Harmony, then Scanorama, then scVI on the same file."""
    return bool(ALL_METHODS.search(normalized(text)))


def chain_after(plan):
    """The methods still to run after this plan's, in the usual order."""
    current = method_of(plan["harmony"])
    return [m for m in METHODS if m != current]


def explains_methods(text):
    """「Harmony、Scanorama 和 scVI 有什么区别」: a question about the methods, not a request to run one."""
    lower = normalized(text)
    return bool(EXPLAIN.search(lower) and METHOD_NAMES.search(lower))


def methods_comparison():
    return "\n".join([
        T("三种去批次方法的区别："),
        T("· Harmony：在主成分（X_pca）上把细胞软聚类，再对每个聚类按批次做线性校正，反复迭代到各批次在每个聚类里混合。"
          "快（几万个细胞一两分钟），参数少（主要调 theta）；批次差异比较简单、各批次细胞组成相近时效果好。"),
        T("· Scanorama：在主成分上找不同批次之间互为近邻的细胞对，沿这些细胞对把批次逐个对齐（像拼接全景照片）。"
          "不要求每个批次都有全部细胞类型，批次之间细胞组成差别大时比较稳；速度和 Harmony 相近。"),
        T("· scVI：用原始计数训练一个变分自编码器（负二项分布），把批次当作协变量，得到不含批次影响的潜空间。"
          "能处理非线性、很大的批次差异（比如不同平台），细胞越多越占优势；但需要原始计数，在 CPU 上训练要几十分钟，结果带一点随机性。"),
        T("怎么选："),
        T("· 先用 Harmony 看效果；"),
        T("· 批次之间细胞类型组成不同，试 Scanorama；"),
        T("· 批次是不同平台或技术，或者 Harmony 加大 theta 后仍然混不开，用 scVI。"),
        T("三者都只校正嵌入，不改表达矩阵，差异表达仍用原始计数。几种结果可以存在同一个文件里，再说「评估批次效应」用 scIB 一起比较。"),
    ])


def stronger(h):
    """Parameter changes for a stronger correction next round: [(name, old, new, why)], most direct first."""
    method, value = method_of(h), lambda name: h.get(name, METHODS[method_of(h)]["params"][name]["default"])
    if method == "scanorama":
        return [("alpha", value("alpha"), round(max(value("alpha") / 2, 0.01), 3), T("阈值越低，越多的细胞对被当成跨批次同类而对齐")),
                ("knn", value("knn"), min(value("knn") * 2, 100), T("每个细胞看更多近邻，更容易找到另一批里的对应细胞"))]
    if method == "scvi":
        epochs = value("max_epochs")
        steps = [("max_epochs", epochs or T("自动"), 400 if not epochs or epochs < 400 else epochs * 2,
                  T("训练更充分，批次信息在潜空间里去得更干净"))]
        if value("n_latent") > 10:
            steps.append(("n_latent", value("n_latent"), max(value("n_latent") // 2, 10), T("维度少一些，模型更难保留批次这类次要变化")))
        return steps
    theta, lamb, iters = float(value("theta")), float(value("lambda")), int(value("max_iter"))
    steps = [("theta", theta, max(theta + 2, theta * 2), T("最直接：更强地要求每个簇里各批次都有"))]
    if iters < 20:
        steps.append(("max_iter", iters, 20, T("{0} 轮可能还没收敛", iters)))
    steps.append(("lambda", lamb, lamb / 2, T("岭惩罚越小，每个簇的校正幅度越大")))
    return steps


def weaker(h):
    """Parameter changes for a gentler correction (over-corrected): [(name, old, new)]."""
    method, value = method_of(h), lambda name: h.get(name, METHODS[method_of(h)]["params"][name]["default"])
    if method == "scanorama":
        return [("alpha", value("alpha"), min(value("alpha") * 2, 1.0)), ("knn", value("knn"), max(value("knn") // 2, 5))]
    if method == "scvi":
        return [("n_latent", value("n_latent"), min(value("n_latent") * 2, 100))]
    return [("theta", float(value("theta")), max(float(value("theta")) / 2, 0.5)), ("lambda", float(value("lambda")), float(value("lambda")) * 2)]


def change_text(steps):
    """「theta 2 → 4、lambda 1 → 0.5」."""
    shown = lambda v: f"{v:g}" if isinstance(v, (int, float)) else str(v)
    return "、".join(f"{name} {shown(old)} → {shown(new)}" for name, old, new, *_ in steps)


CONFIRM = re.compile(r"^(?:确认|开始|好|好的|可以|行|对|是|是的|没问题|就这样|跑吧|算吧|ok|okay|yes|y|go|run|start|confirm|sure)\b"
                     r"|^(?:用|按)(?:默认|这些)", re.I)
CANCEL = re.compile(r"^(?:取消|算了|不用|不要|不算了|cancel|stop|no|never\s*mind)", re.I)
NO_UMAP = re.compile(r"不(?:用|要)?(?:算|画)\s*umap|不要\s*umap|(?<![a-z])(?:no|skip|without)\s+(?:the\s+)?umap(?![a-z])", re.I)
WITH_UMAP = re.compile(r"(?:要|也|再)(?:算|画)\s*umap|(?<![a-z])(?:with|also|and)\s+(?:a\s+|the\s+)?umap(?![a-z])", re.I)
EXISTING_PCA = re.compile(r"(?:用|基于)(?:现有|已有|原来|文件里)的?\s*(x_pca[a-z0-9_]*|pca)|"
                          r"(?<![a-z])(?:use|from|on)\s+(?:the\s+)?(?:existing|current|stored)\s+(x_pca[a-z0-9_]*|pca)(?![a-z])", re.I)
NEW_PCA = re.compile(r"重新算\s*pca|重算\s*pca|(?<![a-z])(?:recompute|new)\s+(?:the\s+)?pca(?![a-z])", re.I)


class NotHarmony(Exception):
    pass


def wants_harmony(text):
    """「去除批次效应」「用 harmony 校正」 — but not 「评估批次效应」 (scIB, zmap_batch)."""
    lower = normalized(text)
    if not WANTS.search(lower):
        return False
    if EVALUATE.search(lower):           # 「用 scib 评估 X_pca_harmony 的批次效应」 is the scIB evaluation
        if re.search(r"效果|好不好|怎么样|如何|有没有用|成功|有效|你觉得|(?<![a-z])(?:how\s+(?:well|good)|did\s|effective|"
                     r"successful|success|succeeded|worked|do\s+you\s+think|is\s+it|was\s+it)", lower, re.I):
            return False                 # 「harmony 去批次的效果怎么样」 asks how well it worked
        return bool(re.search(r"去除|去掉|移除|消除|校正|矫正|(?:用|with|run|apply)\s*harmony|(?<![a-z])(?:remove|correct)(?![a-z])",
                              lower, re.I))
    return True


def harmony_plan(path, dataset, text):
    """An embedding plan (zmap_embedding.computation_plan's shape) with a ``harmony`` part, defaults filled in."""
    from zmap_batch import choose
    from zmap_embedding import PARAMS, obsm_keys

    spec = choose(path, text)
    if not spec.get("batch_key"):
        raise NotHarmony(T("这份文件里没有找到批次或样本列，没法去批次。请说「批次用 <列名>」指定。"))
    keys = obsm_keys(dataset)
    plan = {"targets": ["pca", "umap"], "pca_source": None, "existing": [],
            "params": {name: [spec_["default"]] for name, spec_ in PARAMS.items()}, "keys": sorted(keys),
            "harmony": settings("harmony", spec["batch_key"], spec.get("batches")),
            "matrix_kind": spec.get("matrix_kind"),
            "categories": sorted(spec.get("categories") or []), "conditions": spec.get("conditions") or [],
            "file_pca": [k for k in keys if k.casefold().startswith("x_pca") and "harmony" not in k.casefold()]}
    # Harmony starts from the file's own PCA when it has one (nothing new is saved for it); only a file without a
    # PCA gets one computed, saved as X_pca.
    uncorrected = next((k for k in plan["file_pca"] if k.casefold() == "x_pca"), None) or \
        next(iter(plan["file_pca"]), None)
    if uncorrected:
        plan["pca_source"], plan["targets"] = uncorrected, ["umap"]
    # Always the same two names: a rerun replaces the previous Harmony result in the new file (the original file
    # keeps it), so the file never collects X_pca_harmony_new, X_pca_harmony_new_2, ….
    plan["outputs"] = {"pca": None if "X_pca" in keys else "X_pca", "umap": "X_umap_harmony", "harmony": "X_pca_harmony"}
    # (the saved names carry the parameters: key_tag, used by zmap_embedding.build_grid)
    update(plan, text)
    return plan


def notes(path, plan):
    """What to keep in mind before correcting with this batch column: conditions it overlaps with entirely."""
    import h5py

    from zmap_batch import confounded_with
    from zmap_lexicon import lexicon_for

    batch_key = plan["harmony"]["batch_key"]
    with h5py.File(path, "r") as dataset:
        lexicon = lexicon_for(path, dataset)
        columns = lexicon.columns.get("obs", {})
        conditions = [c.name for c in lexicon.resolve_role("condition")
                      if c.name in columns and columns[c.name].kind == "category"]
        overlapping = confounded_with(dataset, lexicon.rows.get("obs", 0), batch_key, conditions)
    if batch_key in conditions:          # 「批次用 condition」: the treatment itself would be corrected away
        return [T("注意：obs.{0} 看起来是处理条件，不是批次。用它去批次会把处理带来的真实差异当成批次去掉；"
                  "通常应选样本或测序批次那一列。", batch_key)]
    return [T("注意：每个 {0} 只对应一个 {1}。去批次会把 {0} 之间的差异当成批次去掉，{1} 的真实差异也会一起被抹掉；"
              "之后要比较 {1} 的话，请用和它不重叠的批次列，或者在未校正的数据上比较。", batch_key, condition)
            for condition in overlapping]


def _numbers(text):
    return [float(v) for v in re.findall(r"(?<![a-z_\d.])\d+(?:\.\d+)?(?![\d.])", text)]


def key_tag(h, n_top_genes=2000):
    """The parameters in the saved names: Harmony 「_theta2_lambda1」 (+ 「_sigma0p05」「_iter20」), Scanorama
    「_knn20_sigma15_alpha0p1」 (+ 「_bs10000」), scVI 「_latent30_layers2」 (+ 「_hidden256」「_epochs200」「_hvg3000」);
    the optional ones only when not the default."""
    from zmap_embedding import _tag_value

    method = method_of(h)
    value = lambda name: _tag_value(METHODS[method]["params"][name]["kind"](h[name]))
    default = lambda name: METHODS[method]["params"][name]["kind"](h[name]) == METHODS[method]["params"][name]["default"]
    if method == "scanorama":
        tag = f"_knn{value('knn')}_sigma{value('sigma')}_alpha{value('alpha')}"
        return tag + ("" if default("batch_size") else f"_bs{value('batch_size')}")
    if method == "scvi":
        tag = f"_latent{value('n_latent')}_layers{value('n_layers')}"
        tag += "" if default("n_hidden") else f"_hidden{value('n_hidden')}"
        tag += "" if default("max_epochs") else f"_epochs{value('max_epochs')}"
        return tag + ("" if int(n_top_genes) == 2000 else f"_hvg{int(n_top_genes)}")
    tag = f"_theta{value('theta')}_lambda{value('lambda')}"
    tag += "" if default("sigma") else f"_sigma{value('sigma')}"
    return tag + ("" if default("max_iter") else f"_iter{value('max_iter')}")


def update(plan, text):
    """Read 「theta 1」「批次用 condition」「用现有的 X_pca」「不算 umap」「knn 30」 into the plan; the names changed."""
    from zmap_embedding import NotEmbedding, update_params

    lower = normalized(text)
    changed = []
    named = [m for m, spec in METHODS.items() if re.search(rf"(?<![a-z_])(?:{spec['words']})(?![a-z])", lower)]
    if len(named) == 1 and named[0] != method_of(plan["harmony"]):
        h = plan["harmony"]
        if named[0] == "scvi" and plan.get("matrix_kind") not in (None, "counts"):
            raise NotHarmony(T("scVI 需要原始计数（整数），这份文件只有{0}；可以用 Harmony 或 Scanorama。",
                               {"tpm": "TPM", "log": T("取过对数的值")}.get(plan.get("matrix_kind"), plan.get("matrix_kind"))))
        plan["harmony"] = settings(named[0], h["batch_key"], h.get("batches"))
        changed.append("method")
    params = METHODS[method_of(plan["harmony"])]["params"]
    found = []
    for name, h in params.items():
        for match in re.finditer(r"(?<![a-z0-9])(?:" + h["words"] + r")(?![a-z])", lower):
            found.append((match.start(), match.end(), name))
    found.sort()
    for i, (_, end, name) in enumerate(found):
        stop = found[i + 1][0] if i + 1 < len(found) else len(lower)
        # Only the values right after the name: 「max_iter 20 knn 30」 gives max_iter 20 (knn is read elsewhere).
        span = re.match(r"[\s:=：为是改成到→\-]*(?:[0-9.]+(?:\s*(?:,|，|、|和|and|or)?\s*[0-9.]+)*)?", lower[end:stop])
        values = _numbers(span.group(0) if span else "")
        if not values:
            continue
        low, high = params[name]["range"]
        if len(values) > 1:
            raise NotHarmony(T("{0} 每个参数一次只取一个值（{1} 收到 {2} 个）。", label_of(plan["harmony"]), name, len(values)))
        if not low <= values[0] <= high:
            raise NotHarmony(T("{0} 的取值要在 {1}–{2} 之间（收到 {3}）。", name, f"{low:g}", f"{high:g}", f"{values[0]:g}"))
        plan["harmony"][name] = params[name]["kind"](values[0])
        changed.append(name)
    for name in plan.get("categories") or []:
        if re.search(rf"(?:批次|batch(?:[\s_-]*key)?)\s*(?:列|用|是|为|=|:|：|\s)\s*{re.escape(name.casefold())}(?![a-z0-9_])",
                     lower):
            plan["harmony"]["batch_key"], plan["harmony"]["batches"] = name, None
            changed.append("batch_key")
    existing = EXISTING_PCA.search(lower)
    if existing:
        wanted = (existing.group(1) or existing.group(2) or "x_pca").casefold()
        source = next((k for k in plan["file_pca"] if k.casefold() == wanted), None) or \
            next((k for k in plan["file_pca"] if k.casefold() == "x_pca"), None)
        if source is None:
            raise NotHarmony(T("文件里没有现成的 PCA，只能从计数重新算。"))
        plan["pca_source"] = source
        plan["targets"] = [t for t in plan["targets"] if t != "pca"]
        changed.append("pca_source")
    elif NEW_PCA.search(lower) and plan["pca_source"]:
        plan["pca_source"] = None
        plan["targets"] = ["pca"] + [t for t in plan["targets"] if t != "pca"]
        changed.append("pca_source")
    if NO_UMAP.search(lower) and "umap" in plan["targets"]:
        plan["targets"].remove("umap")
        changed.append("umap")
    elif WITH_UMAP.search(lower) and "umap" not in plan["targets"]:
        plan["targets"].append("umap")
        changed.append("umap")
    try:
        changed += update_params(plan, lower)
    except NotEmbedding as exc:
        raise NotHarmony(str(exc)) from exc
    if any(len(v) > 1 for v in plan["params"].values()):
        raise NotHarmony(T("去批次一次只算一组参数；PCA/UMAP 的参数也请只写一个值。"))
    return changed


def question(plan):
    """The parameters about to be used, and how to change them."""
    from zmap_embedding import build_grid

    h = plan["harmony"]
    method = method_of(h)
    p = {name: values[0] for name, values in plan["params"].items()}
    others = "、".join(T("「用 {0}」", spec["label"]) for m, spec in METHODS.items() if m != method)
    lines = [T("用 {0} 去除批次效应，计算前请确认参数（也可以换方法：{1}）：", label_of(h), others),
             T("· 批次列：obs.{0}", h["batch_key"]) + (T("（{0} 个批次）", h["batches"]) if h.get("batches") else "")]
    if method == "scvi":
        lines.append(T("· 输入：原始计数里 {0:g} 个高变基因（seurat_v3，按批次挑选）；不用 PCA", p["n_top_genes"]))
    else:
        lines.append(T("· PCA：用文件里现有的 {0}", plan["pca_source"]) if plan["pca_source"] else
                     T("· PCA：从计数重新算（归一化、log1p、{0:g} 个高变基因、标准化、{1:g} 个主成分）", p["n_top_genes"], p["n_comps"])
                     + (T("，只给 {0} 用，不另存", label_of(h)) if not plan["outputs"]["pca"] else T("，存为 {0}", plan["outputs"]["pca"])))
    if method == "harmony":
        lines += [T("· theta（多样性惩罚，越大越强制各批次混合）：{0}", f"{h['theta']:g}"),
                  T("· lambda（岭惩罚，越小校正越强）：{0:g}", h["lambda"]),
                  T("· sigma（软聚类宽度）：{0:g}", h["sigma"]),
                  T("· max_iter（Harmony 迭代轮数）：{0}", h["max_iter"])]
    elif method == "scanorama":
        lines += [T("· 对齐近邻数 knn（找跨批次互为近邻的细胞对时看几个近邻，越大越容易对齐）：{0}", h["knn"]),
                  T("· sigma（校正向量的高斯平滑宽度，越大校正越平滑）：{0:g}", h["sigma"]),
                  T("· alpha（批次对齐的相似度阈值，越小越容易把两批对齐）：{0:g}", h["alpha"]),
                  T("· batch_size（每次处理的细胞数，只影响内存）：{0}", h["batch_size"])]
    else:
        lines += [T("· n_latent（潜空间维度）：{0}", h["n_latent"]),
                  T("· n_layers（编码器/解码器层数）：{0}", h["n_layers"]),
                  T("· n_hidden（每层节点数）：{0}", h["n_hidden"]),
                  T("· max_epochs（训练轮数）：{0}", h["max_epochs"] if h["max_epochs"] else T("自动（scvi-tools 默认：最多 400，细胞越多越少），带早停")),
                  T("· 在 C4 的 CPU 上训练，通常要几十分钟")]
    lines.append(T("· UMAP：用校正后的嵌入画（knn {0:g}、n_pcs {1:g}、min_dist {2:g}）", p["n_neighbors"], p["n_pcs"], p["min_dist"])
                 if "umap" in plan["targets"] else T("· UMAP：不算"))
    grid = build_grid(plan)
    keys = [k for k in (grid[0].get("pca_key"), grid[0].get("harmony_key"), grid[0].get("umap_key")) if k]
    replaced = [k for k in keys if k in plan["keys"]]
    added = [k for k in keys if k not in plan["keys"]]
    lines.append(T("结果另存为新文件：") + "；".join(
        ([T("新增 obsm {0}", "、".join(added))] if added else []) +
        ([T("{0} 换成这次的结果", "、".join(replaced))] if replaced else [])) + T("；原文件不变。"))
    if plan.get("chain"):
        lines.append(T("· 之后依次：{0}。每个算完都在上一个的结果文件上接着算、再确认一次参数，几种结果最后在同一个文件里，可以说「评估批次效应」一起比较。",
                       "、".join(METHODS[m]["label"] for m in plan["chain"])))
    lines += plan.get("notes") or []      # filled by zmap_harmony.notes for the current batch column
    example = {"harmony": "「theta 1」", "scanorama": "「alpha 0.2」", "scvi": "「n_latent 20」"}[method]
    lines.append(T("回复「确认」开始；要改就直接写，例如{0}「批次用 condition」「不算 umap」；回复「取消」放弃。", example))
    return "\n".join(lines)


def answer(plan, text):
    """("confirm" | "cancel" | "changed" | None, plan)."""
    lower = normalized(text).strip()
    if CANCEL.search(lower):
        return "cancel", plan
    changed = update(plan, lower)
    if changed:
        then = re.search(r"然后|并且|and then|then", lower)
        return ("confirm" if then and CONFIRM.search(lower[then.end():].strip()) else "changed"), plan
    if CONFIRM.search(lower):
        return "confirm", plan
    return None, plan


def harmony_runs(dataset):
    """Harmony runs recorded in the file (uns/zmap_embedding_history), newest last."""
    import json

    try:
        entries = [v.decode() if isinstance(v, bytes) else str(v) for v in dataset["uns"]["zmap_embedding_history"][...]]
    except KeyError:
        return []
    runs = []
    for entry in entries:
        try:
            record = json.loads(entry)
        except ValueError:
            continue
        for run in (record.get("params") or {}).get("grid") or []:
            if run.get("harmony"):
                runs.append({**run, "pca_source": (record.get("params") or {}).get("pca_source"),
                             "run_id": record.get("run_id"), "keys": record.get("keys") or []})
    return runs


def assessment(path, run):
    """(evidence lines, rule reading lines) for one Harmony run on this file."""
    from zmap_assess import assess, confounders, evidence_lines, verdict
    from zmap_batch import choose

    batch_key = run["harmony"]["batch_key"]
    before = run.get("pca_key") or run.get("pca_source") or "X_pca"
    label_key = None
    try:
        spec = choose(path, "")
        label_key = spec.get("label_key")
    except Exception:  # noqa: BLE001 — without a cell-type column only the mixing is measured
        pass
    result = assess(path, before, run["harmony_key"], batch_key, label_key)
    result["confounders"] = confounders(path, batch_key)
    return evidence_lines(result), verdict(result, run.get("harmony"))


def topic_for_file(path, turn):
    """The Harmony topic of a file corrected earlier (after a restart, or picked from the upload list)."""
    import h5py

    from zmap_topics import harmony as harmony_topic

    with h5py.File(path, "r") as dataset:
        runs = harmony_runs(dataset)
        keys = list(dataset["obsm"].keys()) if "obsm" in dataset else []
    runs = [run for run in runs if run.get("harmony_key") in keys]
    if not runs:
        return None
    run = runs[-1]
    topic = harmony_topic(run, path.name, run.get("keys") or [], turn)
    evidence, reading = assessment(path, run)
    topic.extra["evidence"] = evidence
    topic.reading = tuple(reading) + tuple(topic.reading)
    return topic

