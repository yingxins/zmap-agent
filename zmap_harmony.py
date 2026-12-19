"""「去除批次效应」: Harmony on C4, with the parameters confirmed first.

The plan is an embedding plan (zmap_embedding) with a ``harmony`` part, so it runs as the same C4 job (scanpy PCA,
then harmonypy, then neighbours + UMAP on the corrected components) and its result is written, plotted and kept
the same way. Nothing runs before the user confirms the parameters and then the plan.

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
    r"(?<![a-z])batch(?:[\s-]+effect)?[\s-]+(?:correction|removal|integration)(?![a-z])|"
    r"(?<![a-z])integrate\s+(?:the\s+|my\s+)?(?:batches|samples)(?![a-z])|(?<![a-z_])harmony(?![a-z_])",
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
        raise NotHarmony(T("这份文件里没有找到批次或样本列，没法做 Harmony。请说「批次用 <列名>」指定。"))
    keys = obsm_keys(dataset)
    plan = {"targets": ["pca", "umap"], "pca_source": None, "existing": [],
            "params": {name: [spec_["default"]] for name, spec_ in PARAMS.items()}, "keys": sorted(keys),
            "harmony": {"batch_key": spec["batch_key"], "batches": spec.get("batches"),
                        **{name: h["default"] for name, h in HARMONY.items()}},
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
        return [T("注意：obs.{0} 看起来是处理条件，不是批次。用它做 Harmony 会把处理带来的真实差异当成批次去掉；"
                  "通常应选样本或测序批次那一列。", batch_key)]
    return [T("注意：每个 {0} 只对应一个 {1}。Harmony 会把 {0} 之间的差异当成批次去掉，{1} 的真实差异也会一起被抹掉；"
              "之后要比较 {1} 的话，请用和它不重叠的批次列，或者在未校正的数据上比较。", batch_key, condition)
            for condition in overlapping]


def _numbers(text):
    return [float(v) for v in re.findall(r"(?<![a-z_\d.])\d+(?:\.\d+)?(?![\d.])", text)]


def key_tag(h):
    """「_theta2_lambda1」 (+ 「_sigma0p05」「_iter20」 when not the default) for the names Harmony saves under."""
    from zmap_embedding import _tag_value

    tag = f"_theta{_tag_value(float(h['theta']))}_lambda{_tag_value(float(h['lambda']))}"
    if float(h["sigma"]) != HARMONY["sigma"]["default"]:
        tag += f"_sigma{_tag_value(float(h['sigma']))}"
    if int(h["max_iter"]) != HARMONY["max_iter"]["default"]:
        tag += f"_iter{int(h['max_iter'])}"
    return tag


def update(plan, text):
    """Read 「theta 1」「批次用 condition」「用现有的 X_pca」「不算 umap」「knn 30」 into the plan; the names changed."""
    from zmap_embedding import NotEmbedding, update_params

    lower = normalized(text)
    changed = []
    found = []
    for name, h in HARMONY.items():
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
        low, high = HARMONY[name]["range"]
        if len(values) > 1:
            raise NotHarmony(T("Harmony 每个参数一次只取一个值（{0} 收到 {1} 个）。", name, len(values)))
        if not low <= values[0] <= high:
            raise NotHarmony(T("{0} 的取值要在 {1}–{2} 之间（收到 {3}）。", name, f"{low:g}", f"{high:g}", f"{values[0]:g}"))
        plan["harmony"][name] = HARMONY[name]["kind"](values[0])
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
        raise NotHarmony(T("Harmony 一次只算一组参数；PCA/UMAP 的参数也请只写一个值。"))
    return changed


def question(plan):
    """The parameters about to be used, and how to change them."""
    from zmap_embedding import build_grid

    h = plan["harmony"]
    p = {name: values[0] for name, values in plan["params"].items()}
    lines = [T("用 Harmony 去除批次效应，计算前请确认参数："),
             T("· 批次列：obs.{0}", h["batch_key"]) + (T("（{0} 个批次）", h["batches"]) if h.get("batches") else ""),
             (T("· PCA：用文件里现有的 {0}", plan["pca_source"]) if plan["pca_source"] else
              T("· PCA：从计数重新算（归一化、log1p、{0:g} 个高变基因、标准化、{1:g} 个主成分）", p["n_top_genes"], p["n_comps"])
              + (T("，只给 Harmony 用，不另存") if not plan["outputs"]["pca"] else T("，存为 {0}", plan["outputs"]["pca"]))),
             T("· theta（多样性惩罚，越大越强制各批次混合）：{0}", f"{h['theta']:g}"),
             T("· lambda（岭惩罚，越小校正越强）：{0:g}", h["lambda"]),
             T("· sigma（软聚类宽度）：{0:g}", h["sigma"]),
             T("· max_iter（Harmony 迭代轮数）：{0}", h["max_iter"]),
             (T("· UMAP：用校正后的主成分画（knn {0:g}、n_pcs {1:g}、min_dist {2:g}）", p["n_neighbors"], p["n_pcs"], p["min_dist"])
              if "umap" in plan["targets"] else T("· UMAP：不算"))]
    grid = build_grid(plan)
    keys = [k for k in (grid[0].get("pca_key"), grid[0].get("harmony_key"), grid[0].get("umap_key")) if k]
    replaced = [k for k in keys if k in plan["keys"]]
    added = [k for k in keys if k not in plan["keys"]]
    lines.append(T("结果另存为新文件：") + "；".join(
        ([T("新增 obsm {0}", "、".join(added))] if added else []) +
        ([T("{0} 换成这次的结果", "、".join(replaced))] if replaced else [])) + T("；原文件不变。"))
    lines += plan.get("notes") or []      # filled by zmap_harmony.notes for the current batch column
    lines.append(T("回复「确认」开始；要改就直接写，例如「theta 1」「批次用 condition」「重新算 PCA」「不算 umap」；回复「取消」放弃。"))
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
    return evidence_lines(result), verdict(result)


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

