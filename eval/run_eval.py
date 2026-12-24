#!/usr/bin/env python3
"""ZMAP 对话评测：把 eval/cases.jsonl 里的问题逐条送进真实的本地服务，检查走了哪条路、参数和回答。

用法（在 zmap_dialog 文件夹里）：
    python3 eval/run_eval.py                 # 离线：不启动本机模型，几秒跑完，检查确定性路由
    python3 eval/run_eval.py --live          # 在线：使用本机 Qwen 模型，检查向量匹配和受约束解析的真实回答
    python3 eval/run_eval.py --only 'haley-*' --verbose
    python3 eval/run_eval.py --baseline eval/results/<上次>.jsonl   # 和上次结果对比，列出变好/变坏的用例

C4、ZMAP 网站和 P32 不会真的被调用：评测只记录 agent 想调用哪个工具、带了什么参数。
"""

import argparse
from contextlib import ExitStack
import fnmatch
from http.client import HTTPConnection
import json
import os
from pathlib import Path
import secrets
import shutil
import statistics
import sys
import tempfile
import threading
import time
from unittest.mock import patch

EVAL = Path(__file__).resolve().parent
HERE = EVAL.parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("ZMAP_DIALOG_LOG", "0")  # 评测请求不写进真实使用日志

import zmap_dialog  # noqa: E402
import zmap_parser  # noqa: E402
import zmap_vector  # noqa: E402
from zmap_dialog import C4Error  # noqa: E402

MODEL_ROUTES = ("vector.", "react")
STUB = "[eval stub: not actually called]"


class Recorder:
    def __init__(self, live):
        self.live = live
        self.events = []
        self.local = threading.local()

    def add(self, kind, **detail):
        self.events.append({"kind": kind, **detail})


def scope_from_argv(argv):
    argv = list(argv)
    scope = {}
    for flag, key in (("--gene", "gene"), ("--cell-type", "cell_type"), ("--input", "input")):
        if flag in argv and argv.index(flag) + 1 < len(argv):
            scope[key] = argv[argv.index(flag) + 1]
    stages = [argv[i + 1] for i, value in enumerate(argv) if value == "--stage" and i + 1 < len(argv)]
    if stages:
        scope["stages"] = stages
    return scope


def install_stubs(stack, recorder):
    """Replace outward calls with recorders. Everything in between runs for real."""
    real_answer_metadata = zmap_dialog.answer_metadata

    def answer_metadata(root, request, context):
        reply = real_answer_metadata(root, request, context)
        recorder.add("metadata", mode=request[0])
        return reply

    def call_c4(args):
        workflow = args[0]
        recorder.add("c4", workflow=workflow, args=scope_from_argv(args), dry_run="--dry-run" in args)
        raise C4Error(f"{STUB} C4 {workflow}")

    def call_atlas(args):
        recorder.add("atlas", args=scope_from_argv(args))
        raise C4Error(f"{STUB} C4 atlas")

    def call_annotate(args, upload=None, timeout=60):
        layer = args[args.index("--count-layer") + 1] if "--count-layer" in args else None
        workflow = "project" if "--projection" in args else ("differential" if "differential" in args else
                                                             "preprocess" if "preprocess" in args else
                                                             "doublets" if "doublets" in args else
                                                             "embedding" if "embedding" in args else
                                                             "batch" if "batch" in args else "annotate")
        extra = {"methods": args[args.index("--methods") + 1]} if "--methods" in args else {}
        if "--batch" in args:
            extra = json.loads(args[args.index("--batch") + 1])
        if "--differential" in args:
            extra = {"method": json.loads(args[args.index("--differential") + 1]).get("method")}
        recorder.add("c4", workflow=workflow, args={"step": args[0].lstrip("-"), "count_layer": layer, **extra})
        raise C4Error(f"{STUB} C4 annotate")

    def query_p32(args, mode):
        recorder.add(mode, args=scope_from_argv(args))
        raise C4Error(f"{STUB} P32 {mode}")

    def query_portal(scope, include_umap=False, include_distribution=True):
        recorder.add("portal", args={k: v for k, v in scope.items() if v not in (None, [])}, umap=include_umap)
        raise C4Error(f"{STUB} ZMAP portal")

    real_plot = zmap_dialog.Dialog.plot

    def plot(self, view):
        recorder.add("plot", view=view)
        return real_plot(self, view)

    stack.enter_context(patch.object(zmap_dialog, "answer_metadata", answer_metadata))
    stack.enter_context(patch.object(zmap_dialog, "call_c4", call_c4))
    stack.enter_context(patch.object(zmap_dialog, "call_atlas", call_atlas))
    stack.enter_context(patch.object(zmap_dialog, "call_annotate", call_annotate))
    stack.enter_context(patch.object(zmap_dialog, "query_p32", query_p32))
    stack.enter_context(patch.object(zmap_dialog, "query_portal", query_portal))
    stack.enter_context(patch.object(zmap_dialog.Dialog, "plot", plot))

    import zmap_literature

    fixtures = EVAL.parent / "tests" / "fixtures" / "literature"

    def literature_fetch(url):                   # recorded answers in the Europe PMC / PubMed formats, never the network
        recorder.add("literature", url=url[:120])
        if "fullTextXML" in url:
            if "PMC9000001" not in url:
                raise zmap_literature.LiteratureError("404", 404)
            return (fixtures / "fulltext_PMC9000001.xml").read_bytes()
        if "/references" in url:                 # reference lists of the study map
            ident = url.split("/references")[0].rsplit("/", 1)[-1]
            path = fixtures / f"references_{ident}.json"
            return path.read_bytes() if path.is_file() else b'{"hitCount": 0, "referenceList": {"reference": []}}'
        name = "esearch_cdx4.json" if "esearch" in url else "efetch_cdx4.xml" if "efetch" in url else "europepmc_cdx4.json"
        return (fixtures / name).read_bytes()

    stack.enter_context(patch.object(zmap_literature, "FETCH", literature_fetch))
    import zmap_zfin

    def zfin_fetch(url):                           # synthetic files in ZFIN's download format
        recorder.add("zfin", url=url)
        return (fixtures / ("zfin_stage_ontology.txt" if "stage" in url else "zfin_wildtype-expression_fish.txt")).read_bytes()

    stack.enter_context(patch.object(zmap_zfin, "FETCH", zfin_fetch))
    stack.enter_context(patch.object(zmap_zfin, "CACHE", Path(tempfile.mkdtemp(prefix="zmap-zfin-"))))
    stack.enter_context(patch.object(zmap_literature, "CACHE", Path(tempfile.mkdtemp(prefix="zmap-literature-"))))
    import zmap_enrich

    gene_sets = EVAL.parent / "tests" / "fixtures" / "enrichment"
    gene_set_files = (("list/pathway/dre", "list_pathway_dre.txt"), ("link/pathway/dre", "link_pathway_dre.txt"),
                      ("list/dre", "list_dre.txt"), ("DANRE-mod.gaf.gz", "DANRE-mod.gaf.gz"), ("go-basic.obo", "go-basic.obo"),
                      ("NCBI2Reactome", "NCBI2Reactome_All_Levels.txt"))

    def enrich_fetch(url):                         # small KEGG / GO / Reactome files in their real formats
        recorder.add("gene_sets", url=url)
        return (gene_sets / next(name for key, name in gene_set_files if key in url)).read_bytes()

    stack.enter_context(patch.object(zmap_enrich, "FETCH", enrich_fetch))
    stack.enter_context(patch.object(zmap_enrich, "CACHE", Path(tempfile.mkdtemp(prefix="zmap-genesets-"))))
    stack.enter_context(patch.object(zmap_enrich, "EXPORTS", Path(tempfile.mkdtemp(prefix="zmap-enrich-exports-"))))

    real_route = zmap_vector.route

    def route(root, question, context):
        recorder.add("vector_tried")
        return real_route(root, question, context) if recorder.live else None

    real_parser = zmap_parser.answer

    def parser_answer(root, question, context, recent, decide, topic=None):
        recorder.add("react")
        if recorder.live:
            return real_parser(root, question, context, recent, decide, topic)
        return "reply", {"message": f"{STUB} parser (models are not run offline)",
                         "data": {"workflow": "ReAct"}}, {"kind": "stub"}

    class offline_decide:
        def __enter__(self):
            return None

        def __exit__(self, *exc):
            return False

    stack.enter_context(patch.object(zmap_vector, "route", route))
    stack.enter_context(patch.object(zmap_parser, "answer", parser_answer))
    if not recorder.live:
        stack.enter_context(patch.object(zmap_parser, "local_decide", offline_decide))


def classify(reply, events):
    """Name the path a turn took, most specific first."""
    routing = reply.get("routing") or {}
    if routing.get("method") == "source_question":
        return "ask.source"
    if routing.get("method") == "doublet_question":
        return "ask.doublets"
    if routing.get("method") == "harmony_question":
        return "ask.harmony"
    if routing.get("method") == "differential_question":
        return "ask.differential"
    if routing.get("method") == "preprocess_question":
        return "ask.preprocess"
    if routing.get("method") == "preprocess_state":
        return "preprocess_state"
    if routing.get("method") == "ledger":
        return "ledger"
    if routing.get("method") == "qc":
        return f"qc.{routing.get('op')}"
    if routing.get("method") == "literature":
        return f"literature.{routing.get('op')}"
    if routing.get("method") == "enrichment":
        return f"enrichment.{routing.get('op')}"
    if routing.get("method") == "save_result":
        return "save_result"
    if routing.get("method") == "differential_layers":
        return "differential_layers"
    if routing.get("method") == "differential_explain":
        return "differential_explain"
    if routing.get("method") == "differential":
        return f"differential.{routing.get('op')}"
    if routing.get("method") == "harmony_explain":
        return "harmony_explain"
    if routing.get("method") == "agent":
        return "agent.answer"
    if routing.get("method") == "embedding_question":
        return "ask.embedding"
    if routing.get("method") == "intent_question":
        return "ask.intent"
    if routing.get("method") == "help":
        return "help"
    if routing.get("method") == "chitchat":
        return "chitchat"
    if routing.get("method") == "query":
        return f"query.{routing.get('op')}"
    if routing.get("method") == "scope":
        return "scope"
    if routing.get("method") in ("batch_needs_upload", "batch_menu", "batch_explain", "batch_advice", "batch_label", "batch_plan",
                                 "which_question"):
        return routing["method"]
    if routing.get("method") == "follow_up":
        return f"follow_up.{routing.get('op')}"
    if routing.get("method") == "parser":
        return f"parser.{routing.get('op')}"
    if routing.get("method") == "markers":
        return f"markers.{routing.get('op')}"
    if routing.get("method") == "vector":
        return f"vector.{routing.get('intent')}"
    if any(e["kind"] == "react" for e in events) and (reply.get("data") or {}).get("workflow") == "ReAct":
        return "react"
    for event in events:
        if event["kind"] == "c4":
            return f"c4.{event['workflow']}"
        if event["kind"] in ("portal", "expression", "promoter", "atlas"):
            return event["kind"]
    metadata = [e for e in events if e["kind"] == "metadata"]
    if metadata:
        return f"metadata.{metadata[-1]['mode']}"
    if any(e["kind"] == "crash" for e in events):
        return "crash"
    if any(e["kind"] == "plot" for e in events):
        return "plot"
    return "none"


def route_args(events):
    for event in events:
        if "args" in event:
            return event["args"]
    return {}


def matches_route(expected, actual, events, live):
    options = expected if isinstance(expected, list) else [expected]
    for option in options:
        if fnmatch.fnmatchcase(actual, option):
            return True, not live and actual.startswith(MODEL_ROUTES)
        # 「metadata.*」表示「由本机确定性代码回答」，新的结构化查询层（query.*）同样满足
        if option.startswith("metadata.") and actual.startswith("query."):
            return True, False
        # 离线模式无法运行模型：只要求走到了模型这一步
        if not live and option.startswith(MODEL_ROUTES):
            stage = "vector_tried" if option.startswith("vector.") else "react"
            if any(e["kind"] == stage for e in events):
                return True, True
    return False, False


def leaked_chinese(reply, asked=()):
    """Chinese left in an English reply: its message, table headings and notes, chart labels (data rows excluded)."""
    import re
    cjk = re.compile(r"[\u3400-\u9fff\uf900-\ufaff\u3000-\u303f\uff00-\uffef]")
    # The user's own earlier words quoted back are theirs, not untranslated text.
    message = reply.get("message") or ""
    for said in asked:
        message = message.replace(said[:60], "")
    texts = [("message", message)]
    table, chart = reply.get("table") or {}, reply.get("chart") or {}
    texts += [("table.headings", " | ".join(map(str, table.get("headings") or []))), ("table.note", table.get("note") or "")]
    texts += [(f"chart.{k}", chart.get(k) or "") for k in ("title", "scope", "reading", "unit", "source")]
    found = []
    for where, text in texts:
        bits = sorted(set(re.findall(r"[^\s]*" + cjk.pattern + r"[^\s]*", str(text))))
        if bits:
            found.append(f"{where} 有中文：{' '.join(bits)[:120]}")
    return found


def check_turn(expect, reply, status, route, events, live):
    problems = []
    route_ok, model_skipped = matches_route(expect.get("route", "*"), route, events, live)
    if not route_ok:
        problems.append(f"路由 {route}，期望 {expect.get('route')}")
    unwanted = expect.get("not_route") or []
    for option in unwanted if isinstance(unwanted, list) else [unwanted]:
        if fnmatch.fnmatchcase(route, option):      # 「不该去这里」: e.g. ZMAP's reference is not the literature
            problems.append(f"路由 {route}，不该是 {option}")
    args = route_args(events)
    for key, wanted in (expect.get("args") or {}).items():
        got = args.get(key)
        if wanted is None:
            if got not in (None, []):
                problems.append(f"参数 {key}={got!r}，期望为空")
        elif got != wanted:
            problems.append(f"参数 {key}={got!r}，期望 {wanted!r}")
    # 只看回答正文和表格内容：「来源 文件名」「查询路由」这类行里的数字（如 time_group_id_12）不算答案
    message = "\n".join(line for line in (reply.get("message") or "").splitlines()
                        if not line.startswith(("来源 ", "查询路由")))
    table = reply.get("table") or {}
    table_text = json.dumps({key: table.get(key) for key in ("headings", "rows", "note", "row_total")}, ensure_ascii=False)
    if not model_skipped:
        for text in expect.get("contains", []):
            if text not in message and text not in table_text:
                problems.append(f"回答里没有「{text}」")
        options = expect.get("contains_any", [])
        if options and not any(text in message or text in table_text for text in options):
            problems.append(f"回答里没有「{'」或「'.join(options)}」中的任何一个")
        for text in expect.get("not_contains", []):
            if text in message:
                problems.append(f"回答里不该有「{text}」")
        if "row_total" in expect and (reply.get("table") or {}).get("row_total") != expect["row_total"]:
            problems.append(f"row_total={(reply.get('table') or {}).get('row_total')}，期望 {expect['row_total']}")
    kinds = {e["kind"] for e in events}
    for kind in expect.get("calls", []):
        if kind not in kinds:
            problems.append(f"没有调用 {kind}")
    if "following" in expect and bool(reply.get("following")) != bool(expect["following"]):
        problems.append(f"「接着」标记 {reply.get('following')!r}，期望 {'有' if expect['following'] else '无'}")
    steps = expect.get("step")
    if steps and (reply.get("routing") or {}).get("step") not in (steps if isinstance(steps, (list, tuple)) else [steps]):
        problems.append(f"步骤 {(reply.get('routing') or {}).get('step')}，期望 {expect['step']}")
    if "status" in expect and status != expect["status"]:
        problems.append(f"HTTP {status}，期望 {expect['status']}")
    return problems, model_skipped


class Client:
    """Plays the browser: same headers and the same context carry-over as index.html."""

    def __init__(self, server, fixtures, case):
        self.server = server
        self.tab = secrets.token_hex(16)
        self.dataset_context = None
        self.gene_context = None
        if case.get("upload"):
            file = fixtures[case["upload"]]
            self.dataset_context = {"upload_id": file["upload_id"], "name": file["name"]}
        if case.get("gene_context"):
            self.gene_context = dict(case["gene_context"])

    def post(self, path, payload):
        connection = HTTPConnection("127.0.0.1", self.server.server_port, timeout=int(os.environ.get("ZMAP_EVAL_TIMEOUT", "180")))
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        connection.request("POST", path, body=body, headers={
            "X-ZMAP-Session": self.server.session_key, "X-ZMAP-Dialog": self.tab,
            "Content-Type": "application/json"})
        response = connection.getresponse()
        data = json.loads(response.read())
        connection.close()
        return response.status, data

    def ask(self, text, new_topic=False):
        status, reply = self.post("/ask", {"text": text, "dataset_context": self.dataset_context,
                                           "gene_context": self.gene_context, **({"new_topic": True} if new_topic else {})})
        ok = status == 200
        upload_gene = (reply.get("dataset_context") or {}).get("gene")
        data = reply.get("data") or {}
        atlas_gene = data.get("state") == "completed" and (data.get("gene") or {}).get("gene_symbol")
        if ok and isinstance(upload_gene, str):
            self.gene_context = {"gene": upload_gene, "source": "upload"}
        elif ok and isinstance(atlas_gene, str):
            self.gene_context = {"gene": atlas_gene, "source": "reference"}
        selected = reply.get("dataset_context")
        if selected:
            previous = self.dataset_context if (self.dataset_context or {}).get("upload_id") == selected.get("upload_id") else {}
            previous = previous or {}
            table = selected.get("table")
            self.dataset_context = {
                "upload_id": selected.get("upload_id"), "name": selected.get("name"),
                "table": table if table is not None else previous.get("table"),
                "column": selected.get("column") if table else previous.get("column"),
                "gene": selected["gene"] if "gene" in selected else previous.get("gene"),
                "gene_set": selected.get("gene_set") if table else previous.get("gene_set"),
                "embedding": selected["embedding"] if "embedding" in selected else (None if table else previous.get("embedding")),
            }
        return status, reply


def prepare_uploads(fixtures_spec, workdir):
    """Copy the fixture files into a private uploads folder so the real uploads list cannot change the answers."""
    root = workdir / "uploads"
    root.mkdir()
    fixtures, missing = {}, []
    for order, (key, spec) in enumerate(fixtures_spec.items()):
        source = HERE / spec["path"]
        if not source.is_file():
            missing.append(key)
            continue
        target = root / spec["upload_id"] / source.name
        target.parent.mkdir()
        shutil.copyfile(source, target)
        stamp = time.time() - 1000 + order  # 后列出的 fixture 更新，作为默认文件
        os.utime(target, (stamp, stamp))
        fixtures[key] = {"upload_id": spec["upload_id"], "name": source.name}
    return root, fixtures, missing


def load_cases(path, pattern, tags):
    # 每个用例是一个 JSON 对象，可以跨多行；以 // 开头的整行是注释
    lines = path.read_text(encoding="utf-8").splitlines()
    text = "\n".join("" if line.lstrip().startswith("//") else line for line in lines)
    decoder, position, raw = json.JSONDecoder(), 0, []
    while True:
        while position < len(text) and text[position].isspace():
            position += 1
        if position >= len(text):
            break
        try:
            case, position = decoder.raw_decode(text, position)
        except json.JSONDecodeError as exc:
            line = text.count("\n", 0, exc.pos) + 1
            raise SystemExit(f"{path.name} 第 {line} 行附近不是有效 JSON：{exc.msg}")
        raw.append(case)
    cases = []
    for case in raw:
        if "turns" not in case:
            case["turns"] = [{"text": case.pop("text"), "expect": case.pop("expect", {})}]
        if pattern and not fnmatch.fnmatchcase(case["id"], pattern):
            continue
        if tags and not set(tags) & set(case.get("tags", [])):
            continue
        cases.append(case)
    ids = [case["id"] for case in cases]
    duplicates = {i for i in ids if ids.count(i) > 1}
    if duplicates:
        raise SystemExit(f"重复的用例 id：{', '.join(sorted(duplicates))}")
    return cases


def percentile(values, fraction):
    ordered = sorted(values)
    return ordered[min(len(ordered) - 1, int(round(fraction * (len(ordered) - 1))))] if ordered else 0


def card_cases(only=None):
    """--cases cards: each tool card's own example sentence (Chinese and English) must be answered by the step the
    card names (zmap_cards.Card.step), so a card and the code that carries it out cannot drift apart."""
    from zmap_cards import CARDS

    cases = []
    for card in CARDS:
        if not card.step:
            continue
        for language, text in (("zh", card.say), ("en", card.say_en)):
            case = {"id": f"card-{card.key}-{language}", "tags": ["cards"] + (["english"] if language == "en" else []),
                    "turns": [{"text": text, "expect": {"step": list(card.step.split("|"))}}]}
            if card.upload:
                case["upload"] = card.fixture
            cases.append(case)
    return [c for c in cases if not only or fnmatch.fnmatchcase(c["id"], only)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--live", action="store_true", help="使用本机模型运行向量匹配和受约束解析")
    parser.add_argument("--engine", choices=("off", "first"), default=zmap_dialog.CONFIG["query_engine"],
                        help="结构化查询层，默认取 config.json；off 等同旧路由，first 先用它回答上传文件的问题")
    parser.add_argument("--router", choices=("off", "first"), default=zmap_dialog.CONFIG["router_engine"],
                        help="参考/C4 路由，默认取 config.json；off 用原来的 if-elif 链，first 用决策表并在数据源不明确时追问")
    parser.add_argument("--cases", type=Path, default=EVAL / "cases.jsonl")
    parser.add_argument("--fixtures", type=Path, default=EVAL / "fixtures.json")
    parser.add_argument("--only", help="只跑 id 匹配这个通配符的用例，例如 'portal-*'")
    parser.add_argument("--tag", action="append", help="只跑带这个标签的用例，可重复")
    parser.add_argument("--baseline", type=Path, help="上一次的结果文件，用来列出变化")
    parser.add_argument("--verbose", "-v", action="store_true", help="打印每一轮的回答")
    parser.add_argument("--lang", choices=("en",), help="强制所有回答用英文：只检查回答里有没有残留中文（不检查数字和路由）")
    parser.add_argument("--no-save", action="store_true")
    args = parser.parse_args()

    fixtures_spec = json.loads(args.fixtures.read_text(encoding="utf-8"))
    cases = card_cases(args.only) if str(args.cases) == "cards" else load_cases(args.cases, args.only, args.tag)
    recorder = Recorder(args.live)
    results = []
    with tempfile.TemporaryDirectory(prefix="zmap-eval-") as temporary, ExitStack() as stack:
        uploads, fixtures, missing = prepare_uploads(fixtures_spec, Path(temporary))
        stack.enter_context(patch.object(zmap_dialog, "UPLOADS", uploads))
        import zmap_gene_panels                       # kept gene panels go to the run's own folder, not cache/
        stack.enter_context(patch.object(zmap_gene_panels, "STORE", Path(temporary) / "gene_panels.json"))
        stack.enter_context(patch.dict(zmap_dialog.CONFIG, {"query_engine": args.engine, "router_engine": args.router,
                                                            "log": False}))
        install_stubs(stack, recorder)
        if args.lang:
            stack.enter_context(patch.object(zmap_dialog, "detect", lambda text, fallback=None: args.lang))
        server = zmap_dialog.DialogServer(0)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        if args.live:
            print("正在加载本机模型…", flush=True)
            zmap_dialog.prewarm_models()
        try:
            for case in cases:
                if case.get("needs") == "embedding" and not (args.live or os.environ.get("ZMAP_EMBED_GGUF")):
                    results.append({"id": case["id"], "outcome": "skip", "reason": "需要向量模型（--live，或设置 ZMAP_EMBED_GGUF）",
                                    "tags": case.get("tags", []), "known_gap": case.get("known_gap", False)})
                    continue
                if case.get("upload") and case["upload"] not in fixtures:
                    results.append({"id": case["id"], "outcome": "skip", "reason": f"缺少测试文件 {case['upload']}",
                                    "tags": case.get("tags", []), "known_gap": case.get("known_gap", False)})
                    continue
                client = Client(server, fixtures, case)
                turns, outcome, partial = [], "pass", False
                for index, turn in enumerate(case["turns"]):
                    recorder.events = []
                    started = time.perf_counter()
                    try:
                        status, reply = client.ask(turn["text"], turn.get("new_topic", False))
                    except (ConnectionError, OSError, ValueError) as exc:  # 服务端异常时连接会直接断开
                        status, reply = 0, {"message": f"请求崩溃：{type(exc).__name__}"}
                        recorder.add("crash")
                    elapsed = time.perf_counter() - started
                    events = list(recorder.events)
                    route = classify(reply, events)
                    expect = turn.get("expect", {})
                    if args.lang:
                        problems, skipped = leaked_chinese(reply, [t["text"] for t in case["turns"][:index + 1]]), False
                    else:
                        problems, skipped = check_turn(expect, reply, status, route, events, args.live) if expect else ([], False)
                    partial = partial or skipped
                    if problems:
                        outcome = "fail"
                    turns.append({"turn": index + 1, "text": turn["text"], "route": route, "args": route_args(events),
                                  "status": status, "seconds": round(elapsed, 3), "problems": problems,
                                  "message": (reply.get("message") or "")[:600]})
                results.append({"id": case["id"], "outcome": "partial" if outcome == "pass" and partial else outcome,
                                "tags": case.get("tags", []), "known_gap": case.get("known_gap", False),
                                "note": case.get("note", ""), "turns": turns})
        finally:
            server.shutdown()
            server.server_close()
            if args.live:
                from zmap_react_model import shutdown_servers
                shutdown_servers()

    report(results, args, missing)


def report(results, args, missing):
    mode = ("在线（本机模型）" if args.live else "离线（模型步骤只检查是否到达）") + f" · 查询层 {args.engine} · 路由 {args.router}"
    print(f"\nZMAP 对话评测 · {mode} · {len(results)} 个用例")
    if missing:
        print(f"⚠ 找不到测试文件：{', '.join(missing)}（相关用例已跳过，见 eval/fixtures.json）")
    marks = {"pass": "✓", "partial": "◐", "fail": "✗", "skip": "–"}
    for result in results:
        if result["outcome"] in ("fail", "skip") or args.verbose:
            gap = " [待改进]" if result["known_gap"] else ""
            print(f"\n{marks[result['outcome']]} {result['id']}{gap}  {result.get('note', '')}".rstrip())
            if result["outcome"] == "skip":
                print(f"    {result['reason']}")
            for turn in result.get("turns", []):
                print(f"    [{turn['turn']}] {turn['text']}")
                print(f"        → {turn['route']} {json.dumps(turn['args'], ensure_ascii=False) if turn['args'] else ''}"
                      f" · {turn['seconds']:.2f}s")
                for problem in turn["problems"]:
                    print(f"        ✗ {problem}")
                if args.verbose:
                    print("        " + turn["message"].replace("\n", "\n        ")[:400])

    def tally(group):
        counts = {k: sum(r["outcome"] == k for r in group) for k in marks}
        scored = counts["pass"] + counts["partial"] + counts["fail"]
        rate = f"{(counts['pass'] + counts['partial']) / scored:.0%}" if scored else "—"
        return counts, rate

    regular = [r for r in results if not r["known_gap"]]
    gaps = [r for r in results if r["known_gap"]]
    counts, rate = tally(regular)
    print("\n──────── 汇总 ────────")
    if args.lang:
        clean = sum(r["outcome"] != "fail" for r in results)
        print(f"英文回答   无中文残留 {clean} / {len(results)} 个用例（--lang 只检查语言，不检查数字和路由）")
        return
    print(f"回归用例   通过 {counts['pass']} · 仅到达模型 {counts['partial']} · 失败 {counts['fail']} · 跳过 {counts['skip']}  → {rate}")
    if gaps:
        gap_counts, gap_rate = tally(gaps)
        print(f"待改进     已解决 {gap_counts['pass'] + gap_counts['partial']} / {len(gaps) - gap_counts['skip']}"
              "（已知问题和还没做的功能，失败是预期的，不影响退出码）")
    tags = sorted({tag for r in regular for tag in r["tags"]})
    if tags:
        print("按标签：" + " · ".join(f"{tag} {tally([r for r in regular if tag in r['tags']])[1]}" for tag in tags))
    seconds = [t["seconds"] for r in results for t in r.get("turns", [])]
    if seconds:
        print(f"每轮耗时   中位 {statistics.median(seconds):.2f}s · P90 {percentile(seconds, 0.9):.2f}s · 最长 {max(seconds):.2f}s")
        by_route = {}
        for r in results:
            for t in r.get("turns", []):
                by_route.setdefault(t["route"].split(".")[0], []).append(t["seconds"])
        print("按路由     " + " · ".join(f"{k} {statistics.median(v):.2f}s(n={len(v)})" for k, v in sorted(by_route.items())))

    if args.baseline:
        compare(results, args.baseline)
    if not args.no_save:
        out = EVAL / "results"
        out.mkdir(exist_ok=True)
        path = out / time.strftime(f"%Y%m%d-%H%M%S-{'live' if args.live else 'offline'}-{args.engine}-{args.router}.jsonl")
        with path.open("w", encoding="utf-8") as stream:
            for result in results:
                stream.write(json.dumps(result, ensure_ascii=False) + "\n")
        print(f"结果已保存 {path.relative_to(HERE)}")
    failed = [r for r in regular if r["outcome"] == "fail"]
    sys.exit(1 if failed else 0)


def compare(results, baseline_path):
    before = {}
    for line in baseline_path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            item = json.loads(line)
            before[item["id"]] = item["outcome"]
    good = {"pass", "partial"}
    fixed = [r["id"] for r in results if r["id"] in before and before[r["id"]] == "fail" and r["outcome"] in good]
    broke = [r["id"] for r in results if r["id"] in before and before[r["id"]] in good and r["outcome"] == "fail"]
    new = [r["id"] for r in results if r["id"] not in before]
    print(f"\n与 {baseline_path.name} 对比：变好 {len(fixed)} · 变坏 {len(broke)} · 新增 {len(new)}")
    for name in broke:
        print(f"  ✗ 变坏 {name}")
    for name in fixed:
        print(f"  ✓ 变好 {name}")


if __name__ == "__main__":
    main()
