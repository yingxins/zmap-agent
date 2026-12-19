#!/usr/bin/env python3
"""把 logs/dialog_log.jsonl 里真实问过的问题整理成评测用例草稿。

用法（在 zmap_dialog 文件夹里）：
    python3 eval/from_log.py                    # 只挑值得看的：交给本机模型、只回一句话、报错或很慢的
    python3 eval/from_log.py --all              # 全部问题（按文字去重）
    python3 eval/from_log.py --since 2026-12-01 > eval/draft_cases.jsonl
    python3 eval/from_log.py --feedback         # 只看页面上点了「答得不对」的回答（logs/feedback.jsonl）

输出的每一行都能直接粘进 eval/cases.jsonl。粘之前请改两处：
  1. expect.route 填成「应该」走的路由（草稿里填的是当时实际走的路，仅供参考）；
  2. 加上 contains，写入你核对过的正确数字或关键词。
多轮对话会按对话标识合并成一个用例。
"""

import argparse
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent.parent
LOG = HERE / "logs" / "dialog_log.jsonl"
FEEDBACK = HERE / "logs" / "feedback.jsonl"
FIXTURES = Path(__file__).resolve().parent / "fixtures.json"


def interesting(record, slow):
    route = record.get("route", "")
    return (route.startswith(("react", "parser")) or route == "reply" or record.get("status", 200) != 200
            or record.get("seconds", 0) >= slow)


def draft_route(record):
    route = record.get("route", "")
    if record.get("status", 200) != 200:
        return "TODO"
    if route.startswith(("react", "parser")):
        return "react"
    if route == "reply":
        return "none"
    if route == "metadata":
        return "metadata.*"
    if route.startswith("vector."):
        return route
    if route in ("portal_expression",):
        return "portal"
    return "TODO"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--log", type=Path, default=LOG)
    parser.add_argument("--all", action="store_true", help="输出全部问题，而不只是值得复查的")
    parser.add_argument("--since", help="只看这个日期之后的记录，如 2026-12-01")
    parser.add_argument("--slow", type=float, default=8.0, help="超过这么多秒算慢（默认 8）")
    parser.add_argument("--feedback", action="store_true", help="只把点了「答得不对」的回答整理成草稿")
    args = parser.parse_args()
    if args.feedback:
        feedback_cases(args)
        return

    if not args.log.is_file():
        sys.exit(f"还没有使用日志：{args.log}。启动 ZMAP 对话并提几个问题后再运行。")
    fixtures = json.loads(FIXTURES.read_text(encoding="utf-8")) if FIXTURES.is_file() else {}
    by_name = {Path(spec["path"]).name: key for key, spec in fixtures.items()}

    records = []
    for line in args.log.read_text(encoding="utf-8").splitlines():
        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            continue
        if args.since and record.get("time", "") < args.since:
            continue
        records.append(record)

    dialogs = {}
    for record in records:
        dialogs.setdefault(record.get("dialog") or record.get("time"), []).append(record)

    seen, written = set(), 0
    for dialog, turns in dialogs.items():
        keep = turns if args.all else [t for t in turns if interesting(t, args.slow)]
        if not keep:
            continue
        # 有问题的那一轮如果依赖上文，把前面的轮次一起带上
        last = turns.index(keep[-1])
        chosen = turns[:last + 1] if len(turns) > 1 and not args.all else turns
        key = tuple(t["text"] for t in chosen)
        if key in seen:
            continue
        seen.add(key)
        file = next((t.get("file") for t in chosen if t.get("file")), None)
        case = {"id": f"log-{re.sub(r'[^0-9]', '', chosen[0].get('time', ''))[:12]}-{written + 1}",
                "tags": ["from-log"]}
        if file:
            case["upload"] = by_name.get(file, f"TODO 把 {file} 加进 fixtures.json")
        case["turns"] = [{"text": t["text"], "expect": {"route": draft_route(t)}} for t in chosen]
        replies = " / ".join(f"[{t.get('route')} {t.get('seconds', 0):.1f}s] {t.get('reply', '')[:80]}" for t in chosen)
        case["note"] = f"日志 {chosen[0].get('time', '')}：{replies}"
        print(json.dumps(case, ensure_ascii=False))
        written += 1
    print(f"// 共 {written} 个草稿（日志 {len(records)} 条）。请先改好 expect 再粘进 cases.jsonl。", file=sys.stderr)


def feedback_cases(args):
    """One draft per 「答得不对」: the flagged question, with the questions just before it as earlier turns."""
    if not FEEDBACK.is_file():
        sys.exit(f"还没有反馈：{FEEDBACK}。在对话页面上点某个回答下面的「答得不对」后再运行。")
    fixtures = json.loads(FIXTURES.read_text(encoding="utf-8")) if FIXTURES.is_file() else {}
    by_name = {Path(spec["path"]).name: key for key, spec in fixtures.items()}
    written = 0
    for line in FEEDBACK.read_text(encoding="utf-8").splitlines():
        try:
            item = json.loads(line)
        except json.JSONDecodeError:
            continue
        if args.since and item.get("time", "") < args.since:
            continue
        written += 1
        case = {"id": f"feedback-{re.sub(r'[^0-9]', '', item.get('time', ''))[:12]}-{written}",
                "tags": ["from-feedback"]}
        if item.get("file"):
            case["upload"] = by_name.get(item["file"], f"TODO 把 {item['file']} 加进 fixtures.json")
        case["turns"] = ([{"text": text, "expect": {}} for text in item.get("before") or []]
                         + [{"text": item["question"], "expect": {"route": "TODO"}}])
        case["note"] = (f"反馈 {item.get('time', '')}：当时走 {item.get('route')}，回答「{item.get('reply', '')[:120]}」"
                        + (f"；用户说：{item['note']}" if item.get("note") else ""))
        print(json.dumps(case, ensure_ascii=False))
    print(f"// 共 {written} 条反馈。请把最后一轮的 expect 改成应该怎么答，再粘进 cases.jsonl。", file=sys.stderr)


if __name__ == "__main__":
    main()
