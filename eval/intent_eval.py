"""Score the vector intent matcher on eval/intents.jsonl (phrasings that are not the cards' examples).

    ZMAP_EMBED_GGUF=/path/Qwen3-Embedding-0.6B-Q8_0.gguf python3 eval/intent_eval.py [--sweep]

Without ZMAP_EMBED_GGUF it uses the app's llama-server (on the Mac). Reports, for the current thresholds, how many
questions act on the right card, ask to confirm, act on a WRONG card (the error that matters), or stay unmatched.
"""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import zmap_intents  # noqa: E402
from zmap_intents import encoder, index, rank  # noqa: E402
from zmap_cards import BY_KEY  # noqa: E402


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", default=str(HERE / "intents.jsonl"))
    parser.add_argument("--sweep", action="store_true", help="try a grid of thresholds")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    cases = [json.loads(line) for line in Path(args.cases).read_text(encoding="utf-8").splitlines() if line.strip()]
    with encoder() as encode:
        vectors = index(encode)
        rows = []
        for case in cases:
            ranking = rank(vectors, encode([case["text"]])[0])
            rows.append((case, ranking))

    def score(high, low, margin, show=False):
        tally = {"act_right": 0, "act_wrong": 0, "confirm_right": 0, "confirm_wrong": 0, "none_right": 0, "missed": 0}
        for case, ranking in rows:
            (key, top), second = ranking[0], ranking[1][1]
            action = BY_KEY[key].action is not None
            close = [k for k, v in ranking if BY_KEY[k].action and top - v <= zmap_intents.CLOSE]
            decision = "none" if not action else "act" if top >= high and top - second >= margin and len(close) == 1 else \
                "confirm" if top >= low else "none"
            expected = case["expect"]
            right = key == expected or (decision == "confirm" and expected in close)   # offered among the choices
            if decision == "none":
                outcome = "none_right" if expected == "none" or BY_KEY.get(expected, None) is None or not BY_KEY[expected].action else "missed"
            else:
                outcome = f"{decision}_{'right' if right else 'wrong'}"
            tally[outcome] += 1
            if show and (outcome.endswith("wrong") or outcome == "missed" or args.verbose):
                print(f"{outcome:14s} {top:.3f} Δ{top - second:.3f} {key:24s} ← {case['text']}  (want {expected})")
        return tally

    if args.sweep:
        print("high  low   margin  act✓ act✗ conf✓ conf✗ none✓ missed")
        for high in (0.74, 0.76, 0.78, 0.80, 0.82):
            for low in (0.62, 0.65, 0.68, 0.70):
                for margin in (0.0, 0.02, 0.04):
                    t = score(high, low, margin)
                    print(f"{high:.2f}  {low:.2f}  {margin:.2f}    {t['act_right']:4d} {t['act_wrong']:4d} {t['confirm_right']:5d} "
                          f"{t['confirm_wrong']:5d} {t['none_right']:5d} {t['missed']:6d}")
        return
    t = score(zmap_intents.HIGH, zmap_intents.LOW, zmap_intents.MARGIN, show=True)
    total = len(rows)
    print(f"\n{total} 个问题 · 直接执行且正确 {t['act_right']} · 确认后正确 {t['confirm_right']} · "
          f"执行了错误的动作 {t['act_wrong']} · 确认了错误的动作 {t['confirm_wrong']} · "
          f"正确地不接 {t['none_right']} · 漏掉 {t['missed']}")
    sys.exit(1 if t["act_wrong"] else 0)


if __name__ == "__main__":
    main()
