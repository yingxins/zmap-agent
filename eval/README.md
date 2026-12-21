# Evaluation

Answers one question: **after a change to the routing, prompts or model, did the agent get better, and did it break
anything that used to work?**

## Run

```bash
python3 eval/run_eval.py          # offline, a few seconds
python3 eval/run_eval.py --live   # loads the local Qwen models and checks their real answers
```

- **Offline**: everything except the local model runs for real (rules, context, reading `.h5ad`). Cases that need
  the model only check that the question reached the model step (shown as ◐).
- **Live**: the model runs; numbers in the answers are checked and each turn is timed.
- The cluster, the ZMAP website and P32 are **never called**: the evaluation records which tool the agent would
  call and with which arguments (gene, cell type, stage).

`--engine` and `--router` default to the settings in `config.json`; `--engine off --router off` shows the old
behaviour. `--lang en` forces English answers and only checks that no Chinese or full-width punctuation is left.

Exit code 1 when a regression case fails, so you can run it before and after a change.

## Reading the result

```
回归用例   通过 239 · 仅到达模型 0 · 失败 0 · 跳过 7  → 100%
待改进     已解决 19 / 19
```

(The summary lines are printed in Chinese: 回归用例 = regression cases, 通过 = passed, 仅到达模型 = reached the
model only, 失败 = failed, 跳过 = skipped, 待改进 = known gaps.)

- **Regression cases** should be answered correctly now; a failure means something broke.
- **Known gaps** (`known_gap: true`) are known problems or features not built yet; failures are expected. When one
  is fixed, remove its `known_gap` and it becomes a regression case.

Results are saved in `eval/results/`. Compare with the baseline:

```bash
python3 eval/run_eval.py --baseline eval/results/baseline-offline.jsonl
```

Other options: `--only 'portal-*'`, `--tag upload`, `-v` (print every answer), `--cases <file>`.

## Adding cases

Add a line to `cases.jsonl` (multi-turn cases may span lines); the fields are described at the top of the file.
Check numbers against the file itself, never copy them from the agent's answer.

Test datasets are registered in `fixtures.json` and copied to a temporary folder for each run. Most of them are
uploaded datasets that are not in this repository, and many cases need the ZMAP registry tables; without them those
cases are skipped or fail.
`fixtures/nolabel.h5ad` is a small synthetic file.

## Case sets

| file | what it checks |
|---|---|
| `cases.jsonl` | the main regression set |
| `paraphrases.jsonl` | 6 common questions × 6 wordings, all answerable by code without the model |
| `exam.jsonl`, `exam2.jsonl` | held-out question sets |
| `reallog.jsonl` | conversations from real use, with the route each turn should take |
| `hard.jsonl` | wordings only the local model can read (run with `--live`) |
| `differential_live.jsonl` | differential expression / abundance requests and questions, with the local model's dispatcher (`--live`) |
| `intents.jsonl` | 99 wordings for tuning the vector-matching thresholds (`intent_eval.py`) |
| `--cases cards` | every example sentence on every tool card (`zmap_cards.py`) must be answered by the step the card names |

## Collecting cases from real use

`zmap_dialog.py` appends each question to `logs/dialog_log.jsonl` (question, selected file, route, time, first 300
characters of the answer); answers marked "wrong" on the page go to `logs/feedback.jsonl`. Logs stay on your
machine; `ZMAP_DIALOG_LOG=0` turns logging off.

```bash
python3 eval/from_log.py              # questions that went to the model, errored, or took more than 8 s
python3 eval/from_log.py --feedback   # drafts from the "wrong answer" feedback
```

The output is a draft: set `expect.route` to the route the question **should** take, add `contains`, then paste
it into `cases.jsonl`.

## Running the model without llama-server

In a cloud or CI environment, the same GGUF files can be run through llama-cpp-python:

```bash
ZMAP_CHAT_GGUF=.react_runtime/Qwen3-4B-Q4_K_M.gguf ZMAP_EMBED_GGUF=.react_runtime/Qwen3-Embedding-0.6B-Q8_0.gguf \
  python3 eval/run_eval.py --live --cases eval/hard.jsonl
```
