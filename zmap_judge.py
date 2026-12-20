"""The local model's own judgement on a result, from evidence the code computed.

For questions that ask for an opinion about the last answer — "do you think the batch removal worked?", 「这说明
什么」「为什么」「该怎么办」 — rules can only repeat a template. Here the local model reads the evidence (the topic's
parameters, the numbers computed for it, its reading and possible next steps) and writes:

    {"verdict": good | partly | poor | not_needed | unclear,
     "summary": one or two sentences, "reasons": up to 3, "next": up to 2}

constrained by a JSON schema. Every number it writes is checked against the evidence: a sentence with a number that
is not in the evidence is dropped. If the model is not available, or nothing survives the check, the rule-based
reading of the same evidence is given instead.
"""

import re

from zmap_i18n import T, current as language

JUDGE = re.compile(
    r"你觉得|你认为|是否|成功|有效|有用吗|靠谱|合理吗|好不好|算好|行不行|可以吗|够了吗|正常吗|为什么|为啥|怎么回事|怎么办|该怎么|建议|"
    r"说明什么|意味着|怎么看|怎么解读|"
    r"(?<![a-z])(?:do\s+you\s+think|in\s+your\s+opinion|your\s+(?:view|take|opinion)|successful|success|succeed\w*|"
    r"work(?:ed|s)?|effective|good\s+enough|is\s+(?:it|this|that)\s+(?:good|ok|okay|fine|enough|normal|reasonable)|"
    r"why|how\s+come|what\s+should|should\s+i|recommend\w*|interpret\w*|what\s+does\s+(?:this|that|it)\s+(?:mean|tell))(?![a-z])",
    re.I)
VERDICTS = ("good", "partly", "poor", "not_needed", "unclear")
NUMBER = re.compile(r"(?<![a-z_])\d[\d,]*(?:\.\d+)?%?")


def wants_judgement(text):
    return bool(JUDGE.search(text))


def _numbers(text):
    """Numbers as written, normalised (1,234 → 1234; 23% kept as 23)."""
    out = set()
    for token in NUMBER.findall(text):
        value = token.rstrip("%").replace(",", "")
        try:
            number = float(value)
        except ValueError:
            continue
        out.add(f"{number:g}")
        if "." in value:                      # 0.29 also allowed as 0.3 / 29%
            out.add(f"{round(number, 1):g}")
            out.add(f"{number * 100:g}")
            out.add(f"{round(number * 100):g}")
    return out


def grounded(sentence, allowed):
    """True when every number in the sentence is one the evidence has."""
    return all(number in allowed for number in _numbers(sentence))


def evidence_text(topic, evidence):
    lines = [f"Topic: {topic.name}"]
    if topic.params:
        lines.append("Parameters: " + "; ".join(f"{name} = {value}" for name, value, _ in topic.params))
    lines += [f"Evidence: {line}" for line in evidence]
    lines += [f"Reading by rules: {line}" for line in topic.reading]
    lines += [f"Possible next step: {line}" for line in topic.steps]
    return "\n".join(lines)


SCHEMA = {
    "type": "object",
    "properties": {
        "verdict": {"enum": list(VERDICTS)},
        "summary": {"type": "string", "maxLength": 240},
        "reasons": {"type": "array", "maxItems": 3, "items": {"type": "string", "maxLength": 220}},
        "next": {"type": "array", "maxItems": 2, "items": {"type": "string", "maxLength": 180}},
    },
    "required": ["verdict", "summary", "reasons", "next"],
}

TASK = """Judge the last result as a single-cell analysis expert advising a biologist, to answer the message.
Use your own judgement, but ONLY the evidence given above: never invent numbers, genes, columns or results. Copy numbers exactly as they appear in the evidence. Be direct: say whether it worked, how well, and why,
weighing ALL the evidence together (for example: mixing that improved a lot but is still far from 1 is a partial
success; a batch that is the same as a platform, study or library is a technical difference that should be corrected,
and a large technical gap may need a stronger correction; a batch that is the same as a stage or treatment carries
biology that should not be removed; a stable cell-type purity means no over-correction).
summary: one or two sentences with the verdict and the main reason only (no next steps there).
reasons: at most 3, each a different point of evidence. next: at most 2 concrete steps a user can ask this tool for,
fitted to this result (for example a stronger theta when batches are still apart).
Write every field in the language the task names. Return {"verdict", "summary", "reasons", "next"}."""


def judge(question, topic, evidence, decide, path=None, recent=()):
    """A reply with the model's judgement, or the rules' reading when the model is unavailable."""
    from zmap_topics import _reply

    allowed = _numbers(evidence_text(topic, evidence))
    reading = None
    if decide is not None:
        lang = "Chinese (简体中文)" if language() == "zh" else "English"
        from zmap_prompt import messages as shared

        messages = shared(path, topic, recent, "JUDGE", question, evidence=evidence, language=lang)
        try:
            reading = decide(messages, SCHEMA)
        except Exception:  # noqa: BLE001 — the rules' reading is the fallback
            reading = None
    lines = []
    if isinstance(reading, dict) and reading.get("verdict") in VERDICTS:
        label = {"good": T("成功"), "partly": T("部分成功"), "poor": T("效果不好"), "not_needed": T("没有必要"),
                 "unclear": T("还不能确定")}[reading["verdict"]]
        summary = str(reading.get("summary") or "").strip()
        reasons = [str(r).strip() for r in reading.get("reasons") or [] if str(r).strip() and grounded(str(r), allowed)]
        steps = [str(s).strip() for s in reading.get("next") or [] if str(s).strip() and grounded(str(s), allowed)]
        if summary and grounded(summary, allowed):
            lines.append(T("我的判断：{0}。{1}", label, summary))
        elif reasons:
            lines.append(T("我的判断：{0}。", label))
        if lines:
            lines += ([T("理由：")] + [f"· {r}" for r in reasons]) if reasons else []
            lines += ([T("下一步：")] + [f"· {s}" for s in steps]) if steps else []
            lines.append(T("依据的数字："))
            lines += [f"· {line}" for line in evidence]
            lines.append(T("（判断由本机模型根据上面的数字给出，数字由代码计算。）"))
            return {**_reply(topic, "judge", lines), "routing": {"method": "follow_up", "op": "judge", "topic": topic.kind,
                                                                  "by": "model"}}
    lines = [T("怎么看 {0}：", topic.name)] + [f"· {line}" for line in list(evidence) + list(topic.reading)]
    if topic.steps:
        lines += [T("下一步：")] + [f"· {line}" for line in topic.steps]
    return {**_reply(topic, "judge", lines), "routing": {"method": "follow_up", "op": "judge", "topic": topic.kind,
                                                          "by": "rules"}}
