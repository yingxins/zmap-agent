"""Reply language: answers follow the language of the question (Chinese or English).

Every user-facing sentence is written once, in Chinese, inside T():

    T("共 {0:,} 个{1}", n, unit)          → "共 838 个细胞"            (zh)
                                         → "838 cells in total"      (en, from i18n/en.json)

The Chinese text is the key; i18n/en.json maps it to an English template using the same positional
placeholders ({0}, {1:,} …), which may appear in any order. A sentence without an English entry falls back
to Chinese, and tests/test_zmap_i18n.py fails if any T() template in the code has no translation.

The language is held in a context variable set once per request (use()), so no function signature needs
to carry it. Words passed in as arguments (a unit such as 细胞, a label) should themselves come from T().
"""

from contextlib import contextmanager
from contextvars import ContextVar
import json
from pathlib import Path
import re

CATALOG = Path(__file__).resolve().parent / "i18n" / "en.json"
LANGUAGES = ("zh", "en")
_language = ContextVar("zmap_language", default="zh")
_catalog = None
CJK = re.compile(r"[㐀-鿿豈-﫿]")
LATIN_WORD = re.compile(r"[A-Za-z]{2,}")


def detect(text, fallback=None):
    """'zh' when the text contains Chinese, 'en' when it is written in English, else the fallback.

    Short replies such as 「1」 or "ZMAP" carry no language; they keep the dialog's previous language.
    Gene symbols, column names and file names are Latin too, so a question counts as English only when it
    has English words outside identifiers (anything with digits, dots or underscores is an identifier).
    """
    if not isinstance(text, str):
        return fallback or "zh"
    if CJK.search(text):
        return "zh"
    words = [w for w in re.findall(r"[A-Za-z][A-Za-z0-9_.\-]*", text) if re.fullmatch(r"[A-Za-z]+", w)]
    if len(words) >= 2 or (words and len(words[0]) >= 4 and words[0].lower() not in IDENTIFIER_WORDS):
        return "en"
    return fallback or "zh"


# Single Latin words that are names rather than English sentences (a reply of just "ZMAP" is not English).
IDENTIFIER_WORDS = {"zmap", "zebrahub", "hvg", "hvgs", "umap", "atac", "obs", "var", "h5ad", "true", "false"}


def current():
    return _language.get()


@contextmanager
def use(language):
    token = _language.set(language if language in LANGUAGES else "zh")
    try:
        yield
    finally:
        _language.reset(token)


def set_language(language):
    """For a request thread: set the language until the thread handles its next request."""
    _language.set(language if language in LANGUAGES else "zh")


def catalog():
    global _catalog
    if _catalog is None:
        try:
            _catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            _catalog = {}
    return _catalog


def T(template, *args):
    """Format a Chinese template, or its English translation when the reply language is English.

    In English, an argument that is itself a catalogued Chinese word or phrase (a unit such as 细胞, a label
    kept in a module-level table) is translated too, so tables of labels can stay plain Chinese constants.
    """
    if _language.get() == "en":
        words = catalog()
        english = words.get(template, template)
        # Chinese sentences join without spaces; English ones need one (「…行。」 + 「另有…」 → "… rows. Also …").
        if template.endswith(("。", "？", "！")) and english.endswith((".", "?", "!", '"')):
            english += " "
        template = english
        args = tuple(words.get(a, a) if isinstance(a, str) and CJK.search(a) else a for a in args)
    return template.format(*args) if args else template.replace("{{", "{").replace("}}", "}")


SOURCE_SPLIT = re.compile(r"\n(?:来源 |Source: )")
FULLWIDTH = (("，", ", "), ("。", ". "), ("、", ", "), ("：", ": "), ("；", "; "), ("（", " ("), ("）", ") "),
             ("「", "\""), ("」", "\""), ("？", "? "), ("！", "! "), ("…", "..."))


def body(message):
    """A reply without its trailing 「来源 …」 / "Source: …" line, in either language."""
    return SOURCE_SPLIT.split(message)[0]


def polish(text):
    """In English replies, turn leftover Chinese punctuation (from separators such as 「、」) into ASCII."""
    if _language.get() != "en" or not isinstance(text, str):
        return text
    for wide, narrow in FULLWIDTH:
        text = text.replace(wide, narrow)
    text = re.sub(r"[ \t]{2,}", " ", re.sub(r" +([,.;:)\]])", r"\1", re.sub(r"\( +", "(", text)))
    return re.sub(r" +\n", "\n", text).strip()


def both(template, *args):
    """The sentence in every language, e.g. for comparing against text that may be in either."""
    with use("zh"):
        zh = T(template, *args)
    with use("en"):
        en = T(template, *args)
    return zh, en
