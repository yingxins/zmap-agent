#!/usr/bin/env python3
"""List every Chinese text that may be shown to the user: T("…") templates in the code, plus the label
tables whose values reach T() as arguments. Used by tests/test_zmap_i18n.py and when adding translations:

    python3 i18n/extract.py            # print templates that i18n/en.json does not translate yet
"""

import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CJK = re.compile(r"[㐀-鿿豈-﫿]")


def templates():
    found = {}
    for path in sorted(ROOT.glob("zmap_*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "T" and node.args
                    and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str)):
                found.setdefault(node.args[0].value, f"{path.name}:{node.lineno}")
    return found


def constant(path, name):
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return ast.literal_eval(node.value)
    raise KeyError(name)


def labels():
    """Values of module-level tables that are passed to T() as arguments or as variable templates."""
    sys.path.insert(0, str(ROOT))
    import zmap_metadata, zmap_query, zmap_router, zmap_vector  # noqa: E401

    texts = {}
    def add(value, where):
        if isinstance(value, str) and CJK.search(value):
            texts.setdefault(value.lstrip("!"), where)
    for value in zmap_query.UNIT.values(): add(value, "zmap_query.UNIT")
    for value in zmap_query.AGG_TEXT.values(): add(value, "zmap_query.AGG_TEXT")
    for value in zmap_router.TABLE.values(): add(value, "zmap_router.TABLE")
    for value in zmap_router.TASK_LABEL.values(): add(value, "zmap_router.TASK_LABEL")
    for value in zmap_router.SOURCE_LABEL.values(): add(value, "zmap_router.SOURCE_LABEL")
    add(zmap_router.SOURCE_QUESTION, "zmap_router.SOURCE_QUESTION")
    # zmap_portal needs pyarrow and zmap_dialog the registry; read their label constants from the source.
    for module, name in (("zmap_portal", "REFERENCE_SOURCE"), ("zmap_dialog", "WORKFLOWS")):
        value = constant(ROOT / f"{module}.py", name)
        for text in (value.values() if isinstance(value, dict) else [value]):
            add(text, f"{module}.{name}")
    for _, noun, _ in zmap_metadata.DIMENSION_TOTALS.values(): add(noun, "zmap_metadata.DIMENSION_TOTALS")
    for _, _, label in zmap_metadata.VAR_FLAGS: add(label, "zmap_metadata.VAR_FLAGS")
    for _, _, label in zmap_metadata.DISPERSION_ALIASES: add(label, "zmap_metadata.DISPERSION_ALIASES")
    for intent in zmap_vector.INTENTS.values(): add(intent.label, "zmap_vector.INTENTS")
    for text in constant(ROOT / "zmap_cards.py", "SHORT").values(): add(text, "zmap_cards.SHORT")
    for _, groups in constant(ROOT / "zmap_cards.py", "HELP_GROUPS"):
        for subgroup, _ in groups: add(subgroup, "zmap_cards.HELP_GROUPS")
    return texts


def everything():
    return {**labels(), **templates()}


if __name__ == "__main__":
    catalog_path = ROOT / "i18n" / "en.json"
    catalog = json.loads(catalog_path.read_text(encoding="utf-8")) if catalog_path.is_file() else {}
    texts = everything()
    missing = {k: v for k, v in texts.items() if k not in catalog}
    if "--json" in sys.argv:
        print(json.dumps(missing, ensure_ascii=False, indent=1))
    else:
        for key, where in missing.items():
            print(f"{where}\t{key!r}")
        print(f"# {len(texts)} texts, {len(missing)} without English", file=sys.stderr)
