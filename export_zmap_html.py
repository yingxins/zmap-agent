"""Export a public ZMAP gene result as a standalone interactive Plotly page."""
import argparse
from html import escape
import json
from pathlib import Path
import re

from zmap_dialog import summarize_assay
from zmap_portal import atomic_write, query

HERE = Path(__file__).resolve().parent


def script(name):
    contents = (HERE / name).read_text(encoding="utf-8")
    return re.sub(r"</script", lambda match: "<\\/" + match[0][2:], contents, flags=re.I)


def export(gene, path):
    result = query(gene, include_umap=True)
    summary, plots = summarize_assay(result)
    symbol = escape(result["gene"]["gene_symbol"])
    notes = {key: result[key] for key in ("portal_reference", "gene_track", "official_dotplot")}
    data = json.dumps(list(plots.values()), ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    css = (HERE / "visualizations.css").read_text(encoding="utf-8")
    source = escape(notes["portal_reference"]["portal_url"], quote=True)
    page = f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{symbol} · ZMAP 表达图谱</title>
<style>
* {{ box-sizing:border-box; }}
body {{ margin:0; background:#f3f8f8; color:#173445; font:16px/1.55 system-ui,sans-serif; }}
main {{ max-width:1050px; margin:38px auto; padding:0 22px 28px; }}
h1 {{ margin:0; font-size:32px; letter-spacing:-.04em; }}
header p {{ margin:4px 0 18px; color:#536c78; }}
footer {{ margin-top:16px; color:#536c78; font-size:13px; }}
a {{ color:#176453; }}
summary {{ cursor:pointer; margin-top:8px; }}
pre {{ white-space:pre-wrap; overflow-wrap:anywhere; }}
{css}
</style>
</head>
<body>
<main>
<header>
  <h1>{symbol} 在 ZMAP 中的表达</h1>
  <p>{escape(summary["message"])}</p>
</header>
<section id="explorer" aria-label="交互图"></section>
<footer>
  <p>官网气泡图需联网加载。</p>
  <p><a href="{source}" target="_blank" rel="noopener noreferrer">打开原版 ZMAP 2D Portal</a></p>
  <details><summary>数据来源和快照</summary><pre>{escape(json.dumps(notes, ensure_ascii=False, indent=2))}</pre></details>
</footer>
</main>
<script type="application/json" id="plot-data">{data}</script>
<script>{script('plotly-strict.min.js')}</script>
<script>{script('visualizations.js')}</script>
<script>ZmapPlots.mount(document.getElementById('explorer'), JSON.parse(document.getElementById('plot-data').textContent));</script>
</body>
</html>
"""
    atomic_write(path, page.encode("utf-8"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gene")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    export(args.gene, args.output)
