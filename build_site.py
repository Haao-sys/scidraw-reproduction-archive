"""Build the GitHub Pages archive from the published SciDraw case catalog."""
from html import escape as esc
import json
from pathlib import Path
import re
from urllib.parse import quote

ROOT = Path(__file__).resolve().parent
DOCS = ROOT / "docs"
REPO = "https://github.com/Haao-sys/scidraw-reproduction-archive"
FORK = "https://github.com/Haao-sys/scidraw-gallery"
ORIGINAL = "https://scidraw.msttnote.cn/"


def html(title, description, prefix, content, script=None):
    js = f'<script src="{prefix}{script}" defer></script>' if script else ""
    return f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="{esc(description)}">
<title>{esc(title)}</title>
<link rel="stylesheet" href="{prefix}site.css">
{js}
</head>
<body>
<a class="skip" href="#main">跳至内容</a>
<header class="top"><div class="frame top-inner">
<a class="wordmark" href="{prefix}index.html">SciDraw <span>复刻档案</span></a>
<nav aria-label="主导航"><a href="{prefix}index.html#catalog">案例目录</a><a href="{REPO}">GitHub</a></nav>
</div></header>
<main id="main" class="frame">{content}</main>
<footer class="frame footer"><span>图表来源与教程版权归 MsTt 笔记及原作者所有。</span><nav aria-label="资料来源"><a href="{ORIGINAL}">SciDraw 原站</a><a href="{FORK}">上游归档副本</a><a href="{prefix}calibration.tsv">逐图校正清单</a></nav></footer>
</body>
</html>
"""


def github(path):
    return REPO + "/blob/main/" + quote(path, safe="/")


def options(values):
    return "".join(f'<option value="{esc(x)}">{esc(x)}</option>' for x in values)


def preview_status(case):
    if case.get("reference_layout_checked"):
        return "原图版式校准"
    if case["preview_level"] == "专用版式":
        return "专用模拟重绘"
    return "逐图校正"


def card(d):
    key = d["case"]
    caption = d["title"]
    category = d["category"]
    w,h = d["canvas_px"]
    t = d["tutorial_code"]
    status = preview_status(d)
    has = "archive" if t["blocks"] else "no-archive"
    search = " ".join([key, str(int(key)), caption, category, d["template"], status]).lower()
    return f"""<li class="entry" data-key="{key}" data-query="{esc(search)}" data-category="{esc(category)}" data-level="{esc(status)}" data-source="{has}">
<a href="cases/{key}/" class="tile">
<div class="tile-plot"><img src="samples/{key}.png" width="{w}" height="{h}" alt="{esc(caption+'的模拟数据预览')}" loading="lazy" decoding="async"></div>
<div class="tile-meta"><span class="number">{key}</span><span>{esc(category)}</span><span class="tile-status">{status}</span></div>
<h3>{esc(caption)}</h3></a>
<a class="tile-reference" href="{esc(d["image_url"])}" target="_blank" rel="noopener noreferrer">原站原图 <span aria-hidden="true">↗</span></a>
</li>"""


def index(cases):
    categories = list(dict.fromkeys(x["category"] for x in cases))
    cards = "\n".join(map(card, cases))
    count = len(cases)
    preview_options = options(dict.fromkeys(map(preview_status, cases)))
    content = f"""<section class="intro" aria-labelledby="title">
<div><h1 id="title">科研绘图<br>复刻档案</h1>
<p>按 SciDraw 原站编号查找原图和教程。本站样图由独立的 Python 脚本使用模拟数据生成。</p>
<nav aria-label="快速入口"><a class="button" href="#catalog">浏览 {count} 个案例 <span aria-hidden="true">↓</span></a><a class="text-link" href="{FORK}">上游代码归档 <span aria-hidden="true">↗</span></a></nav>
</div><a href="cases/007/" class="featured">
<div><img src="samples/007.png" width="800" height="600" alt="007 云雨图，由四组模拟数据的小提琴图、箱线与散点组成" fetchpriority="high"></div>
<span><b class="number">007</b> 原图版式校准 · 模拟数据 <span aria-hidden="true">↗</span></span>
</a></section>
<section id="catalog" aria-labelledby="catalog-title" class="catalog">
<div class="catalog-heading"><h2 id="catalog-title">案例目录</h2><p id="visible-count" aria-live="polite">{count} 个案例</p></div>
<form class="filters" role="search" aria-label="搜索图表" autocomplete="off">
<label>搜索<input id="query" type="search" placeholder="例如 007、UMAP、火山图"></label>
<label>图型<select id="category"><option value="">全部图型</option>{options(categories)}</select></label>
<label>样图状态<select id="level"><option value="">全部状态</option>{preview_options}</select></label>
<label>源码<select id="source"><option value="">全部来源</option><option value="archive">有教程归档</option><option value="no-archive">无教程归档</option></select></label>
</form>
<p id="empty" hidden>没有匹配的案例。<button class="reset" type="button" id="reset">清除筛选</button></p>
<ul class="entries" id="entries">{cards}</ul>
</section>"""
    return html("科研绘图复刻档案 · SciDraw", "172 张科研绘图样图、可运行源码和 SciDraw 来源索引。", "", content, "catalog.js")


def source_panel(d):
    t = d["tutorial_code"]
    links = [f'<a href="{esc(d["image_url"])}">SciDraw 原图 ↗</a>']
    if t["url"]:
        links.append(f'<a href="{esc(t["url"])}">公众号教程 ↗</a>')
    if t["blocks"]:
        links.append(f'<a href="{FORK}">完整代码归档 ↗</a>')
    opening = '<section class="detail-block" id="tutorial"><h2>原图与教程</h2><nav class="source-links">'+"".join(links)+"</nav>"
    if not t["blocks"]:
        return opening+'<p>公开归档中无可用教程代码。本案例提供按原图布局编写的 Python 例程。</p></section>'
    note = f'<p>{esc(t["variant_note"])}</p>' if t["variant_note"] else ""
    if d.get("tutorial_input_files"):
        filenames = " ".join(f"<code>{esc(file)}</code>" for file in d["tutorial_input_files"])
        note += f"<p>教程脚本读取的输入文件为 {filenames}。这些输入表未随归档提供。</p>"
    note += "<p>下方为上游教程代码。本站的 PNG 和 PDF 由本地 Python 例程生成。</p>"
    if t["images_in_article"] > 1:
        note += f'<p>本教程关联 {t["images_in_article"]} 张图。'
        if t["variant_blocks"]:
            note += "已定位的区段在代码列表中标记为对应本图。"
        note += "</p>"
    choices = []
    sources = [{**r, "label":f'整篇 {r["language"].upper()} 代码'} for r in t["combined"]]
    for b in t["blocks"]:
        label=f'{b["index"]:02d} · {b["language"].upper()}'
        if b["index"] in t["variant_blocks"]:
            label+=" · 对应本图"
        if b.get("note"):
            label+=" · 归档文本待核对"
        sources.append({**b,"label":label})
    for item in sources:
        choices.append(f'<option value="{esc(item["raw"])}" data-file="{esc(item["github"])}">{esc(item["label"])}</option>')
    direct = f'<a href="{esc(sources[0]["github"])}" id="code-file">在 GitHub 查看 ↗</a>'
    return opening+note+f"""<details class="source-code" id="source-code">
<summary>查看教程代码</summary>
<div class="code-actions"><label>代码段<select id="code-choice">{''.join(choices)}</select></label>
<button id="code-copy" class="button secondary" type="button" disabled>复制代码</button>{direct}</div>
<p id="code-status" aria-live="polite"></p><pre id="code-text" tabindex="0" aria-label="教程代码"></pre>
</details></section>"""


def field_line(name,fields):
    columns = " ".join(f"<code>{esc(col)}</code>" for col in fields)
    return f'<div class="field-line"><dt>{esc(name)}</dt><dd>{columns}</dd></div>'


def detail(d):
    key = d["case"]
    caption = d["title"]
    w,h = d["canvas_px"]
    t = d["tutorial_code"]
    path = d["local_implementation"]
    status = preview_status(d)
    reference = esc(d["image_url"])
    note = d.get("reconstruction_notes","")
    residual = f"<p>{esc(note)}</p>" if note else ""
    fields = field_line("主表", d["input_columns"])
    fields += "".join(field_line(name, cols) for name,cols in d["auxiliary"].items())
    palette = re.findall(r"#[0-9A-Fa-f]{8}(?![0-9A-Fa-f])|#[0-9A-Fa-f]{6}(?![0-9A-Fa-f])",d["colors"])
    swatches = "".join(f'<span style="--swatch:{color}"><i aria-hidden="true"></i>{color}</span>' for color in dict.fromkeys(palette))
    colors = f'<h3>原站配色</h3><div class="swatches">{swatches}</div>' if swatches else ""
    info = f"""<div class="crumb"><a href="../../index.html#catalog">案例目录</a> / {esc(d['category'])} / <span class="number">{key}</span></div>
<header class="case-head"><p><span class="number">{key}</span> {esc(d['category'])} / {status}</p><h1>{esc(caption)}</h1></header>
<div class="case-layout"><figure class="case-figure">
<img src="../../samples/{key}.png" width="{w}" height="{h}" alt="{esc(caption+'的本地模拟样图')}" fetchpriority="high">
<figcaption><span>本站模拟样图 · {w} × {h} px</span><nav><a href="{reference}" target="_blank" rel="noopener noreferrer">打开原图 ↗</a><a href="../../samples/{key}.png">PNG</a><a href="../../samples/{key}.pdf">PDF</a></nav></figcaption>
</figure><aside class="case-aside" aria-label="案例规格">
<h2>本地复现</h2><p>{esc(d['layout'])}</p>{residual}
<nav><a href="{github(f'案例/{key}/复现.py')}">运行入口 ↗</a><a href="{github(path)}">绘图实现 ↗</a></nav>
<h3>数据字段</h3><dl class="fields">{fields}</dl>{colors}
</aside></div>
{source_panel(d)}
<section class="detail-block"><h2>运行样图</h2><p>进入已克隆的仓库，运行下列命令。PNG 和 PDF 会写入「输出」目录。</p>
<pre class="terminal"><code>python -m pip install -r requirements.txt
python 复现.py {key}
python 复现.py {key} --export-inputs 示例输入/{key}</code></pre><a href="{REPO}#本地运行">替换输入表 ↗</a></section>"""
    return html(f"{key} · {caption} · SciDraw 复刻档案", f"{caption}的复刻样图、数据字段和教程代码索引。", "../../", info, "code-view.js" if t["blocks"] else None)


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8", newline="\n")


def main():
    cases = json.loads((DOCS / "catalog.json").read_text(encoding="utf-8"))
    write(DOCS / "index.html", index(cases))
    for d in cases:
        write(DOCS / "cases" / d["case"] / "index.html", detail(d))


if __name__ == "__main__":
    main()
