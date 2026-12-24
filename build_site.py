"""Build the original-figure and tutorial-code catalog published on GitHub Pages."""
from html import escape as esc
import json
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit

from build_cns import build as build_cns, favorite

ROOT = Path(__file__).resolve().parent
DOCS = ROOT / "docs"
REPO = "https://github.com/Haao-sys/scidraw-reproduction-archive"
FORK = "https://github.com/Haao-sys/scidraw-gallery"
ORIGINAL = "https://scidraw.msttnote.cn/"
PIN = "e54a5386c6ad58ac071016571c5b2b060d5b4ef2"
ARCHIVE_DOWNLOAD = f"{FORK}/archive/{PIN}.zip"

SOURCE_LABELS = {"direct": "对应本图代码", "shared": "同篇教程代码", "no-archive": "暂无归档代码"}


def source_status(tutorial):
    if not tutorial["blocks"]:
        return "no-archive"
    if tutorial.get("variant_note"):
        return "shared"
    if tutorial.get("variant_blocks") or tutorial.get("images_in_article", 0) == 1:
        return "direct"
    return "shared"


def languages(tutorial):
    return sorted({item["language"].lower() for item in tutorial["blocks"]})


def html(title, description, prefix, content, script=None, *, section="scidraw"):
    js = f'<script src="{prefix}{script}?v=panels2" defer></script>' if script else ""
    if section=="cns":
        credit="CNS 模板来自 Haao-sys 的既有复现库。"
        sources=f'<a href="{prefix}index.html">SciDraw 原图与源码</a><a href="{REPO}">本站仓库</a>'
    else:
        credit="原图和教程来自 MsTt 笔记与 SciDraw。归档由 Avi7ii 整理。"
        sources=f'<a href="{ORIGINAL}">SciDraw 原站</a><a href="{FORK}">归档副本</a><a href="{FORK}/blob/{PIN}/LICENSE">归档许可证</a><a href="{REPO}">本站仓库</a>'
    return f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="{esc(description)}">
<title>{esc(title)}</title>
<link rel="stylesheet" href="{prefix}site.css?v=panels2">
<script src="{prefix}reference-images.js" defer></script>
<script src="{prefix}saved.js" defer></script>
{js}
</head>
<body>
<a class="skip" href="#main">跳至内容</a>
<header class="top"><div class="frame top-inner">
<a class="wordmark" href="{prefix}index.html">科研绘图<span>档案</span></a>
<nav aria-label="主导航"><a href="{prefix}index.html#catalog">SciDraw</a><a href="{prefix}cns/index.html">CNS 分图</a><a href="{REPO}">本站仓库</a></nav>
</div></header>
<main id="main" class="frame">{content}</main>
<footer class="frame footer">
<span>{credit}</span>
<nav aria-label="资料来源">{sources}</nav></footer>
</body>
</html>
"""


def github(path):
    return REPO + "/blob/main/" + quote(path, safe="/")


def options(values):
    return "".join(f'<option value="{esc(x)}">{esc(x)}</option>' for x in values)


def original_picture(d, *, eager=False):
    url = esc(d["image_url"])
    label = esc(f"SciDraw 原图 · {d['title']}")
    w,h = d["canvas_px"]
    attrs = 'fetchpriority="high"' if eager else 'loading="lazy" decoding="async"'
    return (f'<img class="reference-image" src="{url}" width="{w}" height="{h}" alt="{label}" {attrs}>'
            '<span class="reference-unavailable" hidden>原图暂不可预览</span>')


def card(d):
    key,caption,category = d["case"],d["title"],d["category"]
    tutorial = d["tutorial_code"]
    status = source_status(tutorial)
    langs = languages(tutorial)
    badges = " / ".join(x.upper() for x in langs)
    status_label = SOURCE_LABELS[status]
    search = " ".join([key, str(int(key)), caption, category, d["template"], badges, status_label]).lower()
    return f"""<li class="entry" data-key="{key}" data-query="{esc(search)}" data-category="{esc(category)}" data-language="{' '.join(langs)}" data-source="{status}">
<a href="cases/{key}/index.html" class="tile">
<div class="tile-plot">{original_picture(d)}</div>
<div class="tile-meta"><span class="number">{key}</span><span>{esc(category)}</span><span class="tile-status">{esc(badges or status_label)}</span></div>
<h3>{esc(caption)}</h3></a>
<nav class="tile-links" aria-label="{key} 的来源">
<a class="tile-reference" href="{esc(d['image_url'])}" target="_blank" rel="noopener noreferrer">原站原图 <span aria-hidden="true">↗</span></a>
<a href="cases/{key}/index.html#tutorial">{esc(status_label)}</a>{favorite("scidraw-"+key)}
</nav>
</li>"""


def index(cases):
    categories = list(dict.fromkeys(x["category"] for x in cases))
    cards = "\n".join(map(card, cases))
    count = len(cases)
    archived = sum(bool(d["tutorial_code"]["blocks"]) for d in cases)
    hero = next(d for d in cases if d["case"] == "007")
    content = f"""<section class="intro" aria-labelledby="title">
<div><h1 id="title">SciDraw<br>原图与源码</h1>
<p>查找 {count} 张 SciDraw 原图。{archived} 个案例关联作者教程代码，可在站内查看、复制和下载。</p>
<nav aria-label="快速入口"><a class="button" href="#catalog">浏览原图 <span aria-hidden="true">↓</span></a><a class="text-link" href="cns/index.html">CNS 分图模板 <span aria-hidden="true">→</span></a><a class="text-link" href="{ARCHIVE_DOWNLOAD}">下载 SciDraw 归档 <span aria-hidden="true">↗</span></a></nav>
</div><a href="cases/007/index.html" class="featured">
<div class="featured-picture">{original_picture(hero,eager=True)}</div>
<span><b class="number">007</b> 基础云雨图 · SciDraw 原图 <span aria-hidden="true">↗</span></span>
</a></section>
<section id="catalog" aria-labelledby="catalog-title" class="catalog">
<div class="catalog-heading"><h2 id="catalog-title">原图目录</h2><p id="visible-count" aria-live="polite">{count} 个案例</p></div>
<form class="filters" role="search" aria-label="搜索图表" autocomplete="off">
<label>搜索<input id="query" type="search" placeholder="例如 007、UMAP、火山图"></label>
<label>图型<select id="category"><option value="">全部图型</option>{options(categories)}</select></label>
<label>语言<select id="language"><option value="">全部语言</option><option value="r">R</option><option value="python">Python</option></select></label>
<label>源码<select id="source"><option value="">全部来源</option><option value="archive">有归档代码</option><option value="direct">对应本图代码</option><option value="shared">同篇教程代码</option><option value="no-archive">暂无归档代码</option></select></label>
</form>
<div class="catalog-bar"><button type="button" id="saved-only" aria-pressed="false">只看收藏</button>
<button class="reset" type="button" id="reset">清除筛选</button>
<a id="other-library" href="cns/index.html#catalog">在 CNS 分图中查找 ↗</a></div>
<p id="empty" hidden>没有匹配的案例。试试减少关键词或清除筛选。</p>
<ul class="entries" id="entries">{cards}</ul>
</section>"""
    return html("SciDraw 原图与源码", "172 张 SciDraw 原图和作者 R、Python 教程代码索引。", "", content, "catalog.js")


def code_choices(tutorial):
    whole = [{**item, "label":f'整篇 {item["language"].upper()} 脚本'} for item in tutorial["combined"]]
    paired, other = [], []
    matched = set(tutorial.get("variant_blocks", []))
    for item in tutorial["blocks"]:
        title = f'{item["index"]:02d} · {item["language"].upper()}'
        if item.get("note"):
            title += " · 归档文本待核对"
        bucket = paired if item["index"] in matched else other
        bucket.append({**item,"label":title})
    sources = []
    if paired:
        sources.append(("对应本图的代码段",paired))
    if whole:
        sources.append(("整篇教程脚本",whole))
    if other:
        sources.append(("其他代码段" if paired else "教程代码段",other))
    return sources


def code_option(item):
    url=esc(item["raw"])
    github_url=esc(item["github"])
    filename=esc(unquote(Path(urlsplit(item["raw"]).path).name))
    return f'<option value="{url}" data-file="{github_url}" data-name="{filename}">{esc(item["label"])}</option>'


def source_panel(d):
    t = d["tutorial_code"]
    kind = source_status(t)
    description = f'<p class="source-note">{esc(t["variant_note"])}</p>' if t.get("variant_note") else ""
    if kind == "no-archive":
        return ('<section class="detail-block" id="tutorial"><h2>作者教程代码</h2>'
                '<p>公开归档暂无此图的代码。原图和原教程链接仍可从本页打开。</p></section>')
    if t.get("images_in_article",0)>1 and not t.get("variant_note"):
        tail = "下拉列表已标出对应本图的代码段。" if t.get("variant_blocks") else "多个变体共享这篇教程的代码。"
        description += f'<p class="source-note">同篇教程包含 {t["images_in_article"]} 张图。{tail}</p>'
    inputs = d.get("tutorial_input_files", [])
    if inputs:
        filenames = " ".join(f"<code>{esc(name)}</code>" for name in inputs)
        description += f'<p class="source-note">脚本读取 {filenames}，原输入表未随归档提供。</p>'
    choices = code_choices(t)
    first = choices[0][1][0]
    groups = "".join(f'<optgroup label="{esc(label)}">{"".join(map(code_option,items))}</optgroup>'
                     for label,items in choices)
    return f"""<section class="detail-block" id="tutorial" aria-labelledby="code-title">
<h2 id="code-title">作者教程代码</h2>{description}
<div class="source-code" id="source-code">
<div class="code-actions"><label>选择脚本或代码段<select id="code-choice">{groups}</select></label>
<button id="code-copy" class="button secondary" type="button" disabled>复制代码</button>
<button id="code-download" class="button secondary" type="button" disabled>下载源文件</button>
<a href="{esc(first['github'])}" id="code-file">GitHub 原文件 ↗</a></div>
<p id="code-status" aria-live="polite"></p><pre id="code-text" tabindex="0" aria-label="作者教程代码"></pre>
</div>
</section>"""


def detail(d):
    key,caption=d["case"],d["title"]
    w,h=d["canvas_px"]
    t=d["tutorial_code"]
    status=SOURCE_LABELS[source_status(t)]
    reference=esc(d["image_url"])
    original_link=f'<a href="{reference}" target="_blank" rel="noopener noreferrer">打开原图 ↗</a>'
    tutorial_link=f'<a href="{esc(t["url"])}">公众号教程 ↗</a>' if t["url"] else ""
    archive_link=f'<a href="{FORK}/tree/{PIN}/code">归档源码 ↗</a>' if t["blocks"] else ""
    article=f'<h3>教程</h3><p>{esc(t["article_title"])}</p>' if t.get("article_title") else ""
    action = '<a class="button jump-code" href="#tutorial">查看作者教程代码 <span aria-hidden="true">↓</span></a>' if t["blocks"] else ""
    info=f"""<div class="crumb"><a href="../../index.html#catalog">原图目录</a> / {esc(d['category'])} / <span class="number">{key}</span></div>
<header class="case-head"><p><span class="number">{key}</span> {esc(d['category'])} / {status}</p><h1>{esc(caption)}</h1></header>
<div class="case-layout"><figure class="case-figure reference-figure">
<a class="reference-frame" href="{reference}" target="_blank" rel="noopener noreferrer">{original_picture(d,eager=True)}</a>
<figcaption><span>SciDraw 原图 · {w} × {h} px</span><nav>{original_link}</nav></figcaption>
</figure><aside class="case-aside" aria-label="图表来源">
<h2>原图与教程</h2>
<p>来源为 MsTt 笔记与 SciDraw。</p>
{article}
<nav>{tutorial_link}{archive_link}{favorite("scidraw-"+key)}</nav>
{action}
</aside></div>
{source_panel(d)}"""
    return html(f"{key} · {caption} · SciDraw 原图与源码",f"{caption}的 SciDraw 原图与作者教程代码。","../../",info,
                "code-view.js" if t["blocks"] else None)


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content,encoding="utf-8",newline="\n")


def main():
    cases=json.loads((DOCS/"catalog.json").read_text(encoding="utf-8"))
    write(DOCS/"index.html",index(cases))
    for d in cases:
        write(DOCS/"cases"/d["case"]/"index.html",detail(d))
    build_cns(DOCS/"cns",html,write)


if __name__ == "__main__":
    main()
