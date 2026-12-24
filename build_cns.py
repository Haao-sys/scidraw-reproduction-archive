"""Static CNS gallery and panel readers. Also works directly from the local filesystem."""
from base64 import b64encode
from hashlib import sha256
from html import escape as esc
import csv
import io
import json
from urllib.parse import quote

from panel_specs import panels, KEYS, NOTES
from split_panels import script


def ready(s):
    return "需补输入" if s["inputs"] else "包内示例"


def pack_zip(p):
    return "downloads/"+p["key"]+"-panels.zip"


def favorite(name):
    return f'<button class="star" type="button" data-save="{esc(name)}" aria-pressed="false">☆ 收藏</button>'


def item(p,s,at_root=True):
    key=p["key"]
    k=s["id"]
    url=(key+"/" if at_root else "")
    panel_url=f'{url}panel-{k}.html'
    media=f'{url}panels/{k}'
    fn=" ".join(r["file"]+" "+r["name"] for r in s["refs"])
    terms=" ".join([p['title'],key,"Panel "+k,s["title"],s["kind"],s["terms"],s["edit"],fn,*s["inputs"]]).lower()
    return f"""<li class="entry panel-entry" data-query="{esc(terms)}" data-project="{key}" data-category="{s["kind"]}" data-source="{'inputs' if s['inputs'] else 'included'}">
<a class="tile" href="{panel_url}">
<div class="tile-plot"><img src="{media}.thumb.png" alt="{esc(s['title'])} · Panel {k}" loading="lazy" decoding="async"></div>
<div class="tile-meta"><b class="number">Panel {k}</b><span>{esc(p["title"])}</span></div>
<h3>{esc(s["title"])}</h3></a>
<div class="tile-links"><a href="{panel_url}">图与代码</a><a href="{media}.pdf" download="{key}-{k}.pdf">PDF</a><span class="availability">{ready(s)}</span>{favorite(key+"-"+k)}</div></li>"""


def collection(catalog, groups):
    projects=catalog["projects"]
    cards=[]
    featured=[("brain_cell_figure_aesthetic","B"),("myt1l_neuron_figure_aesthetic","E"),
              ("fabp7_organoid_figure","C"),("singlecell_style","c"),("zbtb10_figure_aesthetic","B"),
              ("cns_figure_aesthetic","D"),("atf4_figure_aesthetic","k"),("adipose_figure_aesthetic","b"),
              ("h3k36me3_figure_aesthetic","g"),("myt1l_figure_aesthetic","G"),("clustered_heatmap_aesthetic","B1")]
    links=[]
    kinds=set()
    opts=[]
    for p in projects:
        key=p["key"]
        name=esc(p["title"])
        data=groups[key]["items"]
        opts.append(f'<option value="{key}">{name}</option>')
        for s in data:
            kinds.add(s["kind"])
            tag=(key,s["id"])
            cards.append((featured.index(tag) if tag in featured else len(featured), item(p,s)))
        links.append(f"""<li><a href="{key}/index.html">{name}</a><span>{len(data)} 个分图</span><a href="{pack_zip(p)}" download>下载 ZIP</a></li>""")
    options="".join(f'<option>{esc(k)}</option>' for k in sorted(kinds))
    cards=[markup for _,markup in sorted(cards,key=lambda v:v[0])]
    count=len(cards)
    return f"""<header class="gallery-head">
<div><h1>CNS 分图模板</h1><p>{len(projects)} 套图 · {count} 个分图 · {len(kinds)} 种图型</p></div>
<nav><a href="#bundles">按套下载</a><a href="panels.tsv" download>分图索引 TSV</a><a href="files/{catalog["style_notes"]["name"]}" download>绘图说明</a></nav>
</header>
<section id="catalog" class="catalog panel-gallery" aria-label="分图目录">
<form class="filters" role="search" autocomplete="off">
<label>搜索分图<input type="search" id="query" placeholder="如 MYT1L、GO、拟时序、UMAP"></label>
<label>图型<select id="category"><option value="">全部图型</option>{options}</select></label>
<label>模板<select id="project"><option value="">全部模板</option>{"".join(opts)}</select></label>
<label>运行条件<select id="source"><option value="">全部分图</option><option value="included">包内自带示例</option><option value="inputs">需补充输入</option></select></label>
</form>
<div class="catalog-bar"><p id="visible-count" aria-live="polite">{count} 个分图</p>
<button type="button" id="saved-only" aria-pressed="false">只看收藏</button><button id="reset" type="button" class="reset">清除筛选</button>
<a id="other-library" href="../index.html#catalog">在 SciDraw 中查找 ↗</a></div>
<p class="gallery-note">点击分图查看对应脚本、原函数及输入要求。图中数据和统计标注仅作版式示例。</p>
<p id="empty" hidden>没有匹配的分图。试试减少关键词或清除筛选。</p>
<ul class="entries" id="entries">{"".join(cards)}</ul></section>
<section class="detail-block" id="bundles"><h2>按套下载</h2>
<p>每套 ZIP 含分图脚本、整图源码与配置。需要补充的输入已逐图列出。</p>
<ul class="bundle-list">{"".join(links)}</ul></section>"""


def payload(files):
    data=json.dumps({k:b64encode(b).decode("ascii") for k,b in files.items()},separators=(",",":"))
    return f'<script type="application/json" id="local-code-files">{data}</script>'


def reader(options, files, first, panel=False):
    label="分图脚本与原函数" if panel else "整套模板源文件"
    return f"""<div class="source-code" id="source-code">
<div class="code-actions"><label>{label}<select id="code-choice">{options}</select></label>
<button id="code-copy" class="button secondary" type="button" disabled>复制代码</button>
<button id="code-download" class="button secondary" type="button" disabled>下载代码</button>
<a href="{first}" id="code-file" target="_blank" rel="noopener">打开文件 ↗</a>
<button type="button" id="wrap-code" aria-pressed="true">自动换行</button></div>
<p id="code-status" aria-live="polite"></p><pre id="code-text" tabindex="0" aria-label="代码内容"></pre>
{payload(files)}</div>"""


def original_option(p,f, label=None, ref=None):
    name=f['name']
    path=f'../files/{p["key"]}/{quote(name,safe="")}'
    lines=f' data-start="{ref["start"]}" data-end="{ref["end"]}" data-function="{ref["name"]}"' if ref else ""
    return f'<option value="{path}" data-file="{path}" data-name="{esc(name)}" data-encoding="{f["encoding"]}"{lines}>{esc(label or name)}</option>'


def project_page(p,group,raw):
    key=p["key"]
    urls=''.join(original_option(p,f) for f in p["files"])
    first=f'../files/{key}/{quote(p["entry"],safe="")}'
    items="".join(item(p,s,False) for s in group["items"])
    return f"""<div class="crumb"><a href="../index.html">CNS 分图模板</a> / {esc(p["title"])}</div>
<header class="case-head cns-head">
<h1>{esc(p["title"])}</h1>
<p>{esc(p["description"])}{esc(group["note"])}</p>
<nav><a class="button" href="../{pack_zip(p)}" download>下载整套分图 ZIP</a>
<a class="text-link" href="#tutorial">查看整图源码</a>
<a class="text-link" href="../{p['archive']}" download>仅下载原代码</a></nav>
</header>
<section class="catalog"><h2>{len(group["items"])} 个分图</h2><ul class="entries pack-entries">{items}</ul></section>
<section class="detail-block" id="tutorial" aria-labelledby="template-files">
<h2 id="template-files">整图源码与配置</h2>
<p>入口 <code>{esc(p["entry"])}</code> · {p["code_count"]} 个原脚本。数据表和参考图请按模板说明准备。</p>
{reader(urls,raw,first)}</section>"""


def panel_page(p,group,s,raw,code):
    key=p["key"]
    k=s["id"]
    name=esc(p["title"])
    title=esc(s["title"])
    file=f"export_{k}.py"
    path="panels/"+file
    nav="".join(f"""<a href="panel-{x['id']}.html" title="{esc(x["title"])}" {'aria-current="page"' if x['id']==k else ''}>{x['id']}</a>""" for x in group["items"])
    options=[f'<option value="{path}" data-file="{path}" data-name="{file}">分图脚本 · {file}</option>']
    local={file:code}
    meta={f["name"]:f for f in p["files"]}
    for ref in s["refs"]:
        n=ref["file"]
        local[n]=raw[n]
        options.append(original_option(p,meta[n],f'原函数 · {ref["name"]} · L{ref["start"]}–{ref["end"]}',ref))
    for n in list(local)[1:]:
        options.append(original_option(p,meta[n],"原文件 · "+n))
    first=s["refs"][0]
    inputs="、".join(f'<code>{esc(x)}</code>' for x in s["inputs"])
    if inputs:
        needs=f"解压后补充 {inputs}。"
    else:
        needs="解压后可使用包内示例。"
    w,h=s["px"]
    return f"""<div class="crumb"><a href="../index.html">CNS 分图模板</a> / <a href="index.html">{name}</a> / Panel {k}</div>
<header class="panel-head">
<h1><span class="number">{k}</span> {title}</h1>
<nav class="panel-nav" aria-label="本套分图">{nav}</nav></header>
<div class="panel-layout">
<div class="panel-left">
<figure class="case-figure">
<a href="panels/{k}.png" target="_blank" rel="noopener" title="打开大图"><img src="panels/{k}.png" width="{w}" height="{h}" alt="{title} · Panel {k}"></a>
<figcaption><span>{esc(s["kind"])} · {w} × {h} px</span><nav>
<a href="panels/{k}.png" download="{key}-{k}.png">下载 PNG</a>
<a href="panels/{k}.pdf" download="{key}-{k}.pdf">PDF</a>{favorite(key+"-"+k)}</nav></figcaption>
</figure>
<section class="run-info"><h2>替换数据</h2>
<p>{esc(s["edit"])}。</p>
<p class="subtle">{esc(group["note"])}{esc(s["adjustment"])}仅供版式参考。</p>
<h2>运行分图</h2><p>{needs}分图脚本依赖同目录的模板文件，请在解压后的副本中运行。</p>
<pre class="cmd">python -m pip install -r requirements-panels.txt
python {file}</pre>
<nav><a class="button" href="../{pack_zip(p)}" download>下载整套分图 ZIP</a>
<a href="index.html#tutorial">整图源码与配置</a></nav></section></div>
<section id="tutorial" class="panel-code" aria-label="对应脚本">
{reader("".join(options),local,path,True)}
<p class="source-hint">源自 <code>{first['file']}</code> 的 <code>{first['name']}()</code>。下拉可对照原函数和完整源文件。</p>
</section></div>"""


def build(source,html,write):
    catalog=json.loads((source/"catalog.json").read_text(encoding="utf-8"))
    groups={}
    table=io.StringIO()
    rows=csv.writer(table,delimiter="\t",lineterminator="\n")
    rows.writerow(["模板","分图","标题","图型","运行条件","需补充输入","替换内容","来源","链接"])
    for p in catalog["projects"]:
        key=p["key"]
        folder=source/key
        media=folder/"panels"
        group=json.loads((media/"index.json").read_text(encoding="utf-8"))
        groups[key]=group
        raw={f["name"]:(source/"files"/key/f["name"]).read_bytes() for f in p["files"]}
        assert all(sha256(raw[f["name"]]).hexdigest()==f["sha256"] for f in p["files"])
        i=KEYS.index(key)
        assert group["note"]==NOTES[i]
        for s,model in zip(group["items"],panels(i),strict=True):
            code=script(i,model).encode()
            assert all(s[n]==v for n,v in model.items())
            k=s["id"]
            for n,digest in s["sha256"].items():
                if sha256((media/n).read_bytes()).hexdigest()!=digest:
                    raise ValueError("Media mismatch "+n)
            assert code==(media/f"export_{k}.py").read_bytes()
            rel=f"panel-{k}.html"
            page=panel_page(p,group,s,raw,code)
            write(folder/rel,html(f'{s["title"]} · Panel {k} · {p["title"]}',s["edit"],"../../",page,"code-view.js",section="cns"))
            ref=s["refs"][0]
            rows.writerow([p["title"],k,s["title"],s["kind"],ready(s)," ".join(s["inputs"]),s["edit"],
                           f'{ref["file"]} L{ref["start"]}–{ref["end"]}',
                           f"https://haao-sys.github.io/scidraw-reproduction-archive/cns/{key}/{rel}"])
        write(folder/"index.html", html(p["title"]+" · CNS 分图模板",p["description"],"../../",
                                       project_page(p,group,raw),"code-view.js",section="cns"))
    write(source/"panels.tsv","\ufeff"+table.getvalue())
    write(source/"index.html",html("CNS 分图模板 · 科研绘图档案","查找分图、绘图脚本、原函数与输入要求。",
                                   "../",collection(catalog,groups),"catalog.js",section="cns"))
