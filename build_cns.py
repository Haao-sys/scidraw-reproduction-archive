"""Render the CNS template collection beside the SciDraw archive."""
from base64 import b64encode
from html import escape as esc
import json
from urllib.parse import quote


def collection(catalog):
    projects=catalog["projects"]
    notes=catalog["style_notes"]["name"]
    cards=[]
    for p in projects:
        key=quote(p["key"],safe="")
        name=esc(p["title"])
        cards.append(f"""<li class="cns-card">
<h3><a href="{key}/index.html">{name}</a></h3>
<p>{esc(p["description"])}</p>
<p class="cns-meta"><code>{esc(p["entry"])}</code> · {p["code_count"]} 个代码文件</p>
<nav aria-label="{name}资料"><a href="{key}/index.html">查看模板代码</a>
<a href="{esc(p["archive"])}" download>下载 ZIP</a></nav></li>""")
    count=sum(p["code_count"] for p in projects)
    return f"""<header class="case-head cns-head">
<h1>CNS 复现模板</h1>
<p>此前保存的 {len(projects)} 套模板，含 {count} 个代码文件和相关配置。</p>
<a class="text-link" href="files/{quote(notes,safe='')}" download>下载通用绘图说明 ↓</a>
</header>
<section class="catalog" aria-labelledby="cns-catalog">
<div class="catalog-heading"><h2 id="cns-catalog">模板目录</h2><p>{len(projects)} 套模板</p></div>
<ul class="cns-list">{"".join(cards)}</ul>
</section>"""


def project_page(source,p):
    key=quote(p["key"],safe="")
    urls=[]
    inline_payload={}
    for item in p["files"]:
        name=item["name"]
        rel=f"../files/{key}/{quote(name,safe='')}"
        urls.append(f'<option value="{esc(rel)}" data-file="{esc(rel)}" data-name="{esc(name)}" data-encoding="{esc(item["encoding"])}">{esc(name)}</option>')
        raw=(source/"files"/p["key"]/name).read_bytes()
        inline_payload[name]=b64encode(raw).decode("ascii")
    first=f'../files/{key}/{quote(p["entry"],safe="")}'
    archive="../"+p["archive"]
    data=json.dumps(inline_payload,ensure_ascii=True,separators=(",",":")).replace("<","\\u003c")
    return f"""<div class="crumb"><a href="../index.html">CNS 模板目录</a> / {esc(p['title'])}</div>
<header class="case-head cns-head">
<h1>{esc(p["title"])}</h1>
<p>{esc(p["description"])}</p>
<p>主入口 <code>{esc(p["entry"])}</code> · {p["code_count"]} 个代码文件 · {len(p["files"])} 个归档文件</p>
<nav><a class="button" href="{esc(archive)}" download>下载模板代码 ZIP</a>
<a class="text-link" href="#tutorial">查看文件</a></nav>
</header>
<section class="detail-block" id="tutorial" aria-labelledby="template-files">
<h2 id="template-files">模板文件</h2>
<p class="source-note">压缩包含源码和配套配置。脚本所需的参考图、数据表和其他源数据需按项目说明准备。</p>
<div class="source-code" id="source-code">
<div class="code-actions"><label>选择文件<select id="code-choice">{"".join(urls)}</select></label>
<button id="code-copy" class="button secondary" type="button" disabled>复制代码</button>
<button id="code-download" class="button secondary" type="button" disabled>下载源文件</button>
<a href="{esc(first)}" id="code-file">打开文件 ↗</a></div>
<p id="code-status" aria-live="polite"></p><pre id="code-text" tabindex="0" aria-label="模板文件内容"></pre>
<script type="application/json" id="local-code-files">{data}</script>
</div></section>"""


def build(source,html,write):
    catalog=json.loads((source/"catalog.json").read_text(encoding="utf-8"))
    write(source/"index.html",html("CNS 复现模板 · 绘图档案","CNS 绘图模板，提供入口脚本、说明和代码压缩包。",
                                  "../",collection(catalog),section="cns"))
    for p in catalog["projects"]:
        write(source/p["key"]/"index.html",
              html(p["title"]+" · CNS 复现模板",p["description"],"../../",project_page(source,p),"code-view.js",section="cns"))
