"""Generate editable panel scripts from specific, verified CNS source ranges."""
import ast
import builtins
import json
import symtable
from functools import lru_cache
from textwrap import dedent, indent
from import_cns_templates import SITE
from panel_specs import KEYS, NOTES


@lru_cache(None)
def source(i, mod):
    return (SITE/"files"/KEYS[i]/(mod+".py")).read_text(encoding="utf-8-sig")


def lines(i, mod, start, end):
    return "\n".join(source(i, mod).splitlines()[start-1:end])


def function(i, mod, name):
    node = next(n for n in ast.parse(source(i,mod)).body
                if isinstance(n,ast.FunctionDef) and n.name==name)
    return node.lineno,node.end_lineno


def free_names(text):
    table=symtable.symtable(text, "panel", "exec")
    def walk(t):
        for s in t.get_symbols():
            if s.is_global() and s.is_referenced():
                yield s.get_name()
        for child in t.get_children():
            yield from walk(child)
    return set(walk(table)) - set(dir(builtins)) - {s.get_name() for s in table.get_symbols()
                                              if s.is_assigned() or s.is_imported()}


def label_code(i,k):
    for loop in ast.walk(ast.parse(source(i,"Fig1"))):
        if isinstance(loop,ast.For) and isinstance(loop.iter,ast.List):
            for item in loop.iter.elts:
                if not isinstance(item,ast.Tuple) or len(item.elts)!=3:
                    continue
                if getattr(item.elts[0],"value",None)==k and (i==5 or "fig" in ast.unparse(loop.body[0])):
                    return ast.unparse(loop.target)+" = "+ast.unparse(item)+"\n"+ast.unparse(loop.body[0])
    raise LookupError((i,k))


def script(i, spec):
    k=spec["id"]
    refs=[]
    defs=[]
    common="Fig1"
    bound=None
    note=""
    def add(mod, names, override=None):
        for name in names.split():
            start,end=function(i,mod,name)
            refs.append(dict(file=mod+".py",name=name,start=start,end=end))
            body=override if override else lines(i,mod,start,end)
            defs.append((mod,body))
    def src(a,b):
        return lines(i,common,a,b)
    def part(m,a,b):
        return lines(i,m,a,b)
    def fixed(box, w, h):
        x0,y0,x1,y1=box
        return f"Bbox.from_extents({x0}/{w}*fw, (1-{y1}/{h})*fh, {x1}/{w}*fw, (1-{y0}/{h})*fh)"
    setup="style()\nfig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))"
    end=""
    if i in (0,1,2,5,7,8,10):
        end=label_code(i,k)
    if i == 0:
        add("panel_"+k if k in "ab" else common,"draw_panel_"+k)
        setup=dedent(src(274,275))
        call=f"draw_panel_{k}(fig"+(", PALETTE" if k in "ab" else "")+")"
        end+="\n"+dedent(src(287,288))
    elif i==1:
        if k in "abc":
            m="panel_top"
            body=part(m,80,88)+"\n"
            if k in "ab":
                body+=part(m,89,92).replace("['a','b']",repr([k]))+"\n"
            a,b={"a":(93,97),"b":(98,117),"c":(118,147)}[k]
            add(m,"draw_top",body+part(m,a,b)+"\n    return ax")
            call="draw_top(fig)"
            left,right={"a":(0,380),"b":(386,776),"c":(763,1384)}[k]
            bound=f"Bbox.from_extents({left}/1408*fw, fh-465/1408*fw, {right}/1408*fw, fh)"
        elif k in "defghi":
            m="panel_violins"
            body=part(m,100,126).replace("PANELS.items():",f"[({k!r}, PANELS[{k!r}])]:")
            if k=="f":
                body+="\n"+part(m,127,130)
            add(m,"draw_violins",body+"\n    return result")
            call="draw_violins(fig)"
        else:
            name={"j":"draw_go","k":"draw_network","l":"draw_volcano","m":"draw_dots"}[k]
            add("panel_network" if k=="k" else "panel_bottom",name)
            call=name+"(fig)"
    elif i==2:
        name="draw_panel_"+k.lower()
        embedded=k in "AC"
        add(common if embedded else "panel_quant",name)
        setup=dedent(src(182,185)) if embedded else dedent(src(182,183))+"\n"+src(185,185).strip()
        call=f"{name}(fig, style, "+("data" if embedded else "BASE")+")"
    elif i==3:
        j=int(k[1])-1
        add(common,"draw_heatmap draw_reference_tree draw_computed_tree")
        setup=dedent(src(191,196))
        subtitle="Inter vs Low" if j%2==0 else "High vs Inter"
        title="Downregulated" if j<2 else "Upregulated"
        call=f"""index = {j}
panel_id = PANEL_IDS[index]
left = style['matrix_lefts'][index]
text_at(fig, style, left-76, 13, '{k}', fontsize=style['panel_size_pt']*.7, ha='left', va='top')
text_at(fig, style, left+90, 40, '{title}', fontsize=style['group_size_pt'], ha='center', va='center')
text_at(fig, style, left+90, 91, '{subtitle}', fontsize=style['comparison_size_pt'], ha='center', va='center')
{dedent(src(215,220))}
{src(221,221).strip()}
x = left + 305
{dedent(src(222,239))}"""
    elif i==4:
        common="figure_layout"
        name="draw_"+k.lower()
        add(common,name)
        setup=dedent(src(368,369))
        xy={"D":(22,17),"E":(22,274),"F":(22,533),"G":(192,533),"H":(451,17)}[k]
        setup+=f"\npanel(fig, {k!r}, {xy[0]}, {xy[1]})"
        data={"D":"dspec=d_box_data()\n"+src(373,373).strip(),"E":src(375,375).strip(),
              "F":dedent(src(376,377)),"G":"gspec=g_box_data()\n"+src(374,374).strip(),
              "H":dedent(src(378,380))}
        call=data[k]+f"\n{name}(fig, {k.lower()})"
    elif i==5:
        setup="c = Canvas(ROOT, read_inputs(ROOT))\nfig = c.fig"
        boxes=[(-12,-10,463,697),(448,-10,1215,695),(1190,-10,2070,707),(-9,671,2062,1157),
               (-9,1130,458,1660),(413,1130,2066,1677),(-10,1657,701,2160),(664,1660,1095,2160),
               (1072,1635,2090,2187),(-12,2140,696,2710),(596,2140,1396,2710),(1315,2140,2090,2710)]
        bound=fixed(boxes[ord(k)-65],2068,2698)
        if k<="H":
            name=["schematic_a","embedding","deg_strip","matrix","overlap","matrix","enrichment","workflow"][ord(k)-65]
            add("panels_validation" if k=="H" else "panels_expression",name)
            call=name+"(c"+(f", {k!r}" if name=="matrix" else "")+")"
        else:
            m="panels_validation"
            xy=[(1134,1669),(40,2157),(672,2157),(1381,2161)]["IJKL".index(k)]
            body=part(m,30,31)+f"\n    x, y = {xy!r}\n    c.picture('organoid_icon',x,y,44,43)\n"
            if k in "IJ":
                body+=part(m,34,50) if k=="I" else part(m,51,56)
            else:
                body+=part(m,57,59)+f"\n        if panel != {k!r}:\n            continue\n"+part(m,60,68)
            add(m,"micrographs",body)
            body=part(m,*function(i,m,"quantification")).replace("        p=row.panel;",f"        if row.panel != {k!r}:\n            continue\n        p=row.panel;")
            add(m,"quantification",body)
            call="micrographs(c)\nquantification(c)"
    elif i==6:
        setup=dedent(src(349,350))
        if k in "acefij":
            add(common,"profile_panel")
            a,b={"a":(352,357),"c":(358,363),"e":(364,369),"f":(372,377),"i":(383,397),"j":(398,410)}[k]
            call=("xx = profile_x()\n" if k=="j" else "")+dedent(src(a,b))
            note="分图将标题抬至坐标轴外，避免与上边框重叠。"
            call+="""
from matplotlib.offsetbox import AnchoredOffsetbox
ax = fig.axes[-1]
for title in ax.artists:
    if isinstance(title, AnchoredOffsetbox):
        title.set_bbox_to_anchor((.5, 1.18), transform=ax.transAxes)"""
        else:
            name="workflow" if k=="h" else "panel_"+k
            add(common,name+(" draw_tracks" if k in "gk" else ""))
            call=name+"(fig)"
        end = """# Single-panel typography. Keep the original data, scales and colors.
tag = fig.texts[0]
tag.set_fontsize(9)
"""
        if k in "acefij":
            end += """
ax.yaxis.label.set_fontsize(7.3)
ax.set_yticks(ax.get_yticks()[(ax.get_yticks()>=ax.get_ylim()[0]) & (ax.get_yticks()<=ax.get_ylim()[1])])
ax.tick_params(axis="x", labelsize=6.5)
pos = ax.get_position()
tag.set_position((pos.x0-.061, pos.y1+.019))
ax.legend(loc="upper left", bbox_to_anchor=(1.01,1), fontsize=6.6,
          borderaxespad=.1, handlelength=1.7, handletextpad=.4)
"""
            note="分图将标题和图例移到坐标轴外，调整字号以避开峰顶。"
        elif k in "bd":
            note="分图重新安排了热图标题、刻度和色标间距。"
            end += """
for ax in fig.axes[:3]:
    ax.tick_params(axis="x", labelsize=5.9, rotation=58, pad=1)
    ax.title.set_fontsize(7.5)
"""
            if k=="b":
                end += """
fig.texts[1].set_x(52/W)
fig.texts[1].set_fontsize(6.8)
tag.set_position((.01,1-379/H))
"""
            else:
                end += """
for j,ax in enumerate(fig.axes[:4]):
    ax.set_position(bounds(686 + j*173, 430, 152, 330))
    ax.title.set_fontsize(7.2)
for j,ax in enumerate(fig.axes[4:]):
    ax.set_position(bounds(715 + j*360, 854, 230, 14))
    ax.xaxis.label.set_fontsize(6.8)
for t in fig.texts[1:]:
    t.set_x(661/W)
    t.set_fontsize(6.5)
tag.set_position((612/W,1-380/H))
"""
        elif k=="h":
            note="分图给顶部图形和下方文字增加了间距。"
            end+="""
ax = fig.axes[0]
ax.set_ylim(-.12,1.035)
for t in ax.texts:
    if t.get_text()=="Library construction": t.set_y(-.08)
    if t.get_text()=="Tagmentation": t.set_y(-.017)
    if t.get_text()=="Treatment": t.set_x(-.01)
    if t.get_text() in ("High salt","Cdk inhibitor","Treatment"): t.set_fontsize(6.2)
"""
        else:
            note="分图放大了轨道组名，并移到行标签左侧。"
            end+="""
for t in fig.texts[1:]:
    t.set_x(-.009)
    t.set_fontsize(6.6)
tag.set_x(-.014)
"""
    elif i==7:
        if k in "CFGHI":
            m="panel_embeddings"
            a,b={"C":(29,34),"F":(35,40),"G":(41,50),"H":(51,56),"I":(57,64)}[k]
            add(m,"draw_embeddings",part(m,27,28)+"\n"+part(m,a,b)+"\n    return data")
            add(m,"embedding")
            call="draw_embeddings(fig)"
        else:
            name="draw_panel_"+k.lower()
            add("panel_qc" if k in "BDE" else "panel_"+k.lower(),name)
            call=name+"(fig)"
    elif i==8:
        m=["panel_embeddings","panel_b","panel_go","panel_go","panel_embeddings","panel_trajectory","panel_trajectory"][ord(k)-65]
        name="draw_panel_"+k.lower()
        extra={"C":" _dotplot _legends","D":" _dotplot _legends","G":" _draw_curve","A":" points","E":" points"}.get(k,"")
        add(m,name+extra)
        if k in "AE":
            setup+="\nfrom panel_embeddings import load_geometry"
        call=name+("(fig, load_geometry())" if k in "AE" else "(fig)")
    elif i==9:
        setup=dedent(src(305,363))
        n="abcdefg".index(k)
        setup+="\n"+[s.strip() for line in src(364,367).splitlines() for s in line.split(";")][n]
        a,b=[(368,369),(370,370),(371,371),(372,373),(374,374),(375,375),(376,376)][n]
        call=dedent(src(a,b))
        names=" ".join(x.split("(")[0] for x in call.splitlines())
        add(common,names+{"b":" sample_proportions","f":" sample_proportions","e":" draw_feature","d":" draw_feature","a":" draw_feature"}.get(k,""))
    elif i==10:
        if k in "ABC":
            name={"A":"draw_volcano","B":"draw_enrichment","C":"draw_heatmaps"}[k]
            add("panel_discovery",name)
        elif k in "DE":
            m="panel_overlap_track"
            name="draw_overlap_track"
            add(m,name,part(m,33,33)+"\n"+(part(m,35,53) if k=="D" else part(m,55,117)))
        elif k in "FGH":
            m="panel_validation"
            name="draw_validation"
            a,b={"F":(70,90),"G":(92,105),"H":(107,122)}[k]
            add(m,name,part(m,66,66)+"\n"+part(m,a,b))
        elif k=="I":
            add("panel_promoter","_schematic _reporter")
            name="_schematic(fig)\n_reporter"
        else:
            add("panel_promoter","_blot")
            name="_blot"
        call=name+"(fig)"
    else:
        raise ValueError(KEYS[i])

    spec.update(refs=refs, adjustment=note)
    local={r['name'] for r in refs} | {"plt","Path","Bbox"}
    chunks={}
    for mod,definition in defs:
        chunks.setdefault(mod,[]).append(definition)
    commands="\n".join(x for x in [setup,call,end,"return fig"] if x)
    build="def build_panel():\n"+indent(commands,"    ")
    chunks.setdefault(common,[]).append(build)
    imports=[]
    for mod, blocks in chunks.items():
        needs=free_names("\n\n".join(blocks))-local
        if needs:
            imports.append(f"from {mod} import ("+", ".join(sorted(needs))+")")
    # Keep all source files intact. Only derived single-panel scripts are generated here.
    req="、".join(spec['inputs']) or "使用包内示例"
    header=f'''"""Panel {k} · {spec['title']}
{NOTES[i]} 仅供版式参考。{note}
修改位置见 {spec['edit']}。{req}。
和原项目的 .py 及配置放在同一目录，在工作副本中执行 python export_{k}.py。
"""
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
{chr(10).join(imports)}
'''
    chunks=[header]
    for (_,definition),ref in zip(defs,refs):
        chunks.append(f"# {ref['file']} · L{ref['start']}–{ref['end']}\n"+definition)
    chunks.append(build)
    box="    box = 'tight'"
    if bound:
        box=f"    fw, fh = fig.get_size_inches()\n    box = ({bound}).padded(.042)"
    export_dpi = 720 if (i==7 and k in "DEFHI") or (i==4 and k=="F") or (i==8 and k=="G") else 360
    chunks.append(f'''def export(dpi={export_dpi}, formats=("png", "pdf")):
    folder = Path(__file__).resolve().parent
    (folder / "source_data").mkdir(exist_ok=True)
    out = folder / "panels"
    out.mkdir(exist_ok=True)
    fig = build_panel()
{box}
    for ext in formats:
        fig.savefig(out / f"panel_{k}.{{ext}}", dpi=dpi, bbox_inches=box,
                    pad_inches={.09 if i in (0,2) else .045}, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    export()
''')
    code="\n\n".join(chunks)
    compile(code,"export_"+k+".py","exec")
    return code
