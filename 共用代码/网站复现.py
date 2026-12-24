"""Run a SciDraw website example against synthetic or supplied data."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np

from compact_layout import compact_typography
from 对照基础 import readable
from demo_data import build
from 数据接口 import case_colors, options, parse_extras, read_table
from registry import TEMPLATES
from 原样校准 import raincloud_007
import 原图版式
import 逐图绘制
from 专用变体 import DRAW, render as render_variant, sampled

ROOT=Path(__file__).resolve().parents[1]
CASES=ROOT/"案例"


@lru_cache(maxsize=1)
def fixtures():
    return build()


def specs(code):
    return json.loads((CASES/code/"规格.json").read_text(encoding="utf-8"))


def source_data(profile,*,generic=False):
    code=profile["case"]
    if code=="007":
        data, _, _=raincloud_007._fixture()
        return data,{}
    if code in 原图版式.CASES:
        return 原图版式.inputs(code)
    if code in DRAW:
        return sampled(code)
    spec=TEMPLATES[profile["template"]]
    tables=fixtures()
    data=tables[spec.primary]
    extras={name:tables[key] for name,key in spec.extras.items()}
    if code in 逐图绘制.NEW and not generic:
        return 逐图绘制.fixture(profile,data,extras)
    return data,extras


def render_case(profile,data,extras,plot_options,demo):
    code=profile["case"]
    width,height=profile["canvas_px"]
    dpi=max(90,int(np.ceil(max(width,height)/10.5)))
    size=np.nextafter(np.asarray([width,height])/dpi,np.inf)
    fonts={entry.name for entry in font_manager.fontManager.ttflist}
    family="Arial" if "Arial" in fonts else "DejaVu Sans"
    with matplotlib.rc_context({"font.family":family,"pdf.fonttype":42,"axes.titleweight":"bold",
                                 "axes.labelsize":10,"axes.labelweight":"bold","legend.frameon":False,
                                 "figure.facecolor":"white","savefig.facecolor":"white"}):
        if code=="007":
            if demo:
                _, order, brackets=raincloud_007._fixture()
            else:
                order=list(data.group.dropna().drop_duplicates())
                brackets=()
            params={"order":order,"ylabel":"Number of BGCs" if demo else "Value",
                    "brackets":brackets,"demo":demo,"use_reference_widths":demo}
            figure=raincloud_007._figure(data,**{**params,**plot_options})
        elif code in 原图版式.CASES:
            if plot_options:
                raise ValueError("Edit the figure parameters in 共用代码/原图版式.py.")
            figure=plt.figure(figsize=size,dpi=dpi)
            原图版式.draw(figure,code,data)
        elif code in DRAW:
            if plot_options:
                raise ValueError("Edit the figure parameters in 共用代码/专用变体.py.")
            figure=plt.figure(figsize=size,dpi=dpi)
            render_variant(figure,code,data,extras,profile)
        elif code in 逐图绘制.NEW and not plot_options:
            figure=plt.figure(figsize=size,dpi=dpi)
            figure=逐图绘制.render(figure,profile,data,extras)
            readable(figure)
        else:
            spec=TEMPLATES[profile["template"]]
            params={**spec.options,**case_colors(profile["template"],profile,data),**plot_options,**extras}
            figure=spec.function(data,**params)
        figure.set_size_inches(*size)
        if (code not in DRAW and code not in 原图版式.CASES and code!="007"
                and (code not in 逐图绘制.NEW or plot_options)):
            compact_typography(figure)
        if demo and code!="007":
            figure.text(.992,.008,"SIMULATED DATA",ha="right",va="bottom",color="#5A5A5A",fontsize=6.8)
        return figure,dpi


def save_case(profile,stem,*,input_path=None,extras=None,plot_options=None,formats=("png","pdf")):
    if input_path is None:
        data,tables=source_data(profile,generic=bool(plot_options))
        if extras:
            raise ValueError("Supply --input when using --extra with your own data.")
    else:
        data,tables=read_table(input_path),extras or {}
        missing=set(profile["auxiliary"]).difference(tables,profile.get("optional_auxiliary",[]))
        unknown=set(tables).difference(profile["auxiliary"])
        if missing or unknown:
            raise ValueError(f"Auxiliary tables missing: {sorted(missing)}; unexpected: {sorted(unknown)}.")
    stem.parent.mkdir(parents=True,exist_ok=True)
    figure,dpi=render_case(profile,data,tables,plot_options or {},input_path is None)
    try:
        for suffix in formats:
            figure.savefig(stem.with_suffix("."+suffix),dpi=dpi)
    finally:
        plt.close(figure)


def cli(case_code=None):
    parser=argparse.ArgumentParser(description=__doc__)
    if case_code is None:
        parser.add_argument("case",type=int,choices=range(1,173),metavar="001–172")
    parser.add_argument("--input",type=Path,help="Primary CSV/TSV table.")
    parser.add_argument("--extra",action="append",default=[],metavar="NAME=PATH")
    parser.add_argument("--options",help="JSON object or file with arguments for the local Python plot.")
    parser.add_argument("--out",type=Path,help="Output path without extension.")
    parser.add_argument("--show",action="store_true",help="Print the source, data fields and reproduction status.")
    parser.add_argument("--export-inputs",type=Path,metavar="DIRECTORY",help="Write the synthetic input tables.")
    args=parser.parse_args()
    profile=specs(case_code or f"{args.case:03d}")
    if args.show:
        print(json.dumps(profile,ensure_ascii=False,indent=2))
    elif args.export_inputs:
        data,tables=source_data(profile)
        args.export_inputs.mkdir(parents=True,exist_ok=True)
        for name,table in {"main":data,**tables}.items():
            table.to_csv(args.export_inputs/f"{name}.tsv",sep="\t",index=False)
    else:
        stem=args.out or ROOT/"输出"/profile["case"]
        save_case(profile,stem,input_path=args.input,extras=parse_extras(args.extra),
                  plot_options=options(args.options))
        print(stem.with_suffix(".png"))
        print(stem.with_suffix(".pdf"))
