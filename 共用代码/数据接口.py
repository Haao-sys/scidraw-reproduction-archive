"""Input formats, options and case-specific palettes."""
import json
import re
from pathlib import Path

import pandas as pd


def read_table(path):
    p=Path(path)
    suffixes=[x.casefold() for x in p.suffixes if x.casefold() not in {".gz",".zip",".bz2",".xz"}]
    if not suffixes or suffixes[-1] not in {".tsv",".txt",".csv"}:
        raise ValueError(f"Use CSV or TSV input: {p}")
    return pd.read_csv(p,sep="," if suffixes[-1]==".csv" else "\t",encoding="utf-8-sig")


def options(arg):
    if not arg:return {}
    if arg.lstrip().startswith("{"):
        value=json.loads(arg)
    else:
        value=json.loads(Path(arg).read_text(encoding="utf-8-sig"))
    if not isinstance(value,dict):
        raise ValueError("Plot options must be a JSON object.")
    return value


def case_colors(key, case, data):
    """Use source swatches when the template has a compatible color channel."""
    if not case:
        return {}
    raw=re.findall(r"#[0-9a-fA-F]{8}(?![0-9a-fA-F])|#[0-9a-fA-F]{6}(?![0-9a-fA-F])",case["colors"])
    palette=list(dict.fromkeys(x.upper() for x in raw if x.upper() not in {"#000000","#FFFFFF"}))
    if not palette:
        return {}
    if key in {"raincloud","box","violin","paired-box","group-bar","scatter","embedding",
               "scatter-fit","scatter-zoom","scatter-marginal","ordination-marginal",
               "effect-quadrant","model-recovery","trend","trend-errors","trend-smooth","trend-bar",
               "ridge","ternary","radar","swimmer"} and "group" in data:
        field,arg="group","colors"
    elif key=="faceted-volcano":
        field,arg="panel","colors"
    elif key=="ring-umap":
        field,arg="category","category_colors"
    elif key in {"stacked-bar","stacked-butterfly","radial-bar","radial-inward"}:
        field,arg="category","colors"
    elif key=="upset":
        field,arg="set","set_colors"
    elif key=="volcano-enrichment" and len(palette)>=2:
        return {"lower":palette[0],"higher":palette[1]}
    else:
        return {}
    levels=list(data[field].dropna().drop_duplicates())
    # Keep mapped categories distinct. Fall back to the template palette when source has too few colors.
    return {arg:dict(zip(levels,palette))} if len(palette)>=len(levels) else {}


def parse_extras(items):
    result={}
    for value in items:
        name, sep, path = value.partition("=")
        if not sep or not name or not path:
            raise ValueError(f"Extra tables use name=path: {value}")
        if name in result:
            raise ValueError(f"Repeated auxiliary table name: {name}")
        result[name]=read_table(path)
    return result
