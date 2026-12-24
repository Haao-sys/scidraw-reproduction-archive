"""Render preview assets from the local Python examples."""
import argparse
import json
import warnings

from PIL import Image
from 网站复现 import ROOT, save_case

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("start",type=int,nargs="?",default=1)
    parser.add_argument("last",type=int,nargs="?",default=172)
    parser.add_argument("--only",type=int,nargs="+")
    args=parser.parse_args()
    profiles=json.loads((ROOT/"docs"/"catalog.json").read_text(encoding="utf-8"))
    failures=[]
    for profile in profiles:
        code=profile["case"]
        if args.only is not None and int(code) not in args.only:
            continue
        if not args.start<=int(code)<=args.last:
            continue
        try:
            stem=ROOT/"docs"/"samples"/code
            with warnings.catch_warnings(record=True) as messages:
                warnings.simplefilter("always")
                save_case(profile,stem)
            with Image.open(stem.with_suffix(".png")) as image:
                if list(image.size)!=profile["canvas_px"]:
                    raise ValueError(f"Canvas size mismatch {image.size} vs {profile['canvas_px']}")
                image.verify()
            for message in messages:
                text=str(message.message)
                if "Glyph" in text or "layout not applied" in text.lower() or "collapsed" in text.lower():
                    print("WARN",code,text,flush=True)
            print("OK",code,flush=True)
        except Exception as exc:
            failures.append((code,type(exc).__name__,str(exc)))
            print("FAILED",*failures[-1],flush=True)
    if failures:
        raise SystemExit(1)
