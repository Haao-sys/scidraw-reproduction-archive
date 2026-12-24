"""Render case 027 from the SciDraw website library."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"共用代码"))
from 网站复现 import cli

if __name__=="__main__":
    cli("027")
