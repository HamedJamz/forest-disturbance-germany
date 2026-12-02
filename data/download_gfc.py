"""
Download the Hansen Global Forest Change v1.12 tiles that cover Germany.

Four 10 x 10 degree tiles x two layers (treecover2000, lossyear), about 1.5 GB in total.
Tiles are named by their upper-left corner. Data licence: CC BY 4.0.
Dataset page: https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/download.html

Usage:  python data/download_gfc.py            (files go to data/raw/gfc/)
"""

import urllib.request
from pathlib import Path

BASE = "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/"
TILES = ["50N_000E", "50N_010E", "60N_000E", "60N_010E"]
LAYERS = ["treecover2000", "lossyear"]

out = Path(__file__).resolve().parent / "raw" / "gfc"
out.mkdir(parents=True, exist_ok=True)

for layer in LAYERS:
    for tile in TILES:
        name = f"Hansen_GFC-2024-v1.12_{layer}_{tile}.tif"
        target = out / name
        if target.exists():
            print(f"exists  {name}")
            continue
        print(f"get     {name}")
        urllib.request.urlretrieve(BASE + name, target)
