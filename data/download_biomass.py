"""
Download the ESA CCI Biomass v7.0 tiles (AGB 2017 and its standard deviation) that cover Germany.

Four 10 x 10 degree tiles x two layers, about 0.6 GB in total. Tiles are named by their
upper-left corner. Citation and terms of use: https://catalogue.ceda.ac.uk/uuid/6429d1aafe1e43b9b414e4a5a7f8b903

Usage:  python data/download_biomass.py        (files go to data/raw/biomass/)
"""

import urllib.request
from pathlib import Path

BASE = "https://dap.ceda.ac.uk/neodc/esacci/biomass/data/agb/maps/v7.0/geotiff/2017/"
TILES = ["N50E000", "N50E010", "N60E000", "N60E010"]
LAYERS = ["AGB", "AGB_SD"]

out = Path(__file__).resolve().parent / "raw" / "biomass"
out.mkdir(parents=True, exist_ok=True)

for layer in LAYERS:
    for tile in TILES:
        name = f"{tile}_ESACCI-BIOMASS-L4-{layer}-MERGED-100m-2017-fv7.0.tif"
        target = out / name
        if target.exists():
            print(f"exists  {name}")
            continue
        print(f"get     {name}")
        urllib.request.urlretrieve(BASE + name, target)
