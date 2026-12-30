"""
Independent check of step 1b on one small window.

Here the 100 m biomass map is resampled to the 30 m GFC grid with rasterio's own
`reproject` (nearest neighbour) instead of the index lookup used in preprocess_carbon.py,
and the biomass of forest lost in 2018-2024 is summed directly. Needs the raw tiles.

Usage:
  python tests/check_carbon_window.py TREECOVER.tif LOSSYEAR.tif AGB.tif AGG.npz LON_W LAT_N
"""

import sys

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject

R_KM = 6371.0072


def main(tc_path, ly_path, agb_path, agg_path, lon_w, lat_n, size=0.1):
    lon_w, lat_n = float(lon_w), float(lat_n)
    with rasterio.open(tc_path) as tc_src, rasterio.open(ly_path) as ly_src:
        res = tc_src.transform.a
        row0, col0 = tc_src.index(lon_w + res / 2, lat_n - res / 2)
        n = round(size / res)
        win = rasterio.windows.Window(col0, row0, n, n)
        tc = tc_src.read(1, window=win)
        ly = ly_src.read(1, window=win)
        dst_transform = tc_src.window_transform(win)
    agb30 = np.zeros((n, n), dtype="float64")
    with rasterio.open(agb_path) as agb_src:
        reproject(rasterio.band(agb_src, 1), agb30, dst_transform=dst_transform,
                  dst_crs=agb_src.crs, resampling=Resampling.nearest)
    lat_top = lat_n - np.arange(n) * res
    area_ha = (R_KM ** 2 * np.deg2rad(res)
               * (np.sin(np.deg2rad(lat_top)) - np.sin(np.deg2rad(lat_top - res)))) * 100
    lost = (tc >= 30) & (ly >= 18) & (ly <= 24)
    direct = (agb30 * area_ha[:, None])[lost].sum()

    agg = np.load(agg_path)
    la, lo = agg["lat_edges"], agg["lon_edges"]
    r0 = int(np.argmin(np.abs(la - lat_n)))
    c0 = int(np.argmin(np.abs(lo - lon_w)))
    k = round(size / 0.01)
    from_agg = agg["agb_loss_Mg"][:, r0:r0 + k, c0:c0 + k].sum()
    print(f"direct (rasterio reproject): {direct:,.1f} Mg AGB")
    print(f"aggregated (index lookup):   {from_agg:,.1f} Mg AGB")
    rel = abs(direct - from_agg) / max(direct, 1)
    print(f"relative difference {100 * rel:.3f} %  ->", "MATCH" if rel < 0.005 else "MISMATCH")
    if rel >= 0.005:
        sys.exit(1)


if __name__ == "__main__":
    main(*sys.argv[1:7])
