"""
Independent check of step 1 on one small window, straight from the 30 m tiles.

Recomputes forest area and loss area for a 0.1 x 0.1 degree window pixel by pixel
(simple loops over rows, no block tricks) and compares them with the aggregated file.
Needs the raw GFC tiles, so it is not part of the normal test run.

Usage:
  python tests/check_preprocess_window.py TREECOVER.tif LOSSYEAR.tif AGG.npz LON_W LAT_N
"""

import sys

import numpy as np
import rasterio

R_KM = 6371.0072


def main(tc_path, ly_path, agg_path, lon_w, lat_n, size=0.1):
    lon_w, lat_n = float(lon_w), float(lat_n)
    with rasterio.open(tc_path) as tc_src, rasterio.open(ly_path) as ly_src:
        res = tc_src.transform.a
        row0, col0 = tc_src.index(lon_w + res / 2, lat_n - res / 2)
        n = round(size / res)
        win = rasterio.windows.Window(col0, row0, n, n)
        tc = tc_src.read(1, window=win).astype(int)
        ly = ly_src.read(1, window=win).astype(int)
    forest = loss = 0.0
    for i in range(n):
        top = lat_n - i * res
        a = R_KM ** 2 * np.deg2rad(res) * (np.sin(np.deg2rad(top)) - np.sin(np.deg2rad(top - res)))
        f = tc[i] >= 30
        forest += a * f.sum()
        loss += a * (f & (ly[i] > 0)).sum()

    agg = np.load(agg_path)
    la, lo = agg["lat_edges"], agg["lon_edges"]
    r0 = int(np.argmin(np.abs(la - lat_n)))
    c0 = int(np.argmin(np.abs(lo - lon_w)))
    k = round(size / 0.01)
    f_agg = agg["forest_km2"][r0:r0 + k, c0:c0 + k].sum()
    l_agg = agg["loss_km2"][:, r0:r0 + k, c0:c0 + k].sum()
    print(f"direct:     forest {forest:.4f} km2, loss {loss:.4f} km2")
    print(f"aggregated: forest {f_agg:.4f} km2, loss {l_agg:.4f} km2")
    ok = np.isclose(forest, f_agg, rtol=1e-9) and np.isclose(loss, l_agg, rtol=1e-9)
    print("MATCH" if ok else "MISMATCH")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main(*sys.argv[1:6])
