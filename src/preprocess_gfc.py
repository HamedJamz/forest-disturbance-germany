"""
Step 1 - Aggregate Hansen Global Forest Change (30 m) to 0.01 degree blocks.

The 30 m tiles are large (up to 400 MB each), so this step reads them in strips and keeps only
area sums per 0.01 degree block (40 x 40 pixels). Everything after this step works on the
small aggregated file.

Data: Hansen et al. (2013), Science 342, 850-853, doi:10.1126/science.1244693;
      Global Forest Change 2000-2024, version 1.12 (University of Maryland).

For every block the script stores, in km2:
  forest_km2       area with tree canopy cover >= 30 % in 2000 (the "forest" definition)
  canopy_km2       canopy-weighted area, sum(treecover/100 * pixel area), all pixels
  loss_km2[y]      forest area with loss in year 2000+y (y = 1..24)
  cell_km2         total area of the block
Pixel areas are computed on a sphere with the authalic radius, using geodetic latitudes. For
Germany this gives areas 0.4 % smaller than on the WGS84 ellipsoid; ratios are not affected.

Usage:
  python preprocess_gfc.py TREECOVER.tif LOSSYEAR.tif OUT.npz
"""

import sys

import numpy as np
import rasterio

TC_THRESHOLD = 30          # % canopy cover in 2000 that counts as forest (common GFC choice)
BLOCK = 40                 # 40 px x 0.00025 deg = 0.01 deg
N_YEARS = 24               # loss years 2001-2024 in version 1.12
BBOX = (5.0, 47.0, 16.0, 56.0)   # W, S, E, N - Germany with a margin, 1-degree aligned
R_KM = 6371.0072           # authalic Earth radius (WGS84), km
STRIP_BLOCKS = 10          # read 10 block rows (400 pixel rows) at a time


def band_area_km2(lat_top, lat_bottom, dlon_deg):
    """Area of a latitude band segment on the sphere."""
    return (R_KM ** 2 * np.deg2rad(dlon_deg)
            * (np.sin(np.deg2rad(lat_top)) - np.sin(np.deg2rad(lat_bottom))))


def main(tc_path, ly_path, out_path):
    with rasterio.open(tc_path) as tc_src, rasterio.open(ly_path) as ly_src:
        if tc_src.transform != ly_src.transform or tc_src.shape != ly_src.shape:
            raise ValueError("tree cover and loss year tiles do not match")
        t = tc_src.transform
        res = t.a
        west, north = t.c, t.f
        east, south = west + res * tc_src.width, north - res * tc_src.height

        w, s = max(west, BBOX[0]), max(south, BBOX[1])
        e, n = min(east, BBOX[2]), min(north, BBOX[3])
        col0, col1 = round((w - west) / res), round((e - west) / res)
        row0, row1 = round((north - n) / res), round((north - s) / res)
        nby, nbx = (row1 - row0) // BLOCK, (col1 - col0) // BLOCK
        ncol = nbx * BLOCK

        forest = np.zeros((nby, nbx))
        canopy = np.zeros((nby, nbx))
        loss = np.zeros((N_YEARS, nby, nbx))

        # block column index of every pixel column
        bcol = np.arange(ncol) // BLOCK

        for b0 in range(0, nby, STRIP_BLOCKS):
            hb = min(STRIP_BLOCKS, nby - b0)
            r = row0 + b0 * BLOCK
            win = rasterio.windows.Window(col0, r, ncol, hb * BLOCK)
            tc = tc_src.read(1, window=win)
            ly = ly_src.read(1, window=win)

            lat_top = north - (r + np.arange(hb * BLOCK)) * res
            area_row = band_area_km2(lat_top, lat_top - res, res)          # km2 per pixel
            area = np.broadcast_to(area_row[:, None], tc.shape)

            brow = np.arange(hb * BLOCK) // BLOCK
            block_id = brow[:, None] * nbx + bcol[None, :]                 # 0 .. hb*nbx-1

            # canopy-weighted area, all pixels
            canopy[b0:b0 + hb] = np.bincount(
                block_id.ravel(), weights=(tc * area / 100.0).ravel(),
                minlength=hb * nbx).reshape(hb, nbx)

            # forest pixels: area by loss year (0 = no loss)
            f = tc >= TC_THRESHOLD
            key = block_id[f] * (N_YEARS + 1) + np.minimum(ly[f], N_YEARS)
            sums = np.bincount(key, weights=area[f],
                               minlength=hb * nbx * (N_YEARS + 1)).reshape(hb, nbx, N_YEARS + 1)
            forest[b0:b0 + hb] = sums.sum(axis=2)
            loss[:, b0:b0 + hb] = np.moveaxis(sums[:, :, 1:], 2, 0)

        lat_edges = n - np.arange(nby + 1) * BLOCK * res
        lon_edges = w + np.arange(nbx + 1) * BLOCK * res
        cell = band_area_km2(lat_edges[:-1], lat_edges[1:], BLOCK * res)[:, None] * np.ones(nbx)

    np.savez_compressed(out_path, forest_km2=forest, canopy_km2=canopy, loss_km2=loss,
                        cell_km2=cell, lat_edges=lat_edges, lon_edges=lon_edges,
                        tc_threshold=TC_THRESHOLD, first_loss_year=2001)
    print(f"{out_path}: {nby} x {nbx} blocks, forest {forest.sum():.0f} km2, "
          f"loss {loss.sum():.0f} km2")


if __name__ == "__main__":
    main(*sys.argv[1:4])
