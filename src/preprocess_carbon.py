"""
Step 1b - Above-ground biomass of the forest that was lost, at the 30 m pixel level.

For every 30 m GFC pixel the ESA CCI Biomass value of the 100 m pixel that contains its centre
is looked up (nearest neighbour; each 100 m pixel covers about 3 x 3 GFC pixels). The biomass map
is from 2017, i.e. just before the disturbance years 2018-2024 analysed here. Only losses in
2018-2024 are used: for older losses the 2017 map would show the biomass after the loss.

Data: Santoro, M.; Cartus, O. (2026): ESA Biomass Climate Change Initiative (Biomass_cci):
      Global datasets of forest above-ground biomass for the years 2005-2012 and 2015-2024,
      v7.0. NERC EDS CEDA. doi:10.5285/6429d1aafe1e43b9b414e4a5a7f8b903

For every 0.01 degree block (same grid as preprocess_gfc.py) the script stores, in Mg of dry
above-ground biomass (AGB):
  agb_forest_Mg        sum of AGB over all forest pixels (tree cover >= 30 % in 2000)
  agb_loss_Mg[k]       sum of AGB over forest pixels lost in year 2018+k (k = 0..6)
  agb_sd_loss_Mg       sum of the per-pixel AGB standard deviation over pixels lost 2018-2024
  n_agb_missing        number of forest pixels with no biomass value or a value of 0
  n_forest_px          number of forest pixels

Usage:
  python preprocess_carbon.py TREECOVER.tif LOSSYEAR.tif AGB.tif AGB_SD.tif OUT.npz
"""

import sys

import numpy as np
import rasterio

from preprocess_gfc import BBOX, BLOCK, R_KM, STRIP_BLOCKS, TC_THRESHOLD, band_area_km2

FIRST_YEAR, LAST_YEAR = 2018, 2024          # loss years used with the 2017 biomass map
N_Y = LAST_YEAR - FIRST_YEAR + 1


def main(tc_path, ly_path, agb_path, sd_path, out_path):
    with rasterio.open(tc_path) as tc_src, rasterio.open(ly_path) as ly_src, \
            rasterio.open(agb_path) as agb_src, rasterio.open(sd_path) as sd_src:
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

        ta = agb_src.transform
        if agb_src.transform != sd_src.transform:
            raise ValueError("AGB and AGB_SD grids differ")
        ares = ta.a
        nodata = agb_src.nodata

        # biomass column of every GFC column (pixel centres)
        lon_c = west + (col0 + np.arange(ncol) + 0.5) * res
        acol = np.floor((lon_c - ta.c) / ares).astype(int)
        acol0, acol1 = acol.min(), acol.max() + 1
        acol_rel = acol - acol0
        bcol = np.arange(ncol) // BLOCK

        agb_forest = np.zeros((nby, nbx))
        agb_loss = np.zeros((N_Y, nby, nbx))
        sd_loss = np.zeros((nby, nbx))
        n_missing = np.zeros((nby, nbx))
        n_forest = np.zeros((nby, nbx))

        for b0 in range(0, nby, STRIP_BLOCKS):
            hb = min(STRIP_BLOCKS, nby - b0)
            r = row0 + b0 * BLOCK
            win = rasterio.windows.Window(col0, r, ncol, hb * BLOCK)
            tc = tc_src.read(1, window=win)
            ly = ly_src.read(1, window=win)

            lat_top = north - (r + np.arange(hb * BLOCK)) * res
            area_ha = band_area_km2(lat_top, lat_top - res, res) * 100.0          # ha per pixel
            lat_c = lat_top - res / 2
            arow = np.floor((ta.f - lat_c) / ares).astype(int)
            arow0, arow1 = arow.min(), arow.max() + 1
            awin = rasterio.windows.Window(acol0, arow0, acol1 - acol0, arow1 - arow0)
            agb_block = agb_src.read(1, window=awin).astype(float)
            sd_block = sd_src.read(1, window=awin).astype(float)
            ri = (arow - arow0)[:, None]
            agb = agb_block[ri, acol_rel[None, :]]                                  # Mg/ha
            sd = sd_block[ri, acol_rel[None, :]]

            bad = ~np.isfinite(agb)
            if nodata is not None:
                bad |= agb == nodata
            agb[bad] = 0.0
            sd[bad] = 0.0

            brow = np.arange(hb * BLOCK) // BLOCK
            block_id = (brow[:, None] * nbx + bcol[None, :])
            f = tc >= TC_THRESHOLD
            mass = agb * area_ha[:, None]                                           # Mg per pixel
            nb = hb * nbx

            agb_forest[b0:b0 + hb] = np.bincount(block_id[f], weights=mass[f],
                                                 minlength=nb).reshape(hb, nbx)
            n_missing[b0:b0 + hb] = np.bincount(block_id[f & (bad | (agb == 0))],
                                                minlength=nb).reshape(hb, nbx)
            n_forest[b0:b0 + hb] = np.bincount(block_id[f], minlength=nb).reshape(hb, nbx)
            lost = f & (ly >= FIRST_YEAR - 2000) & (ly <= LAST_YEAR - 2000)
            key = block_id[lost] * N_Y + (ly[lost].astype(int) - (FIRST_YEAR - 2000))
            agb_loss[:, b0:b0 + hb] = np.moveaxis(
                np.bincount(key, weights=mass[lost], minlength=nb * N_Y).reshape(hb, nbx, N_Y), 2, 0)
            sd_loss[b0:b0 + hb] = np.bincount(block_id[lost],
                                              weights=(sd * area_ha[:, None])[lost],
                                              minlength=nb).reshape(hb, nbx)

        lat_edges = n - np.arange(nby + 1) * BLOCK * res
        lon_edges = w + np.arange(nbx + 1) * BLOCK * res

    np.savez_compressed(out_path, agb_forest_Mg=agb_forest, agb_loss_Mg=agb_loss,
                        agb_sd_loss_Mg=sd_loss, n_agb_missing=n_missing, n_forest_px=n_forest,
                        lat_edges=lat_edges, lon_edges=lon_edges,
                        first_year=FIRST_YEAR, last_year=LAST_YEAR, tc_threshold=TC_THRESHOLD,
                        agb_nodata=np.nan if nodata is None else nodata, r_km=R_KM)
    print(f"{out_path}: forest AGB {agb_forest.sum() / 1e6:.1f} Tg, "
          f"lost AGB {FIRST_YEAR}-{LAST_YEAR} {agb_loss.sum() / 1e6:.2f} Tg, "
          f"forest pixels without AGB {int(n_missing.sum())}")


if __name__ == "__main__":
    main(*sys.argv[1:6])
