"""Combine the four aggregated tiles into one 0.01 degree grid and add a Germany mask."""

from pathlib import Path

import numpy as np

TILES = [["60N_000E", "60N_010E"],     # northern row (56-50 N)
         ["50N_000E", "50N_010E"]]     # southern row (50-47 N)


def _load_rows(proc_dir, prefix):
    proc_dir = Path(proc_dir)
    return [[np.load(proc_dir / f"{prefix}_{t}.npz") for t in row] for row in TILES]


def _cat(rows, key):
    return np.concatenate([np.concatenate([p[key] for p in r], axis=-1) for r in rows], axis=-2)


def load_carbon_mosaic(proc_dir):
    """Biomass sums from preprocess_carbon.py on the same 0.01 degree grid (Mg of AGB)."""
    rows = _load_rows(proc_dir, "agb_agg")
    out = {k: _cat(rows, k) for k in ("agb_forest_Mg", "agb_loss_Mg", "agb_sd_loss_Mg",
                                      "n_agb_missing", "n_forest_px")}
    out["lat_edges"] = np.concatenate([rows[0][0]["lat_edges"], rows[1][0]["lat_edges"][1:]])
    out["lon_edges"] = np.concatenate([rows[0][0]["lon_edges"], rows[0][1]["lon_edges"][1:]])
    out["first_year"] = int(rows[0][0]["first_year"])
    out["last_year"] = int(rows[0][0]["last_year"])
    return out


def load_mosaic(proc_dir):
    """Return a dict with 0.01 degree arrays (rows run from north to south)."""
    rows = _load_rows(proc_dir, "gfc_agg")
    lat_edges = np.concatenate([rows[0][0]["lat_edges"], rows[1][0]["lat_edges"][1:]])
    lon_edges = np.concatenate([rows[0][0]["lon_edges"], rows[0][1]["lon_edges"][1:]])
    out = {k: _cat(rows, k) for k in ("forest_km2", "canopy_km2", "loss_km2", "cell_km2")}
    out["lat_edges"], out["lon_edges"] = lat_edges, lon_edges
    out["first_loss_year"] = int(rows[0][0]["first_loss_year"])
    out["tc_threshold"] = int(rows[0][0]["tc_threshold"])
    return out


def country_fraction(geometry, lat_edges, lon_edges, sub=10):
    """Fraction of each grid cell that lies inside `geometry` (shapely, lon/lat).

    The polygon is rasterised on a grid `sub` times finer than the cell grid
    (0.001 degree for 0.01 degree cells) and averaged back to the cells.
    """
    from rasterio.features import rasterize
    from rasterio.transform import from_origin

    ny, nx = len(lat_edges) - 1, len(lon_edges) - 1
    res = (lon_edges[1] - lon_edges[0]) / sub
    transform = from_origin(lon_edges[0], lat_edges[0], res, res)
    fine = rasterize([(geometry, 1)], out_shape=(ny * sub, nx * sub),
                     transform=transform, fill=0, dtype="uint8")
    return fine.reshape(ny, sub, nx, sub).mean(axis=(1, 3))
