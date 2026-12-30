"""Two ways of bringing fine forest data to a coarse model grid.

fractional : keep the area of each class in every coarse cell (area-preserving)
dominant   : give each coarse cell its majority class only (common for land-cover maps)

All inputs are AREAS (km2) on a regular grid, so coarsening is a plain sum.
"""

import numpy as np


def coarsen_sum(a, factor):
    """Sum blocks of factor x factor cells over the last two axes."""
    if factor == 1:
        return a.copy()
    *lead, ny, nx = a.shape
    if ny % factor or nx % factor:
        raise ValueError(f"grid {ny}x{nx} is not divisible by {factor}")
    return a.reshape(*lead, ny // factor, factor, nx // factor, factor).sum(axis=(-3, -1))


def safe_ratio(num, den):
    """num / den, with 0 where den is 0."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    out = np.zeros(np.broadcast(num, den).shape)
    np.divide(num, den, out=out, where=den > 0)
    return out


def dominant_forest(forest_km2, land_km2):
    """Majority rule: the whole cell is forest if more than half of it is forest."""
    return np.where(safe_ratio(forest_km2, land_km2) > 0.5, land_km2, 0.0)


def dominant_disturbed(disturbed_km2, forest_km2, land_km2, threshold=0.5):
    """Majority rule in two steps: the cell must be forest, and more than `threshold` of
    that forest must be disturbed, otherwise no disturbance is passed to the model."""
    forest_dom = dominant_forest(forest_km2, land_km2)
    return np.where(safe_ratio(disturbed_km2, forest_km2) > threshold, forest_dom, 0.0)


def top_share(values, weights, q=0.10):
    """Share of the total `values` held by the q fraction of cells with the highest
    values/weights ratio (cells with weight 0 are ignored)."""
    ok = weights > 0
    v, w = values[ok], weights[ok]
    if v.sum() == 0:
        return np.nan
    order = np.argsort(-(v / w))
    n_top = max(1, int(np.ceil(q * len(v))))
    return v[order[:n_top]].sum() / v.sum()
