"""End-to-end test of both preprocessing steps on small synthetic GeoTIFFs."""

import sys
from pathlib import Path

import numpy as np
import pytest

rasterio = pytest.importorskip("rasterio")
from rasterio.transform import from_origin  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]
import check_carbon_window  # noqa: E402
import check_preprocess_window  # noqa: E402
import preprocess_carbon  # noqa: E402
import preprocess_gfc  # noqa: E402

WEST, NORTH, N = 10.0, 48.0, 400                      # 0.1 x 0.1 degree at 0.00025 degree
RES = 0.00025
AGB_RES = 0.1 / 112                                   # about 100 m, not a multiple of 30 m


def write(path, a, res):
    with rasterio.open(path, "w", driver="GTiff", height=a.shape[0], width=a.shape[1], count=1,
                       dtype=a.dtype, crs="EPSG:4326", transform=from_origin(WEST, NORTH, res, res)) as dst:
        dst.write(a, 1)
    return str(path)


@pytest.fixture
def rasters(tmp_path):
    rng = np.random.default_rng(3)
    lossyear = np.where(rng.random((N, N)) < 0.2, rng.integers(1, 25, (N, N)), 0).astype("uint8")
    return {"tc": write(tmp_path / "tc.tif", rng.integers(0, 101, (N, N)).astype("uint8"), RES),
            "ly": write(tmp_path / "ly.tif", lossyear, RES),
            "agb": write(tmp_path / "agb.tif", rng.integers(1, 400, (112, 112)).astype("uint16"), AGB_RES),
            "sd": write(tmp_path / "sd.tif", np.full((112, 112), 50, dtype="uint16"), AGB_RES),
            "gfc": str(tmp_path / "gfc.npz"), "out": str(tmp_path / "agb.npz")}


def test_both_steps_match_the_independent_pixel_counts(rasters):
    """The check scripts recompute the sums differently and exit with an error on a mismatch."""
    r = rasters
    preprocess_gfc.main(r["tc"], r["ly"], r["gfc"])
    check_preprocess_window.main(r["tc"], r["ly"], r["gfc"], WEST, NORTH)
    preprocess_carbon.main(r["tc"], r["ly"], r["agb"], r["sd"], r["out"])
    check_carbon_window.main(r["tc"], r["ly"], r["agb"], r["out"], WEST, NORTH)


def test_units_and_shared_grid(rasters):
    """Uniform sd of 50 Mg/ha: mass = 50 Mg/ha x lost area (km2) x 100 ha/km2."""
    r = rasters
    preprocess_gfc.main(r["tc"], r["ly"], r["gfc"])
    preprocess_carbon.main(r["tc"], r["ly"], r["agb"], r["sd"], r["out"])
    g, c = np.load(r["gfc"]), np.load(r["out"])
    assert np.allclose(g["lat_edges"], c["lat_edges"]) and np.allclose(g["lon_edges"], c["lon_edges"])
    lost_2018_2024_km2 = g["loss_km2"][17:].sum()
    assert np.isclose(c["agb_sd_loss_Mg"].sum(), 50 * lost_2018_2024_km2 * 100)
    assert np.isclose(g["cell_km2"].sum(), 11.12 * 7.45, rtol=0.01)      # 0.1 degree at 48 N in km


def test_check_script_fails_on_a_wrong_file(rasters):
    r = rasters
    preprocess_gfc.main(r["tc"], r["ly"], r["gfc"])
    z = dict(np.load(r["gfc"]))
    z["forest_km2"] = z["forest_km2"] * 1.01
    np.savez(r["gfc"], **z)
    with pytest.raises(SystemExit):
        check_preprocess_window.main(r["tc"], r["ly"], r["gfc"], WEST, NORTH)
