"""
Forest disturbance in Germany 2001-2024 from Hansen Global Forest Change, and what is lost
when the 30 m information is aggregated to model grids.

Input : data/processed/gfc_agg_*.npz   (output of src/preprocess_gfc.py, 0.01 degree)
        data/raw/ne_10m_admin_0_countries.geojson   (Natural Earth country borders)
Output: outputs/*.csv, outputs/results_summary.json, figures/*.png

Run:    python run_analysis.py
"""

import json
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from pyproj import Geod

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from aggregate import (coarsen_sum, dominant_disturbed, dominant_forest,  # noqa: E402
                       safe_ratio, top_share)
from grid import country_fraction, load_carbon_mosaic, load_mosaic  # noqa: E402

PROC = ROOT / "data" / "processed"
RAW = ROOT / "data" / "raw"
OUT = ROOT / "outputs"
FIG = ROOT / "figures"
OUT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

BASE_RES = 0.01                              # degree, resolution of the aggregated input
FACTORS = [1, 5, 10, 25, 50, 100]            # -> 0.01, 0.05, 0.1, 0.25, 0.5, 1.0 degree
PERIODS = {"2001-2010": (2001, 2010), "2011-2017": (2011, 2017), "2018-2024": (2018, 2024)}
THONFELD_HA = 501_000                        # canopy cover loss Jan 2018 - Apr 2021 (Thonfeld et al., 2022)
C_FRACTION = 0.47                            # carbon fraction of dry biomass, IPCC (2006) default
CO2_PER_C = 44.0 / 12.0

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})


# ---------------------------------------------------------------------------
# 1. Load data and restrict to Germany
# ---------------------------------------------------------------------------
g = load_mosaic(PROC)
lat_e, lon_e = g["lat_edges"], g["lon_edges"]
years = np.arange(g["first_loss_year"], g["first_loss_year"] + g["loss_km2"].shape[0])

countries = gpd.read_file(RAW / "ne_10m_admin_0_countries.geojson")
germany = countries.loc[countries["ADM0_A3"] == "DEU"].geometry.iloc[0]
frac_de = country_fraction(germany, lat_e, lon_e)

# areas inside Germany (cell values weighted by the share of the cell inside the border)
land = g["cell_km2"] * frac_de
forest = g["forest_km2"] * frac_de
canopy = g["canopy_km2"] * frac_de
loss = g["loss_km2"] * frac_de[None]

forest_total = forest.sum()

# ---------------------------------------------------------------------------
# 2. National annual forest loss
# ---------------------------------------------------------------------------
annual = loss.sum(axis=(1, 2))
annual_df = pd.DataFrame({"year": years,
                          "loss_km2": annual.round(2),
                          "loss_pct_of_forest_2000": (100 * annual / forest_total).round(3)})
annual_df.to_csv(OUT / "germany_annual_forest_loss.csv", index=False)


def loss_between(a, b):
    i0, i1 = a - years[0], b - years[0] + 1
    return loss[i0:i1].sum(axis=0)


period_loss = {p: loss_between(*ab) for p, ab in PERIODS.items()}
mean_before = annual[(years >= 2001) & (years <= 2017)].mean()
mean_after = annual[(years >= 2018)].mean()

# ---------------------------------------------------------------------------
# 3. Scale experiment: fractional vs dominant-class aggregation
# ---------------------------------------------------------------------------
rows = []
for f in FACTORS:
    L, F = coarsen_sum(land, f), coarsen_sum(forest, f)
    forest_cells = F > 0
    for pname, d in [("2001-2024", loss.sum(axis=0)), ("2018-2024", period_loss["2018-2024"])]:
        D = coarsen_sum(d, f)
        dist_frac = safe_ratio(D, F)
        well_forested = F > 0.05 * L            # ignore cells with almost no forest
        rows.append({
            "resolution_deg": round(f * BASE_RES, 2),
            "period": pname,
            "n_cells_with_forest": int(forest_cells.sum()),
            "forest_km2_fractional": round(F.sum(), 1),
            "forest_km2_dominant": round(dominant_forest(F, L).sum(), 1),
            "disturbed_km2_fractional": round(D.sum(), 1),
            "disturbed_km2_dominant": round(dominant_disturbed(D, F, L).sum(), 1),
            "max_cell_disturbed_fraction": round(float(dist_frac[well_forested].max()), 3),
            "top10pct_cells_share_of_disturbance": round(float(top_share(D, F, 0.10)), 3),
        })
scale_df = pd.DataFrame(rows)
scale_df["forest_dominant_pct_of_true"] = (100 * scale_df.forest_km2_dominant
                                           / scale_df.forest_km2_fractional).round(1)
scale_df["disturbed_dominant_pct_of_true"] = (100 * scale_df.disturbed_km2_dominant
                                              / scale_df.disturbed_km2_fractional).round(1)
scale_df.to_csv(OUT / "scale_experiment.csv", index=False)

# ---------------------------------------------------------------------------
# 4. Model-ready layers at 0.5 degree: share of 2000 forest disturbed per period
#    (a simple proxy for young / recovering forest)
# ---------------------------------------------------------------------------
F05 = coarsen_sum(forest, 50)
L05 = coarsen_sum(land, 50)
lat05 = lat_e[::50]
lon05 = lon_e[::50]
layer_rows = []
layers05 = {}
for p, d in period_loss.items():
    D05 = coarsen_sum(d, 50)
    layers05[p] = np.where(F05 > 0, 100 * safe_ratio(D05, F05), np.nan)
for i in range(F05.shape[0]):
    for j in range(F05.shape[1]):
        if L05[i, j] <= 0:
            continue
        r = {"lat_center": round((lat05[i] + lat05[i + 1]) / 2, 3),
             "lon_center": round((lon05[j] + lon05[j + 1]) / 2, 3),
             "land_km2_in_germany": round(L05[i, j], 2),
             "forest_2000_km2": round(F05[i, j], 2),
             "forest_fraction": round(safe_ratio(F05[i, j], L05[i, j]).item(), 4)}
        for p in PERIODS:
            r[f"disturbed_{p}_pct_of_forest"] = (None if np.isnan(layers05[p][i, j])
                                                 else round(float(layers05[p][i, j]), 3))
        layer_rows.append(r)
pd.DataFrame(layer_rows).to_csv(OUT / "model_ready_layers_0p5deg.csv", index=False)

# ---------------------------------------------------------------------------
# 4b. Carbon: above-ground biomass of the forest lost in 2018-2024
#     (pixel-level values from src/preprocess_carbon.py, ESA CCI Biomass 2017)
# ---------------------------------------------------------------------------
cb = load_carbon_mosaic(PROC)
assert np.allclose(cb["lat_edges"], lat_e) and np.allclose(cb["lon_edges"], lon_e)
c_years = np.arange(cb["first_year"], cb["last_year"] + 1)
agb_forest = cb["agb_forest_Mg"] * frac_de                     # Mg AGB
agb_loss = cb["agb_loss_Mg"] * frac_de[None]                   # Mg AGB per year
agb_sd_loss = cb["agb_sd_loss_Mg"] * frac_de

loss_recent = period_loss["2018-2024"]                         # km2
c_annual_Tg = C_FRACTION * agb_loss.sum(axis=(1, 2)) / 1e6     # Tg C per year
c_total_Tg = c_annual_Tg.sum()
c_sd_upper_Tg = C_FRACTION * agb_sd_loss.sum() / 1e6           # random errors fully correlated
dens_lost = agb_loss.sum() / (loss_recent.sum() * 100)         # Mg AGB / ha
dens_forest = agb_forest.sum() / (forest_total * 100)

pd.DataFrame({"year": c_years,
              "forest_loss_km2": annual[np.isin(years, c_years)].round(2),
              "agb_lost_Tg": (agb_loss.sum(axis=(1, 2)) / 1e6).round(3),
              "carbon_lost_TgC": c_annual_Tg.round(3)}).to_csv(OUT / "carbon_annual_2018_2024.csv",
                                                               index=False)

# What a coarse model would estimate: disturbed area x mean biomass density of the cell's forest
c_rows = []
truth = agb_loss.sum(axis=0)
for f in FACTORS:
    F = coarsen_sum(forest, f)
    D = coarsen_sum(loss_recent, f)
    B = coarsen_sum(agb_forest, f)
    est = D * safe_ratio(B, F)                                 # Mg AGB
    c_rows.append({"resolution_deg": round(f * BASE_RES, 2),
                   "carbon_pixel_level_TgC": round(C_FRACTION * truth.sum() / 1e6, 3),
                   "carbon_cell_mean_TgC": round(C_FRACTION * est.sum() / 1e6, 3)})
c_rows.append({"resolution_deg": "national mean",
               "carbon_pixel_level_TgC": round(C_FRACTION * truth.sum() / 1e6, 3),
               "carbon_cell_mean_TgC": round(C_FRACTION * loss_recent.sum() * 100 * dens_forest / 1e6, 3)})
carbon_scale_df = pd.DataFrame(c_rows)
carbon_scale_df["difference_pct"] = (100 * (carbon_scale_df.carbon_cell_mean_TgC
                                            / carbon_scale_df.carbon_pixel_level_TgC - 1)).round(1)
carbon_scale_df.to_csv(OUT / "carbon_scale_experiment.csv", index=False)

# ---------------------------------------------------------------------------
# 4c. Sensitivity tests
# ---------------------------------------------------------------------------
# (a) Forest that was already lost before 2018 is part of the 2000 forest but carries little
#     biomass in the 2017 map. It lowers the mean density of "all forest" and with it the
#     cell-mean estimate. The biomass of these pixels was not stored, so the two limits are
#     shown: "as is", and all 2017 biomass on the forest that was still standing.
lost_before = loss_between(2001, 2017)
standing = forest - lost_before
dens_standing_max = agb_forest.sum() / (standing.sum() * 100)
b_rows = []
for f in [*FACTORS, None]:
    if f is None:
        est_max = loss_recent.sum() * 100 * dens_standing_max
        name = "national mean"
    else:
        est_max = (coarsen_sum(loss_recent, f)
                   * safe_ratio(coarsen_sum(agb_forest, f), coarsen_sum(standing, f))).sum()
        name = round(f * BASE_RES, 2)
    b_rows.append({"resolution_deg": name,
                   "difference_pct_all_2000_forest": round(float(carbon_scale_df.difference_pct.iloc[len(b_rows)]), 1),
                   "difference_pct_limit_standing_forest": round(100 * (est_max / truth.sum() - 1), 1)})
density_df = pd.DataFrame(b_rows)
density_df.to_csv(OUT / "sensitivity_density_reference.csv", index=False)

# (b) Majority threshold of the dominant-class rule for disturbance
t_rows = []
for thr in (0.3, 0.4, 0.5, 0.6):
    r = {"threshold": thr}
    for f in FACTORS:
        L, F, D = coarsen_sum(land, f), coarsen_sum(forest, f), coarsen_sum(loss_recent, f)
        r[f"{f * BASE_RES:g}deg"] = round(100 * dominant_disturbed(D, F, L, thr).sum() / D.sum(), 1)
    t_rows.append(r)
threshold_df = pd.DataFrame(t_rows)
threshold_df.to_csv(OUT / "sensitivity_majority_threshold.csv", index=False)

# (c) The 2017 map is up to seven years older than the loss. Effect of an assumed net growth
#     between 2017 and the year of loss (the growth rates are assumptions, not data).
lag = c_years - 2017
mean_lag = float((c_annual_Tg * lag).sum() / c_total_Tg)
growth = {f"{g:.0%}": round(float((c_annual_Tg * (1 + g) ** lag).sum()), 1) for g in (0.01, 0.02, 0.03)}

# (d) Spherical cell areas against the ellipsoidal area of the same polygon
area_wgs84 = abs(Geod(ellps="WGS84").geometry_area_perimeter(germany)[0]) / 1e6

# ---------------------------------------------------------------------------
# 5. Checks
# ---------------------------------------------------------------------------
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "passed": bool(ok), "detail": detail})


check("Loss never exceeds forest area in any 0.01 degree cell",
      (g["loss_km2"].sum(axis=0) <= g["forest_km2"] + 1e-9).all())
check("Forest never exceeds cell area", (g["forest_km2"] <= g["cell_km2"] + 1e-9).all())
area_de = land.sum()
check("Germany area from the mask is close to 357,600 km2 (within 1 %)",
      abs(area_de - 357_600) / 357_600 < 0.01, f"{area_de:,.0f} km2")
fr_tot = scale_df.groupby("period")["disturbed_km2_fractional"].agg(lambda s: s.max() - s.min())
check("Germany area agrees with the WGS84 area of the polygon (within 0.5 %)",
      abs(area_de / area_wgs84 - 1) < 0.005, f"{100 * (area_de / area_wgs84 - 1):.2f} %")
check("The GFC and biomass files use the same 0.01 degree grid and threshold",
      np.allclose(cb["lat_edges"], lat_e) and np.allclose(cb["lon_edges"], lon_e) and g["tc_threshold"] == 30)
check("Fractional aggregation keeps the disturbed area at every resolution",
      (fr_tot < 0.5).all(), f"max spread {fr_tot.max():.3f} km2")
ff = scale_df["forest_km2_fractional"]
check("Fractional aggregation keeps the forest area at every resolution",
      ff.max() - ff.min() < 0.5, f"{forest_total:,.0f} km2")
check("Annual losses add up to the total", np.isclose(annual.sum(), loss.sum()))
in_de = frac_de > 0
miss_share = cb["n_agb_missing"][in_de].sum() / cb["n_forest_px"][in_de].sum()
check("Biomass of lost forest never exceeds biomass of all forest in a cell",
      (cb["agb_loss_Mg"].sum(axis=0) <= cb["agb_forest_Mg"] + 1e-6).all())
check("Forest pixels with zero or missing biomass: fewer than 1 %",
      miss_share < 0.01, f"{100 * miss_share:.3f} %")
check("Mean biomass density of lost forest is in a plausible range (50-400 Mg/ha)",
      50 < dens_lost < 400, f"{dens_lost:.0f} Mg/ha")
check("Carbon per year adds up to the total", np.isclose(c_annual_Tg.sum(), c_total_Tg))
check("Recent disturbance years (2018-2024) above the 2001-2017 mean",
      mean_after > mean_before, f"{mean_before:.0f} vs {mean_after:.0f} km2/yr")

# ---------------------------------------------------------------------------
# 6. Summary
# ---------------------------------------------------------------------------
loss_2018_2020 = annual[(years >= 2018) & (years <= 2020)].sum()
loss_2018_2021 = annual[(years >= 2018) & (years <= 2021)].sum()
s05 = scale_df[(scale_df.resolution_deg == 0.5)].set_index("period")
s001 = scale_df[(scale_df.resolution_deg == 0.01)].set_index("period")
summary = {
    "data": "Hansen Global Forest Change v1.12 (2000-2024), forest = tree cover >= 30 % in 2000",
    "germany_area_km2": round(area_de, 0),
    "forest_2000_km2": round(forest_total, 0),
    "forest_2000_share_pct": round(100 * forest_total / area_de, 1),
    "canopy_weighted_area_km2": round(canopy.sum(), 0),
    "loss_2001_2024_km2": round(annual.sum(), 0),
    "loss_2001_2024_pct_of_forest": round(100 * annual.sum() / forest_total, 1),
    "mean_annual_loss_2001_2017_km2": round(mean_before, 0),
    "mean_annual_loss_2018_2024_km2": round(mean_after, 0),
    "peak_year": int(years[np.argmax(annual)]),
    "peak_year_loss_km2": round(annual.max(), 0),
    "loss_2018_2020_ha": round(loss_2018_2020 * 100, -3),
    "loss_2018_2021_ha": round(loss_2018_2021 * 100, -3),
    "thonfeld_2022_canopy_loss_jan2018_apr2021_ha": THONFELD_HA,
    "dominant_class_disturbed_pct_of_true": {
        "0.01deg_2001_2024": float(s001.loc["2001-2024", "disturbed_dominant_pct_of_true"]),
        "0.01deg_2018_2024": float(s001.loc["2018-2024", "disturbed_dominant_pct_of_true"]),
        "0.5deg_2001_2024": float(s05.loc["2001-2024", "disturbed_dominant_pct_of_true"]),
        "0.5deg_2018_2024": float(s05.loc["2018-2024", "disturbed_dominant_pct_of_true"]),
    },
    "dominant_class_forest_pct_of_true": {
        f"{r:g}deg": float(scale_df[(scale_df.resolution_deg == r)
                                    & (scale_df.period == "2001-2024")]
                           ["forest_dominant_pct_of_true"].iloc[0]) for r in (0.01, 0.1, 0.5, 1.0)},
    "max_cell_disturbed_fraction_2018_2024": {
        f"{r:g}deg": float(scale_df[(scale_df.resolution_deg == r)
                                    & (scale_df.period == "2018-2024")]
                           ["max_cell_disturbed_fraction"].iloc[0]) for r in (0.01, 0.1, 0.5, 1.0)},
    "carbon": {
        "biomass_map": "ESA CCI Biomass v7.0, AGB 2017 (100 m)",
        "carbon_fraction": C_FRACTION,
        "agb_density_all_forest_Mg_ha": round(dens_forest, 1),
        "agb_density_lost_forest_2018_2024_Mg_ha": round(dens_lost, 1),
        "carbon_in_agb_2017_within_2000_forest_TgC": round(C_FRACTION * agb_forest.sum() / 1e6, 1),
        "carbon_in_agb_lost_2018_2024_TgC": round(c_total_Tg, 1),
        "co2_equivalent_of_that_carbon_Mt": round(c_total_Tg * CO2_PER_C, 0),
        "map_error_if_fully_correlated_TgC": round(c_sd_upper_Tg, 1),
        "peak_year_carbon_TgC": round(float(c_annual_Tg.max()), 1),
        "cell_mean_method_difference_pct": {
            str(r["resolution_deg"]): float(r["difference_pct"]) for _, r in carbon_scale_df.iterrows()},
    },
    "sensitivity": {
        "forest_lost_2001_2017_km2": round(lost_before.sum(), 0),
        "agb_density_limit_all_biomass_on_standing_forest_Mg_ha": round(dens_standing_max, 1),
        "carbon_TgC_with_assumed_net_growth_per_year": growth,
        "carbon_weighted_mean_lag_years": round(mean_lag, 1),
        "area_difference_sphere_vs_wgs84_pct": round(100 * (area_de / area_wgs84 - 1), 2),
    },
    "checks": checks,
}
(OUT / "results_summary.json").write_text(json.dumps(summary, indent=2))

# ---------------------------------------------------------------------------
# 7. Figures
# ---------------------------------------------------------------------------
de_outline = gpd.GeoSeries([germany], crs="EPSG:4326")
extent = [lon_e[0], lon_e[-1], lat_e[-1], lat_e[0]]
xlim, ylim = (5.6, 15.3), (47.1, 55.2)


def outline(ax):
    de_outline.boundary.plot(ax=ax, color="0.15", lw=0.6)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_aspect(1 / np.cos(np.deg2rad(51)))
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")


def masked(a, mask):
    return np.ma.masked_where(~mask, a)


inside = frac_de > 0.5

# Fig 1 - forest cover 2000 and recent disturbance at 0.01 degree
fig, axes = plt.subplots(1, 2, figsize=(9.5, 5.2))
im = axes[0].imshow(masked(100 * safe_ratio(g["forest_km2"], g["cell_km2"]), inside),
                    extent=extent, cmap="Greens", vmin=0, vmax=100, interpolation="nearest")
fig.colorbar(im, ax=axes[0], shrink=0.75, label="Forest cover 2000 (% of cell)")
axes[0].set_title("Forest in 2000 (tree cover ≥ 30 %)")
rec = 100 * safe_ratio(g["loss_km2"][years >= 2018].sum(axis=0), g["forest_km2"])
im = axes[1].imshow(masked(rec, inside & (g["forest_km2"] > 0.05 * g["cell_km2"])),
                    extent=extent, cmap="magma_r", vmin=0, vmax=60, interpolation="nearest")
fig.colorbar(im, ax=axes[1], shrink=0.75, extend="max", label="Forest lost 2018–2024 (% of 2000 forest)")
axes[1].set_title("Forest loss 2018–2024")
for ax in axes:
    outline(ax)
fig.suptitle("Germany at 0.01° (≈1 km), aggregated from 30 m Landsat data", y=0.98)
fig.savefig(FIG / "fig1_forest_and_loss_map.png")
plt.close(fig)

# Fig 2 - national annual loss
fig, ax = plt.subplots(figsize=(8, 3.6))
colors = np.where(years >= 2018, "#b2182b", "#7f7f7f")
ax.bar(years, annual / 1000, color=colors, width=0.8)
ax.axhline(mean_before / 1000, color="0.3", lw=0.8, ls="--")
ax.set_ylabel("Forest loss (1000 km²)")
ax.set_title("Annual forest loss in Germany (Hansen GFC v1.12, tree cover ≥ 30 %)")
ax.set_xticks(years[::2])
ax.text(0.02, 0.97, f"Dashed line: mean 2001–2017 ({mean_before:,.0f} km²/yr)\n"
        f"GFC loss 2018–2021: {loss_2018_2021 / 10:,.0f} kha\n"
        f"Thonfeld et al. (2022), Sentinel-2/Landsat, Jan 2018–Apr 2021: {THONFELD_HA / 1000:,.0f} kha",
        transform=ax.transAxes, ha="left", va="top", fontsize=8)
fig.savefig(FIG / "fig2_annual_loss_germany.png")
plt.close(fig)

# Fig 3 - the same quantity at four grid resolutions
fig, axes = plt.subplots(1, 4, figsize=(13, 4.3))
for ax, f in zip(axes, [1, 10, 50, 100]):
    F = coarsen_sum(forest, f)
    D = coarsen_sum(period_loss["2018-2024"], f)
    L = coarsen_sum(land, f)
    val = np.ma.masked_where(~(F > 0.05 * L), 100 * safe_ratio(D, F))
    ext = [lon_e[0], lon_e[-1], lat_e[-1], lat_e[0]]
    im = ax.imshow(val, extent=ext, cmap="magma_r", vmin=0, vmax=60, interpolation="nearest")
    outline(ax)
    ax.set_title(f"{f * BASE_RES:g}°  (max {val.max():.0f} %)")
    if ax is not axes[0]:
        ax.set_ylabel("")
fig.colorbar(im, ax=axes, shrink=0.8, extend="max", label="Forest lost 2018–2024 (% of 2000 forest)")
fig.suptitle("Same data, four grids: local hotspots are averaged away at model resolution", y=0.93)
fig.savefig(FIG / "fig3_loss_at_four_resolutions.png")
plt.close(fig)

# Fig 4 - scale experiment
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
for p, ls in [("2001-2024", "-"), ("2018-2024", "--")]:
    d = scale_df[scale_df.period == p]
    axes[0].plot(d.resolution_deg, d.disturbed_dominant_pct_of_true, "o" + ls, color="#b2182b",
                 label=f"disturbed forest, {p}")
    axes[1].plot(d.resolution_deg, 100 * d.max_cell_disturbed_fraction, "o" + ls, color="#b2182b",
                 label=f"{p}")
d = scale_df[scale_df.period == "2001-2024"]
axes[0].plot(d.resolution_deg, d.forest_dominant_pct_of_true, "s-", color="#1b7837", label="forest area")
axes[0].axhline(100, color="0.4", lw=0.8)
axes[0].text(0.011, 103, "fractional (area-preserving) = 100 % at every resolution", fontsize=8, color="0.3")
axes[0].set_ylabel("Area passed to the model\n(% of the 30 m value)")
axes[0].set_title("Dominant-class aggregation")
axes[0].set_ylim(-5, 115)
axes[1].set_ylabel("Highest disturbed share in one cell (%)")
axes[1].set_title("Strongest hotspot that is still visible")
for ax in axes:
    ax.set_xscale("log")
    ax.set_xticks([0.01, 0.05, 0.1, 0.25, 0.5, 1.0])
    ax.set_xticklabels(["0.01", "0.05", "0.1", "0.25", "0.5", "1"])
    ax.set_xlabel("Grid resolution (°)")
    ax.legend(frameon=False, fontsize=8)
fig.savefig(FIG / "fig4_scale_experiment.png")
plt.close(fig)

# Fig 5 - model-ready layers at 0.5 degree
bounds = [0, 1, 2, 5, 10, 20, 40]
cmap = ListedColormap(plt.get_cmap("YlOrRd")(np.linspace(0.1, 0.95, len(bounds) - 1)))
norm = BoundaryNorm(bounds, cmap.N)
fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.4))
for ax, p in zip(axes, PERIODS):
    val = np.ma.masked_where(~(F05 > 0.05 * L05), layers05[p])
    im = ax.imshow(val, extent=[lon05[0], lon05[-1], lat05[-1], lat05[0]], cmap=cmap, norm=norm,
                   interpolation="nearest")
    outline(ax)
    ax.set_title(f"Disturbed {p}")
    if ax is not axes[0]:
        ax.set_ylabel("")
fig.colorbar(im, ax=axes, shrink=0.8, label="% of the 2000 forest in the cell")
fig.suptitle("Model-ready layers at 0.5°: share of forest disturbed in each period "
             "(proxy for young / recovering forest)", y=0.95)
fig.savefig(FIG / "fig5_model_ready_layers_0p5deg.png")
plt.close(fig)

# Fig 6 - carbon in the above-ground biomass of the forest lost 2018-2024
fig = plt.figure(figsize=(13, 4.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1, 1], wspace=0.6)
ax0 = fig.add_subplot(gs[0])
Lc = coarsen_sum(land, 10)
Cc = C_FRACTION * coarsen_sum(agb_loss.sum(axis=0), 10)          # Mg C per 0.1 deg cell
val = np.ma.masked_where(Lc < 0.5 * coarsen_sum(g["cell_km2"], 10), safe_ratio(Cc, Lc))   # Mg C per km2 land
im = ax0.imshow(val, extent=extent, cmap="YlOrBr", vmin=0, vmax=1500, interpolation="nearest")
outline(ax0)
fig.colorbar(im, ax=ax0, shrink=0.8, extend="max", label="t C per km² of land")
ax0.set_title("Carbon in lost above-ground biomass,\n2018–2024 (0.1° cells)")
ax1 = fig.add_subplot(gs[1])
ax1.bar(c_years, c_annual_Tg, color="#8c510a", width=0.75)
ax1.set_ylabel("Tg C per year")
ax1.set_title(f"Per year (total {c_total_Tg:.1f} Tg C)")
ax1.set_xticks(c_years)
ax1.tick_params(axis="x", labelrotation=45)
ax2 = fig.add_subplot(gs[2])
d = carbon_scale_df[carbon_scale_df.resolution_deg != "national mean"]
xres = d.resolution_deg.astype(float)
lim = density_df[density_df.resolution_deg != "national mean"].difference_pct_limit_standing_forest
ax2.fill_between(xres, d.difference_pct, lim, color="#8c510a", alpha=0.15, lw=0)
ax2.plot(xres, d.difference_pct, "o-", color="#8c510a", label="mean of all 2000 forest")
ax2.plot(xres, lim, "o--", mfc="white", color="#8c510a", label="limit: standing forest only")
ax2.axhline(0, color="0.2", lw=0.8)
ax2.set_xscale("log")
ax2.set_xticks([0.01, 0.05, 0.1, 0.25, 0.5, 1.0])
ax2.set_xticklabels(["0.01", "0.05", "0.1", "0.25", "0.5", "1"])
ax2.set_xlabel("Grid resolution (°)")
ax2.set_ylabel("Difference to pixel-level estimate (%)")
ax2.set_ylim(-10, 8)
ax2.set_title("Using the cell's mean biomass")
ax2.legend(frameon=False, fontsize=8, loc="upper right")
fig.savefig(FIG / "fig6_carbon_lost_2018_2024.png")
plt.close(fig)

# ---------------------------------------------------------------------------
print(json.dumps({k: v for k, v in summary.items() if k != "checks"}, indent=2))
print(f"\nChecks passed: {sum(c['passed'] for c in checks)}/{len(checks)}")
for c in checks:
    print(("  OK   " if c["passed"] else "  FAIL ") + c["check"] + (f" ({c['detail']})" if c["detail"] else ""))
if not all(c["passed"] for c in checks):
    sys.exit("At least one check failed.")
