# Data

## What is in this folder

| File | Size | What it is |
|---|---|---|
| `processed/gfc_agg_<tile>.npz` | 6–12 MB each | Hansen GFC v1.12 aggregated from 30 m to 0.01° (output of `src/preprocess_gfc.py`) |
| `processed/agb_agg_<tile>.npz` | 3–6 MB each | ESA CCI Biomass (2017) of forest and of forest lost in 2018–2024, summed to 0.01° (output of `src/preprocess_carbon.py`) |
| `raw/ne_10m_admin_0_countries.geojson` | 13 MB | Natural Earth 1:10m country borders (public domain) |

The aggregated files are included so that `run_analysis.py` runs without downloading the
original tiles. Each file covers the part of one GFC tile that falls into 5–16°E, 47–56°N and
contains, per 0.01° cell (all in km²):

- `forest_km2` – area with tree canopy cover ≥ 30 % in 2000
- `canopy_km2` – canopy-weighted area, Σ (treecover/100 · pixel area)
- `loss_km2` – forest area lost in each year 2001–2024 (array of 24 layers)
- `cell_km2` – total area of the cell
- `lat_edges`, `lon_edges` – cell edges (rows run from north to south)

The `agb_agg` files are on the same grid and contain, in Mg of dry above-ground biomass:
`agb_forest_Mg` (all forest pixels), `agb_loss_Mg` (pixels lost in 2018, …, 2024; 7 layers),
`agb_sd_loss_Mg` (sum of the per-pixel standard deviation over lost pixels), plus pixel counts
`n_forest_px` and `n_agb_missing`.

## Rebuilding the aggregated files from the original data

```bash
python data/download_gfc.py          # 8 GeoTIFFs, about 1.5 GB, into data/raw/gfc/
for t in 50N_000E 50N_010E 60N_000E 60N_010E; do
  python src/preprocess_gfc.py data/raw/gfc/Hansen_GFC-2024-v1.12_treecover2000_$t.tif \
                               data/raw/gfc/Hansen_GFC-2024-v1.12_lossyear_$t.tif \
                               data/processed/gfc_agg_$t.npz
done
```

For the carbon part:

```bash
python data/download_biomass.py      # 8 GeoTIFFs, about 0.6 GB, into data/raw/biomass/
for t in 50N_000E 50N_010E 60N_000E 60N_010E; do
  a=N${t:0:2}E${t:4:3}
  python src/preprocess_carbon.py data/raw/gfc/Hansen_GFC-2024-v1.12_treecover2000_$t.tif \
         data/raw/gfc/Hansen_GFC-2024-v1.12_lossyear_$t.tif \
         data/raw/biomass/${a}_ESACCI-BIOMASS-L4-AGB-MERGED-100m-2017-fv7.0.tif \
         data/raw/biomass/${a}_ESACCI-BIOMASS-L4-AGB_SD-MERGED-100m-2017-fv7.0.tif \
         data/processed/agb_agg_$t.npz
done
```

The tiles are read in strips of 400 pixel rows, so this needs little memory (< 1 GB) and takes
under a minute per tile.

To check the aggregation against a direct pixel count on a small window:

```bash
python tests/check_preprocess_window.py data/raw/gfc/Hansen_GFC-2024-v1.12_treecover2000_60N_010E.tif \
       data/raw/gfc/Hansen_GFC-2024-v1.12_lossyear_60N_010E.tif data/processed/gfc_agg_60N_010E.npz 10.5 51.8
```

and the same for the biomass step:

```bash
python tests/check_carbon_window.py data/raw/gfc/Hansen_GFC-2024-v1.12_treecover2000_60N_010E.tif \
       data/raw/gfc/Hansen_GFC-2024-v1.12_lossyear_60N_010E.tif \
       data/raw/biomass/N60E010_ESACCI-BIOMASS-L4-AGB-MERGED-100m-2017-fv7.0.tif \
       data/processed/agb_agg_60N_010E.npz 10.5 51.8
```

## Sources

- Hansen, M. C., Potapov, P. V., Moore, R., et al. (2013): High-resolution global maps of
  21st-century forest cover change. *Science*, 342, 850–853. https://doi.org/10.1126/science.1244693
  – data version: Global Forest Change 2000–2024 v1.12, University of Maryland, CC BY 4.0.
- Santoro, M., Cartus, O. (2026): ESA Biomass Climate Change Initiative (Biomass_cci): Global
  datasets of forest above-ground biomass for the years 2005-2012 and 2015-2024, v7.0. NERC EDS
  Centre for Environmental Data Analysis. https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903
- Natural Earth, 1:10m Cultural Vectors, Admin 0 – Countries. https://www.naturalearthdata.com
  (file taken from github.com/nvkelso/natural-earth-vector).
