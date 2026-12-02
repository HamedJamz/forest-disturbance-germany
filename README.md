# Forest disturbance and carbon loss in Germany from satellite data, and what is lost on a model grid

Germany's forests were hit hard by the drought years 2018–2020 and the bark beetle outbreaks that
followed. Satellite maps show this damage at 30 m. Carbon-cycle models and flux products work on
grids of 0.25° to 1°. This project asks three questions:

1. How much forest did Germany lose between 2001 and 2024 according to the Hansen Global Forest
   Change data, and how much of it after 2018?
2. How much carbon was stored in the above-ground biomass of the forest lost in 2018–2024?
3. When the fine-scale information is turned into model input on coarser grids, how much of the
   disturbance signal and of the carbon estimate survives, depending on how the aggregation is
   done?

![Forest loss at four resolutions](figures/fig3_loss_at_four_resolutions.png)

## Background

Forest management and natural disturbances change how much carbon a forest takes up: a
disturbed stand loses carbon, and a young, regrowing stand takes it up at a different rate than
an old one. Satellite products of disturbance (Hansen et al., 2013; Senf & Seidl, 2021) and
forest age (Besnard et al., 2021) can bring this information into models and data-driven flux
products such as FLUXCOM-X (Nelson et al., 2024). Doing this well matters, because national
reports and global models count the forest carbon sink differently (Grassi et al., 2018).

Disturbances are small and patchy. A model cell of 0.5° (about 35 × 55 km in Germany) contains
thousands of forest stands, and how they are summarised decides what the model "sees". This
project looks at that step with a simple, transparent example.

## Data

| Dataset | Use | Reference |
|---|---|---|
| Global Forest Change 2000–2024, v1.12: `treecover2000`, `lossyear` | forest in 2000 and year of loss, 30 m | Hansen et al. (2013), [doi:10.1126/science.1244693](https://doi.org/10.1126/science.1244693) |
| ESA CCI Biomass v7.0, above-ground biomass (AGB) 2017 and its standard deviation | biomass of the forest before the 2018–2024 losses, 100 m | Santoro & Cartus (2026), [doi:10.5285/6429d1aafe1e43b9b414e4a5a7f8b903](https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903); method: Santoro et al. (2021) |
| Natural Earth 1:10m Admin 0 | border of Germany | public domain |
| Thonfeld et al. (2022) | independent estimate of canopy cover loss 2018–2021 (for comparison only) | [doi:10.3390/rs14030562](https://doi.org/10.3390/rs14030562) |

Forest is defined as tree canopy cover ≥ 30 % in 2000, a common choice for this dataset. "Loss"
in GFC means stand-replacing loss of tree cover; it includes harvest as well as storm, drought and
beetle damage, and it does not separate them.

## Method

1. **30 m → 0.01° ([`src/preprocess_gfc.py`](src/preprocess_gfc.py)).** The four GFC tiles
   covering Germany are read in strips. For every 0.01° cell (40 × 40 pixels) the script sums
   the forest area in 2000 and the forest area lost in each year 2001–2024. Pixel areas are
   computed on the sphere, so they shrink with latitude. A separate script recomputes two
   0.1° windows pixel by pixel and matches the result exactly
   ([`tests/check_preprocess_window.py`](tests/check_preprocess_window.py)).
2. **Germany mask ([`src/grid.py`](src/grid.py)).** The border is rasterised at 0.001° and
   averaged to the 0.01° cells, so every cell carries the share of its area inside Germany.
3. **National statistics.** Annual forest loss for Germany and its share of the 2000 forest.
4. **Scale experiment ([`src/aggregate.py`](src/aggregate.py)).** The 0.01° data are aggregated
   to 0.05°, 0.1°, 0.25°, 0.5° and 1° in two ways:
   - *fractional*: each coarse cell keeps the area (or fraction) of forest and of disturbed
     forest. This preserves all totals.
   - *dominant class*: each coarse cell gets only its majority class. It is forest if more than
     half of it is forest, and disturbed if more than half of that forest is disturbed. This is
     how categorical land-cover maps are often resampled.

   For both, the forest area and disturbed area passed to the "model" are compared with the
   30 m values, together with the highest disturbed share found in any single cell.
5. **Model-ready layers at 0.5°.** For each cell: forest fraction in 2000 and the share of that
   forest disturbed in 2001–2010, 2011–2017 and 2018–2024. Assuming that disturbed stands
   regrow, these shares are a rough proxy for young and recovering forest of different ages.
6. **Carbon in the lost biomass ([`src/preprocess_carbon.py`](src/preprocess_carbon.py)).**
   Every 30 m pixel lost in 2018–2024 gets the AGB of the 100 m CCI pixel that contains its
   centre, from the 2017 map, i.e. the biomass just before the loss. AGB is summed per 0.01°
   cell and converted to carbon with the IPCC default carbon fraction of 0.47 (IPCC, 2006).
   A second script repeats this for two windows with rasterio's own resampling and gets the
   same result ([`tests/check_carbon_window.py`](tests/check_carbon_window.py)).
7. **Carbon on a model grid.** A model that only knows the disturbed area of a cell and the
   mean biomass of the cell's forest estimates the lost carbon as *area × mean density*. This
   estimate is compared with the pixel-level value at each resolution, and with a single
   national mean density.

## Results

All numbers come from [`outputs/results_summary.json`](outputs/results_summary.json) and the CSV
files in [`outputs/`](outputs).

**Forest loss in Germany (tree cover ≥ 30 %)**

- Forest in 2000: about **125,000 km²** (35 % of Germany). This definition is not the same as
  the one used in the national forest inventory, so the area is not directly comparable.
- Loss 2001–2024: **14,400 km²**, 11.5 % of the 2000 forest. 59 % of it happened in 2018–2024.
- Mean annual loss rose from **347 km²/yr** (2001–2017) to **1,208 km²/yr** (2018–2024), with a
  peak of 2,017 km² in 2021.
- Loss in 2018–2021: **548,000 ha**. Thonfeld et al. (2022) found 501,000 ha of canopy cover loss
  for January 2018 to April 2021 with Sentinel-2 and Landsat-8. Sensors, method and period differ,
  but the two estimates are of the same size.
- The losses are concentrated in central Germany. In a 0.1° window in the Harz
  (51.7–51.8°N, 10.5–10.6°E), 68 % of the 2000 forest was lost by 2024.

![Forest and loss map](figures/fig1_forest_and_loss_map.png)

![Annual loss](figures/fig2_annual_loss_germany.png)

**What survives aggregation**

| Grid | Forest area kept, dominant class | Disturbed area kept, dominant class (2018–2024) | Highest disturbed share in one cell (2018–2024) |
|---|---|---|---|
| 0.01° | 90 % | 39 % | 99 % |
| 0.1° | 70 % | 18 % | 80 % |
| 0.25° | 59 % | 0 % | 50 % |
| 0.5° | 52 % | 0 % | 41 % |
| 1° | 34 % | 0 % | 26 % |

- Fractional aggregation keeps forest and disturbed area exactly at every resolution (this is
  checked in the script).
- With the dominant-class rule, most of the disturbance is already gone at 1 km. From 0.25°
  on, none of the 2018–2024 disturbance reaches the model, although it affected 6.8 % of the
  forest. Forest area itself is also underestimated, because Germany has many cells where forest
  is present but not the majority.
- Even with fractional aggregation, hotspots are diluted: the strongest cell drops from almost
  complete loss at 0.01° to 41 % at 0.5° and 26 % at 1°. A model that only receives the cell
  mean cannot tell a cell with one large damaged area from one with damage spread evenly.

![Scale experiment](figures/fig4_scale_experiment.png)

![Model-ready layers](figures/fig5_model_ready_layers_0p5deg.png)

The layers in the last figure are in
[`outputs/model_ready_layers_0p5deg.csv`](outputs/model_ready_layers_0p5deg.csv). They show
the shift from scattered loss before 2018 to the concentrated damage in central Germany after.

**Carbon in the lost above-ground biomass, 2018–2024**

- The forest lost in 2018–2024 held about **154 Tg of above-ground biomass, i.e. 72.5 Tg C**
  (266 Mt CO₂ equivalent), with a peak of 17.6 Tg C in 2021. This is about 7 % of the carbon in
  the above-ground biomass of all forest in the 2017 map (978 Tg C).
- Adding up the map's per-pixel standard deviations as if their errors were fully correlated
  gives ±30 Tg C. This is an upper bound; the true uncertainty of a national sum is smaller but
  not known from the map alone.
- The lost stands were denser than the average forest: **182 Mg/ha** of AGB against
  **166.5 Mg/ha**. This fits reports that much of the damage hit spruce stands affected by
  drought and bark beetles (Thonfeld et al., 2022).
- Because of this, *disturbed area × mean density of the cell* underestimates the carbon:
  by 4 % at 0.01°, 7 % at 0.5° and 9 % with one national mean. A model fed with cell means
  misses this, even when the disturbed area itself is passed on correctly.

![Carbon](figures/fig6_carbon_lost_2018_2024.png)

## Limitations

- GFC loss includes harvest and natural disturbance together. Attribution to causes needs other
  data, e.g. the disturbance agent maps of Senf & Seidl (2021).
- GFC was not built as a consistent time series: input data and algorithm changed over the
  years, and year-to-year changes should be read with care. The debate after Ceccherini et al.
  (2020) on harvest trends in Europe shows how much this matters.
- The GFC gain layer only covers 2000–2012 and is not used here, so the "recovering forest"
  layers simply assume that disturbed stands regrow. They are a proxy, not a forest age map (see Besnard et al., 2021).
- The 30 % canopy threshold and the 50 % majority rule are single choices; other thresholds
  would change the numbers but not the main pattern.
- Carbon "in the lost biomass" is not the same as an emission. Harvested wood goes into
  products, and dead wood decays over years. Below-ground biomass, dead wood and soil carbon
  are not included.
- Satellite biomass maps have large errors for single pixels and tend to underestimate very
  dense forests (Santoro et al., 2021). Using the 2017 map for losses in 2018 assumes no change
  in between.
- A next step would be to compare these numbers with flux products such as FLUXCOM-X and with
  the forest land category of Germany's greenhouse gas inventory, keeping in mind that the two
  count the forest sink differently (Grassi et al., 2018).

## How to run

```bash
pip install -r requirements.txt
python run_analysis.py        # a few seconds, uses the aggregated files in data/processed/
pytest -q tests               # unit tests of the aggregation functions
```

To start from the original 30 m tiles, see [`data/README.md`](data/README.md).

## Repository structure

```
├── run_analysis.py              main analysis: statistics, scale experiments, carbon, figures
├── src/
│   ├── preprocess_gfc.py        30 m GFC tiles -> 0.01° area sums
│   ├── preprocess_carbon.py     biomass of the lost 30 m pixels -> 0.01° sums
│   ├── grid.py                  mosaic of the tiles, country mask
│   └── aggregate.py             fractional and dominant-class aggregation
├── data/
│   ├── download_gfc.py          download of the original GFC tiles (1.5 GB)
│   ├── download_biomass.py      download of the CCI Biomass tiles (0.6 GB)
│   ├── processed/               aggregated 0.01° files (included)
│   └── raw/                     country borders
├── outputs/                     CSV tables and results_summary.json
├── figures/                     figures 1–6
├── tests/                       unit tests and the two window checks
└── docs/references.bib
```

## References

- Besnard, S., Koirala, S., Santoro, M., et al. (2021): Mapping global forest age from forest inventories, biomass and climate data. *Earth System Science Data*, 13, 4881–4896. https://doi.org/10.5194/essd-13-4881-2021
- Ceccherini, G., Duveiller, G., Grassi, G., et al. (2020): Abrupt increase in harvested forest area over Europe after 2015. *Nature*, 583, 72–77. https://doi.org/10.1038/s41586-020-2438-y
- Grassi, G., House, J., Kurz, W. A., et al. (2018): Reconciling global-model estimates and country reporting of anthropogenic forest CO2 sinks. *Nature Climate Change*, 8, 914–920. https://doi.org/10.1038/s41558-018-0283-x
- Hansen, M. C., Potapov, P. V., Moore, R., et al. (2013): High-resolution global maps of 21st-century forest cover change. *Science*, 342, 850–853. https://doi.org/10.1126/science.1244693
- IPCC (2006): 2006 IPCC Guidelines for National Greenhouse Gas Inventories, Volume 4: Agriculture, Forestry and Other Land Use, Chapter 4: Forest Land (Table 4.3, carbon fraction of dry matter). IGES, Japan.
- Nelson, J. A., Walther, S., Gans, F., et al. (2024): X-BASE: the first terrestrial carbon and water flux products from an extended data-driven scaling framework, FLUXCOM-X. *Biogeosciences*, 21, 5079–5115. https://doi.org/10.5194/bg-21-5079-2024
- Santoro, M., Cartus, O. (2026): ESA Biomass Climate Change Initiative (Biomass_cci): Global datasets of forest above-ground biomass for the years 2005-2012 and 2015-2024, v7.0. NERC EDS Centre for Environmental Data Analysis. https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903
- Santoro, M., Cartus, O., Carvalhais, N., et al. (2021): The global forest above-ground biomass pool for 2010 estimated from high-resolution satellite observations. *Earth System Science Data*, 13, 3927–3950. https://doi.org/10.5194/essd-13-3927-2021
- Senf, C., Seidl, R. (2021): Mapping the forest disturbance regimes of Europe. *Nature Sustainability*, 4, 63–70. https://doi.org/10.1038/s41893-020-00609-y
- Thonfeld, F., Gessner, U., Holzwarth, S., et al. (2022): A first assessment of canopy cover loss in Germany's forests after the 2018–2020 drought years. *Remote Sensing*, 14, 562. https://doi.org/10.3390/rs14030562

## Author

Hamed Jamalzehi – Graduate student, Geodesy and Geoinformation Science, TU Berlin.
Licence: MIT (code). The GFC data are © Hansen/UMD/Google/USGS/NASA under CC BY 4.0. ESA CCI
Biomass data are used under the ESA CCI Biomass terms and conditions (see the CEDA record).
