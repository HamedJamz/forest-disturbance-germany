# Methods and sensitivity tests

## From 30 m to 0.01°

- The GFC tiles are read in strips. For every 0.01° cell (40 × 40 pixels), `src/preprocess_gfc.py` sums
  the forest area in 2000 and the area lost in each year 2001–2024.
- Pixel areas are computed on a sphere with the authalic radius. For Germany this gives 356,380 km²,
  0.36 % less than the area of the same polygon on the WGS84 ellipsoid. The published areas were not
  rescaled; ratios are not affected.
- Forest means tree canopy cover ≥ 30 % in 2000. It covers 125,000 km² (35 % of Germany). This
  definition differs from the National Forest Inventory.
- The border is rasterised at 0.001° and averaged, so each cell carries its share inside Germany.
- GFC loss means stand-replacing loss of tree cover, including harvest, storm, drought and beetle damage.

![Forest and loss map](../figures/fig1_forest_and_loss_map.png)
![Annual loss](../figures/fig2_annual_loss_germany.png)

## Aggregation

- **Fractional:** each coarse cell keeps the area of forest and of disturbed forest. All totals are kept.
- **Dominant class:** a cell is forest if more than half of it is forest, and disturbed if more than half
  of that forest is disturbed.

| Grid | Forest area kept | Disturbed area kept (2018–2024) | Highest disturbed share in one cell |
|---|---|---|---|
| 0.01° | 90 % | 39 % | 99 % |
| 0.1° | 70 % | 18 % | 80 % |
| 0.25° | 59 % | 0 % | 50 % |
| 0.5° | 52 % | 0 % | 41 % |
| 1° | 34 % | 0 % | 26 % |

![Scale experiment](../figures/fig4_scale_experiment.png)

### Sensitivity to the majority threshold

Disturbed area passed to the model, in % of the 30 m value (`outputs/sensitivity_majority_threshold.csv`):

| Threshold | 0.01° | 0.1° | 0.25° | 0.5° | 1° |
|---|---|---|---|---|---|
| 30 % | 95 | 86 | 92 | 92 | 0 |
| 40 % | 62 | 43 | 24 | 23 | 0 |
| 50 % (used) | 39 | 18 | 0 | 0 | 0 |
| 60 % | 23 | 5 | 0 | 0 | 0 |

A low threshold flags whole cells as disturbed. A total near 100 % is then a balance of areas that are
wrongly added and wrongly removed, not a correct map.

## Model-ready layers at 0.5°

`outputs/model_ready_layers_0p5deg.csv` holds, per cell, the forest fraction in 2000 and the share of it
disturbed in 2001–2010, 2011–2017 and 2018–2024. If disturbed stands regrow, these shares are a rough
proxy for young forest. They are not a forest age map (compare Besnard et al., 2021).

![Model-ready layers](../figures/fig5_model_ready_layers_0p5deg.png)

## Carbon

Every 30 m pixel lost in 2018–2024 takes the above-ground biomass of the 100 m CCI pixel that contains
its centre. The sum is 154 Tg of biomass or 72.5 Tg C, equal to 266 Mt CO₂ if it were all oxidised. The
peak year is 2021 with 17.6 Tg C. The biomass within the 2000 forest holds 978 Tg C in total.

**Timing.** The biomass map is from 2017 and the losses follow on average 4.2 years later (weighted by
carbon). Growth in between is ignored. An assumed net growth of 1, 2 or 3 % per year would raise the
estimate to 75.6, 78.8 or 82.1 Tg C. These rates are examples, not measurements.

**Map error.** Adding the per-pixel standard deviations gives ± 30 Tg C (1σ). This is what random errors
would give if they were fully correlated; it does not include a systematic bias of the map. The real
error correlation is unknown.

**Reference density.** Forest lost in 2018–2024 has a mean biomass of 182 Mg/ha, and all 2000 forest
166 Mg/ha. The second number includes 5,900 km² (4.7 %) that was lost before 2018. If that area carried
no biomass in 2017, the forest still standing had 175 Mg/ha. The real value lies between the two limits.
Difference of *disturbed area × mean density* to the pixel-level sum
(`outputs/sensitivity_density_reference.csv`):

| Grid | Mean of all 2000 forest | Limit: standing forest only |
|---|---|---|
| 0.01° | −4.0 % | +3.6 % |
| 0.1° | −6.3 % | +0.8 % |
| 0.5° | −7.1 % | −0.6 % |
| 1° | −7.4 % | −1.6 % |
| National mean | −8.7 % | −4.2 % |

Storing the biomass of forest lost before 2018 in `src/preprocess_carbon.py` would settle this. It needs
the original tiles.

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
