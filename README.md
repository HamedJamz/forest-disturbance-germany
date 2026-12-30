# Forest disturbance and carbon in Germany: what survives on a model grid?

## Research question

Satellites map forest loss at 30 m; carbon models run at 0.25° to 1°. How much of Germany's
2018–2024 disturbance, and of the carbon stored in the lost trees, survives when the 30 m data are
turned into coarse model input?

## Key findings

1. **Majority-class maps lose the disturbance.** If a cell only receives its dominant class, 39 % of
   the 2018–2024 disturbed area is kept at 0.01°, 18 % at 0.1° and nothing from 0.25°. This depends on
   the 50 % majority rule: with a 30 % rule, whole cells are flagged and 92 % of the area is kept at
   0.5°, but not in the right place.
2. **Cell fractions keep the area but dilute hotspots.** The most affected cell falls from 99 %
   disturbed at 0.01° to 41 % at 0.5° and 26 % at 1°.
3. **Loss rose sharply after 2017:** from 347 km²/yr (2001–2017) to 1,208 km²/yr (2018–2024), with a
   peak of 2,017 km² in 2021.
4. **The lost trees held about 73 Tg C above ground** (2017 biomass map). This is a stock, not an
   emission.

![Forest loss at four grid resolutions](figures/fig3_loss_at_four_resolutions.png)

## Data

| Data | Use | Source |
|---|---|---|
| Global Forest Change v1.12 | tree cover 2000, year of loss, 30 m | Hansen et al. (2013), [10.1126/science.1244693](https://doi.org/10.1126/science.1244693) |
| ESA CCI Biomass v7.0, year 2017 | above-ground biomass and its standard deviation, 100 m | Santoro & Cartus (2026), [10.5285/6429d1aafe1e43b9b414e4a5a7f8b903](https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903) |
| Natural Earth 1:10m | border of Germany | public domain |

## Method

1. The 30 m tiles are summed to 0.01° areas of forest (tree cover ≥ 30 % in 2000) and yearly loss.
2. Each pixel lost in 2018–2024 takes the biomass of the 100 m pixel that contains its centre. The
   2017 map is used because it is the last one before the losses. Carbon = 0.47 × biomass (IPCC default).
3. The 0.01° data are aggregated to 0.05°–1° as fractions and as dominant classes, and both are
   compared with the 30 m totals.

Details and sensitivity tests: [`docs/methods.md`](docs/methods.md).

## Carbon estimate and its uncertainty

| Quantity | Value |
|---|---|
| Carbon in the above-ground biomass of forest lost in 2018–2024 | 72.5 Tg C |
| If all map errors were fully correlated (1σ) | ± 30 Tg C |
| If stands had grown by an assumed 1 / 2 / 3 % per year between 2017 and their loss | 76 / 79 / 82 Tg C |
| Spherical instead of ellipsoidal pixel areas | about −0.4 % |

- **Stock loss is not an emission.** Harvested wood goes into products and dead wood decays over
  years. Roots, dead wood and soil are not included.
- **The effect of coarse biomass data is not resolved.** Disturbed area × mean cell biomass gives 4–7 %
  less carbon than the pixel-level sum. But the mean includes forest lost before 2018, which carries
  little biomass in 2017. Leaving that forest out changes the result to between +4 % and −2 %, so the
  data do not show a clear bias.

![Carbon in the lost biomass](figures/fig6_carbon_lost_2018_2024.png)

## Validation

- Loss in 2018–2021 is 548,000 ha. Thonfeld et al. (2022) report 501,000 ha of canopy cover loss for
  January 2018 to April 2021 from Sentinel-2 and Landsat-8. Methods and periods differ, so this is a
  check of the order of magnitude, not an accuracy assessment.
- Both preprocessing steps are tested end to end on synthetic rasters against independent pixel counts.
- `run_analysis.py` runs 13 consistency checks and stops with an error if one fails.
- **Missing:** an accuracy assessment of the loss map with reference samples, and a comparison with
  National Forest Inventory biomass.

## Limitations

- The loss data include harvest and do not separate causes. Their algorithm changed over time, so
  year-to-year differences need care.
- Only the 30 % tree cover threshold was tested. Other thresholds need the original tiles
  (`TC_THRESHOLD` in `src/preprocess_gfc.py`).
- Biomass maps have large errors for single pixels and underestimate very dense forest.

## Reproduce

```bash
pip install -r requirements.txt
python -m pytest
python run_analysis.py        # a few seconds, uses the 0.01° files in data/processed/
```

Rebuilding from the 30 m tiles (2.1 GB download) is described in [`data/README.md`](data/README.md).
Tested with Python 3.12 and 3.13.

## Origin of the components

| Component | Origin |
|---|---|
| Loss, biomass and border data | external, listed above |
| Fractional and dominant-class aggregation | standard methods, implemented in `src/aggregate.py` |
| Carbon fraction 0.47 | IPCC (2006) default |
| Scale and carbon comparison, sensitivity tests, code and figures | this project |

The December 2026 revision (sensitivity tests, synthetic tests and documentation) was made with the
help of an AI assistant (Claude, Anthropic).

## References and licence

References: [`docs/methods.md`](docs/methods.md#references) and
[`docs/references.bib`](docs/references.bib). Code: MIT. GFC data: © Hansen/UMD/Google/USGS/NASA, CC BY
4.0. ESA CCI Biomass: see the terms in the CEDA record.

Hamed Jamalzehi, Graduate Student, Geodesy and Geoinformation Science, TU Berlin
