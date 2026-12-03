# Tree Canopy Change and Neighborhood Socioeconomic Status in Evansville, Indiana (2003–2024)

Spatial regression analysis testing whether changes in urban tree canopy across Evansville, Indiana, are associated with neighborhood socioeconomic conditions. This analysis is part of my Ph.D. dissertation in Environmental Sciences at Ball State University, *Seeing, Sharing, and Sustaining Urban Greenspace: Integrating Geospatial Analytics, Community Use, and Time-Series Change*.

**Author:** Esther (Ola) Ayeni · **Language:** R

## Research question

Do neighborhoods with different racial composition, income, and housing age experience different amounts of tree canopy gain or loss over time, and does canopy change track changes in neighborhood socioeconomic status?

## Data

| Source | Description |
|---|---|
| Canopy cover | Percent tree canopy per census tract for 2003, 2014, and 2024, estimated from stratified random point sampling of NAIP aerial imagery |
| Socioeconomic status (SES) | % White and median household income from the 2000 Census (via the Longitudinal Tract Database), 2010–2014 ACS, and 2020–2024 ACS |
| Housing age | % of housing units built before 1960, ACS 2018–2022 table B25034, pulled with `tidycensus` |

The input data are not included in this repository (see [`data/README.md`](data/README.md)).

## Methods

1. **Longitudinal harmonization.** Census tract boundaries from 2000, 2010, and 2020 are reconciled to a common framework. Renumbered tracts are recoded, out-of-city and group-quarters tracts are excluded, and tracts that split between vintages are aggregated back to their parent tract using housing-unit weights.
2. **Inflation adjustment.** Median household income is converted to constant 2003 dollars using CPI-U annual averages, so income is comparable across periods.
3. **Variable selection.** % Bachelor's degree was dropped because it is highly correlated with income (r > 0.7 in all periods). Final predictors are % White, median household income, and housing age.
4. **Spatial weights.** Queen contiguity, row-standardized.
5. **Model selection.** For each model, an OLS baseline is fit and Lagrange Multiplier (Rao's score) tests check for spatial dependence. If neither test is significant, OLS is kept. Otherwise a spatial lag or spatial error model is fit, using the robust tests to decide when both standard tests are significant.

Two model families are estimated for three periods (2003–2014, 2014–2024, and 2003–2024):

- **Legacy models:** canopy change ~ SES at the start of the period + housing age
- **Concurrent change models:** canopy change ~ change in SES over the same period + housing age

## Results

| Model family | 2003–2014 | 2014–2024 | 2003–2024 |
|---|---|---|---|
| Legacy | OLS | Spatial error | Spatial error |
| Concurrent change | OLS | Spatial lag | OLS |

Spatial dependence was present in the more recent and full-period models, so accounting for it matters for valid inference. Overall, associations between canopy change and neighborhood SES were weak. Full results are reported in a manuscript in preparation: *Tree canopy loss in Evansville, Indiana, 2003–2024: Accelerating, spatially clustered, and weakly related to neighborhood socioeconomic status.*

## Repository structure

```
├── R/
│   └── sar_models_canopy_change.R   # Full analysis: harmonization, models, summary
├── data/
│   └── README.md                    # Expected input files (data not included)
├── output/                          # Model selection summary is written here
└── README.md
```

## How to run

1. Install the R packages:
   ```r
   install.packages(c("sf", "spdep", "spatialreg", "dplyr", "tidyr", "tibble", "tidycensus"))
   ```
2. Get a free Census API key at https://api.census.gov/data/key_signup.html and set it once:
   ```r
   tidycensus::census_api_key("YOUR_KEY", install = TRUE)
   ```
3. Place the input files in `data/` (see `data/README.md`).
4. From the repository root, run:
   ```r
   source("R/sar_models_canopy_change.R")
   ```

## Reference

The legacy and change model design follows Lockwood, B., & Berland, A. (2019), *Cities and the Environment (CATE)*, 12(1), Article 6, which used spatial autoregressive models to relate street tree change in Indianapolis to neighborhood socioeconomic factors. https://digitalcommons.lmu.edu/cate/vol12/iss1/6/
