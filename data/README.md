# Input data

The input data are not included in this repository. The script expects two files in this folder:

| File | Contents |
|---|---|
| `canopy_tracts.gdb` (layer `CensusTracts_CanopyEnriched`) | Census tract polygons for Evansville, Indiana (NAD83 / UTM zone 16N) with percent canopy cover for 2003, 2014, and 2024 (`pct_2003`, `pct_2014`, `pct_2024`) and change variables (`chg_03_14`, `chg_14_24`, `chg_03_24`). Tract ID field: `CTIDFP00`. |
| `MasterSES_2000_2014_2024.csv` | Harmonized tract-level SES variables keyed by `GEOID`: `white_pct_00`, `bach_pct_00`, `med_inc_00` (2000), `PctWhite_2014`, `PctBach_2014`, `MHI_2014`, and `PctWhite_2024`, `PctBach_2024`, `MHI_2024`. |

Housing age (ACS table B25034) is downloaded automatically with `tidycensus`.

SES variables come from public sources: the 2000 Census via the Longitudinal Tract Database (LTDB) and American Community Survey 5-year estimates. Canopy estimates were derived from NAIP aerial imagery.
