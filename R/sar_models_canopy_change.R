# =============================================================================
# Tree Canopy Change and Neighborhood Socioeconomic Status
# Spatial regression (SAR) models for Evansville, Indiana, 2003–2024
#
# Author: Esther (Ola) Ayeni, Ball State University
# Part of the dissertation "Seeing, Sharing, and Sustaining Urban Greenspace"
# Approach follows Lockwood & Berland (2019)
#
# Model specification (final, v5):
#   Predictors: % White, median household income (constant 2003 dollars),
#               and housing age (% of housing units built before 1960)
#   % Bachelor's degree was dropped because it is highly correlated with
#   median household income (r > 0.7 in all three periods).
#
# Two model families:
#   1. Legacy models:            canopy change ~ SES at the START of the period
#   2. Concurrent change models: canopy change ~ SES change over the same period
#
# Dependent variables (percentage-point change in tract canopy cover):
#   chg_03_14 = 2003–2014,  chg_14_24 = 2014–2024,  chg_03_24 = 2003–2024
#
# For each model, an OLS baseline is fit, Lagrange Multiplier (Rao's score)
# tests check for spatial dependence, and a spatial lag or spatial error model
# is selected when warranted.
# =============================================================================

library(sf)
library(spdep)
library(spatialreg)
library(dplyr)
library(tidyr)
library(tibble)
library(tidycensus)

# -----------------------------------------------------------------------------
# 0. FILE PATHS
# Input data are not included in this repository (see data/README.md).
# Place the files in data/ or edit these paths.
# -----------------------------------------------------------------------------

tracts_path <- "data/canopy_tracts.gdb"          # File geodatabase
tracts_layer <- "CensusTracts_CanopyEnriched"     # Tract polygons + canopy %
ses_path <- "data/MasterSES_2000_2014_2024.csv"   # Harmonized SES table

# A Census API key is needed for the ACS pull in Section 3.
# Set it once with: tidycensus::census_api_key("YOUR_KEY", install = TRUE)

# =============================================================================
# 1. LOAD AND JOIN DATA
# =============================================================================

tracts <- st_read(tracts_path, layer = tracts_layer)

ses <- read.csv(ses_path, stringsAsFactors = FALSE)

tracts$CTIDFP00 <- as.character(tracts$CTIDFP00)
ses$GEOID       <- as.character(ses$GEOID)

tracts_final <- tracts %>%
  left_join(ses, by = c("CTIDFP00" = "GEOID"))

cat("Rows after SES join:", nrow(tracts_final), "\n")

# =============================================================================
# 1b. CONVERT MEDIAN HOUSEHOLD INCOME TO CONSTANT 2003 DOLLARS
# Allows direct comparison of income across time periods.
# CPI-U annual averages (BLS, 1982-84 = 100):
#   med_inc_00 = Census 2000 via LTDB      -> reported in 1999 dollars
#   MHI_2014   = 2010-2014 ACS 5-year      -> 2014 dollars
#   MHI_2024   = 2020-2024 ACS 5-year      -> 2024 dollars
# =============================================================================

cpi_1999 <- 166.6
cpi_2003 <- 184.0
cpi_2014 <- 236.736
cpi_2024 <- 313.689

tracts_final <- tracts_final %>%
  mutate(
    med_inc_00 = med_inc_00 * (cpi_2003 / cpi_1999),
    MHI_2014   = MHI_2014   * (cpi_2003 / cpi_2014),
    MHI_2024   = MHI_2024   * (cpi_2003 / cpi_2024)
  )

cat("Mean MHI in constant 2003 dollars:\n")
cat("2000:", round(mean(tracts_final$med_inc_00, na.rm = TRUE)), "\n")
cat("2014:", round(mean(tracts_final$MHI_2014,  na.rm = TRUE)), "\n")
cat("2024:", round(mean(tracts_final$MHI_2024,  na.rm = TRUE)), "\n")

# =============================================================================
# 2. ROUND VALUES AND CALCULATE SES CHANGE VARIABLES
# (% Bachelor's is kept for descriptive reporting but not used as a predictor.)
# =============================================================================

tracts_final <- tracts_final %>%
  mutate(
    pct_2003 = round(pct_2003, 2),
    pct_2014 = round(pct_2014, 2),
    pct_2024 = round(pct_2024, 2),

    chg_03_14 = round(chg_03_14, 2),
    chg_14_24 = round(chg_14_24, 2),
    chg_03_24 = round(chg_03_24, 2),

    white_pct_00 = round(white_pct_00, 2),
    bach_pct_00  = round(bach_pct_00,  2),
    med_inc_00   = round(med_inc_00,   0),

    PctWhite_2014 = round(PctWhite_2014, 2),
    PctBach_2014  = round(PctBach_2014,  2),
    MHI_2014      = round(MHI_2014,      0),

    PctWhite_2024 = round(PctWhite_2024, 2),
    PctBach_2024  = round(PctBach_2024,  2),
    MHI_2024      = round(MHI_2024,      0),

    chg_white_00_14 = PctWhite_2014 - white_pct_00,
    chg_bach_00_14  = PctBach_2014  - bach_pct_00,
    chg_mhi_00_14   = MHI_2014      - med_inc_00,

    chg_white_14_24 = PctWhite_2024 - PctWhite_2014,
    chg_bach_14_24  = PctBach_2024  - PctBach_2014,
    chg_mhi_14_24   = MHI_2024      - MHI_2014,

    chg_white_00_24 = PctWhite_2024 - white_pct_00,
    chg_bach_00_24  = PctBach_2024  - bach_pct_00,
    chg_mhi_00_24   = MHI_2024      - med_inc_00
  )

cat("\nSES change variables created.\n")

# =============================================================================
# 3. HOUSING AGE VARIABLE (pct_pre1960)
# Pulled from ACS table B25034 (Year Structure Built) and harmonized to the
# tract boundaries used for the canopy data.
# =============================================================================

housing_age_raw <- get_acs(
  geography = "tract",
  state     = "IN",
  county    = "Vanderburgh",
  variables = paste0("B25034_0", sprintf("%02d", 1:11)),
  year      = 2022,
  survey    = "acs5"
)

housing_age <- housing_age_raw %>%
  select(GEOID, variable, estimate) %>%
  pivot_wider(names_from = variable, values_from = estimate) %>%
  mutate(
    total_units   = B25034_001,
    units_pre1960 = B25034_009 + B25034_010 + B25034_011,
    pct_pre1960   = round((units_pre1960 / total_units) * 100, 2)
  ) %>%
  select(GEOID, total_units, units_pre1960, pct_pre1960)

# --- Harmonization: exclude out-of-city and group-quarters tracts ---
out_of_city <- c("18163010501", "18163010502", "18163010600",
                 "18163010701", "18163010702", "18163010800")
group_quarters <- c("18163980100", "18163980200", "18163980300",
                    "18163980500", "18163980600")

housing_age_clean <- housing_age %>%
  filter(!GEOID %in% c(group_quarters, out_of_city)) %>%
  mutate(GEOID = case_when(
    GEOID == "18163001101" ~ "18163001100",  # CT 11.01 renumbered
    GEOID == "18163003805" ~ "18163003804",  # CT 38.05 renumbered
    TRUE ~ GEOID
  ))

# --- Weighted aggregation of split tracts back to their parent tract ---
# CT 104.03 splits into two children (104.05, 104.06); CT 104.04 exists in
# both vintages and passes through unchanged. Weighted by housing units, the
# correct denominator for % of units built before 1960.

split_tracts <- tribble(
  ~parent_GEOID,  ~child_GEOIDs,
  "18163000201", c("18163000203", "18163000204"),
  "18163000202", c("18163000205"),
  "18163010100", c("18163010101", "18163010102"),
  "18163010201", c("18163010204", "18163010208"),
  "18163010202", c("18163010207"),
  "18163010203", c("18163010205", "18163010206"),
  "18163010403", c("18163010405", "18163010406")
)

all_children <- unique(unlist(split_tracts$child_GEOIDs))

split_results <- do.call(rbind, lapply(seq_len(nrow(split_tracts)), function(i) {
  parent_GEOID <- split_tracts$parent_GEOID[i]
  child_GEOIDs <- split_tracts$child_GEOIDs[[i]]

  children <- housing_age_clean %>% filter(GEOID %in% child_GEOIDs)

  total_units  <- sum(children$total_units, na.rm = TRUE)
  units_pre    <- sum(children$units_pre1960, na.rm = TRUE)
  pct_weighted <- if (total_units > 0) round((units_pre / total_units) * 100, 2) else NA

  data.frame(
    GEOID         = parent_GEOID,
    total_units   = total_units,
    units_pre1960 = units_pre,
    pct_pre1960   = pct_weighted
  )
}))

housing_age_harmonized <- housing_age_clean %>%
  filter(!GEOID %in% all_children) %>%
  bind_rows(split_results) %>%
  arrange(GEOID)

cat("Harmonized housing age tracts:", nrow(housing_age_harmonized), "\n")

tracts_final <- tracts_final %>%
  left_join(
    housing_age_harmonized %>% select(GEOID, pct_pre1960),
    by = c("CTIDFP00" = "GEOID")
  )

cat("Rows after housing age join:", nrow(tracts_final), "\n")
cat("NAs in pct_pre1960:", sum(is.na(tracts_final$pct_pre1960)),
    "(expected: 2, Tracts 28 and 29)\n")

# =============================================================================
# 4. BUILD SPATIAL WEIGHTS MATRIX (queen contiguity, row-standardized)
# =============================================================================

nb <- poly2nb(tracts_final, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

cat("\nSpatial weights built. Average neighbors:", mean(card(nb)), "\n")

# =============================================================================
# 5. HELPER FUNCTION
# Fits an OLS baseline, runs Lagrange Multiplier diagnostics, and selects
# OLS, a spatial lag model, or a spatial error model.
# =============================================================================

run_sar_model <- function(data, nb, lw, dep_var, white_var, mhi_var,
                          age_var, year_label) {

  cat("\n", rep("=", 65), "\n", sep = "")
  cat("MODEL:", year_label, "\n")
  cat(rep("=", 65), "\n", sep = "")

  vars <- c(dep_var, white_var, mhi_var, age_var)

  model_data <- data %>%
    st_drop_geometry() %>%
    select(all_of(vars)) %>%
    na.omit()

  # Rebuild the weights for complete cases only
  n_removed <- nrow(data) - nrow(model_data)
  if (n_removed > 0) {
    cat("Note:", n_removed, "row(s) removed due to missing values\n")
    keep_idx <- complete.cases(st_drop_geometry(data)[, vars])
    nb_sub <- subset(nb, keep_idx)
    lw_sub <- nb2listw(nb_sub, style = "W", zero.policy = TRUE)
  } else {
    lw_sub <- lw
  }

  formula <- as.formula(
    paste(dep_var, "~", white_var, "+", mhi_var, "+", age_var)
  )

  cat("\n--- OLS Baseline ---\n")
  ols <- lm(formula, data = model_data)
  print(summary(ols))

  cat("\n--- Lagrange Multiplier Tests ---\n")
  lm_tests <- lm.RStests(ols, lw_sub,
                         test = c("RSlag", "RSerr", "adjRSlag", "adjRSerr"))
  print(lm_tests)

  lag_p  <- lm_tests$RSlag$p.value
  err_p  <- lm_tests$RSerr$p.value
  rlag_p <- lm_tests$adjRSlag$p.value
  rerr_p <- lm_tests$adjRSerr$p.value

  cat("\n--- Model Selection ---\n")
  cat("RSlag p-value:    ", round(lag_p,  4), "\n")
  cat("RSerr p-value:    ", round(err_p,  4), "\n")
  cat("adjRSlag p-value: ", round(rlag_p, 4), "\n")
  cat("adjRSerr p-value: ", round(rerr_p, 4), "\n\n")

  if (lag_p >= 0.05 & err_p >= 0.05) {
    cat(">> Neither test significant: OLS is adequate\n")
    return(list(model = ols, type = "OLS"))
  }

  if (lag_p < 0.05 & err_p < 0.05) {
    # Both significant: use the robust tests to choose
    use_lag <- rlag_p < rerr_p
  } else {
    use_lag <- lag_p < 0.05
  }

  if (use_lag) {
    cat(">> Selected: SPATIAL LAG MODEL\n")
    final_model <- lagsarlm(formula, data = model_data,
                            listw = lw_sub, zero.policy = TRUE)
    model_type <- "Spatial Lag"
  } else {
    cat(">> Selected: SPATIAL ERROR MODEL\n")
    final_model <- errorsarlm(formula, data = model_data,
                              listw = lw_sub, zero.policy = TRUE)
    model_type <- "Spatial Error"
  }

  cat("\n--- Final", model_type, "Model Results ---\n")
  print(summary(final_model))

  # Pseudo-R² for spatial models (squared correlation of fitted and observed)
  pseudo_r2 <- round(cor(final_model$fitted.values, final_model$y)^2, 3)
  cat("\nPseudo-R²:", pseudo_r2, "\n")

  list(model = final_model, type = model_type)
}

# =============================================================================
# 6A. LEGACY MODELS
# Canopy change ~ SES (White + MHI) at the START of the period + housing age
# Note: pct_pre1960 is a single 2022 ACS snapshot used as a proxy for housing
# stock age in all periods; historical tract-level housing age is not
# available for the 2000 or 2014 vintages.
# =============================================================================

legacy_03_14 <- run_sar_model(
  tracts_final, nb, lw, "chg_03_14", "white_pct_00", "med_inc_00",
  "pct_pre1960", "LEGACY: Canopy Change 2003-2014 ~ 2000 SES + Housing Age"
)

legacy_14_24 <- run_sar_model(
  tracts_final, nb, lw, "chg_14_24", "PctWhite_2014", "MHI_2014",
  "pct_pre1960", "LEGACY: Canopy Change 2014-2024 ~ 2014 SES + Housing Age"
)

legacy_03_24 <- run_sar_model(
  tracts_final, nb, lw, "chg_03_24", "white_pct_00", "med_inc_00",
  "pct_pre1960", "LEGACY: Canopy Change 2003-2024 ~ 2000 SES + Housing Age"
)

# =============================================================================
# 6B. CONCURRENT CHANGE MODELS
# Canopy change ~ SES change (White + MHI) over the same period + housing age
# Housing age is static (2022 snapshot), so it enters as a level.
# =============================================================================

conc_chg_03_14 <- run_sar_model(
  tracts_final, nb, lw, "chg_03_14", "chg_white_00_14", "chg_mhi_00_14",
  "pct_pre1960", "CONCURRENT CHANGE: 2003-2014 ~ SES Change 2000-2014 + Housing Age"
)

conc_chg_14_24 <- run_sar_model(
  tracts_final, nb, lw, "chg_14_24", "chg_white_14_24", "chg_mhi_14_24",
  "pct_pre1960", "CONCURRENT CHANGE: 2014-2024 ~ SES Change 2014-2024 + Housing Age"
)

conc_chg_03_24 <- run_sar_model(
  tracts_final, nb, lw, "chg_03_24", "chg_white_00_24", "chg_mhi_00_24",
  "pct_pre1960", "CONCURRENT CHANGE: 2003-2024 ~ SES Change 2000-2024 + Housing Age"
)

# =============================================================================
# 7. SUMMARY OF SELECTED MODEL TYPES
# =============================================================================

model_summary <- tibble(
  family = rep(c("Legacy", "Concurrent change"), each = 3),
  period = rep(c("2003-2014", "2014-2024", "2003-2024"), times = 2),
  selected_model = c(legacy_03_14$type, legacy_14_24$type, legacy_03_24$type,
                     conc_chg_03_14$type, conc_chg_14_24$type, conc_chg_03_24$type)
)

print(model_summary)

dir.create("output", showWarnings = FALSE)
write.csv(model_summary, "output/model_selection_summary.csv", row.names = FALSE)
