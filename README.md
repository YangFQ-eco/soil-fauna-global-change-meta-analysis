# Shared data and analysis code

This directory contains the study-level database and core R code for the global meta-analysis of global change drivers and soil fauna effects on ecosystem functioning.

## Contents

- `data/SoilFauna_GlobalChange_Database.xlsx`: combined workbook containing the raw 2 x 2 extraction data, lnRR effect sizes, Hedges d effect sizes, interaction moderators, study references, soil-type grouping, and metadata.
- `code/00_utils.R`: shared functions and paths.
- `code/01_recalculate_effect_sizes.R`: recalculation checks for lnRR and Hedges d from the shared means, SDs, and sample sizes.
- `code/02_soil_type_grouping.R`: harmonization of reported soil names into analysis soil groups.
- `code/03_main_effects.R`: multilevel main-effect and subgroup models for lnRR.
- `code/04_interaction_models.R`: individual and interactive Hedges d models, subgroup analyses, and intensity-duration meta-regression.
- `code/05_diagnostics.R`: heterogeneity, publication-bias, and leave-one-study-out diagnostics.
- `code/run_core.R`: runs the data and model scripts without the computationally intensive leave-one-out stage.
- `code/run_appendix_diagnostics.R`: runs the appendix diagnostics.
- `code/run_all.R`: runs both the core workflow and the appendix diagnostics.

## Workbook sheets

- `Overview`: scope, sample counts and software.
- `Metadata`: data dictionary.
- `Raw_extraction_2x2`: extracted study-level means, SDs, sample sizes and moderator variables for the four factorial combinations.
- `lnRR_A`: ambient-context log response ratios and variances.
- `lnRR_G`: global-change-context log response ratios and variances.
- `Hedges_d`: Hedges d and variance for global-change, fauna and interaction effects.
- `Interaction_moderators`: treatment intensity, duration and categorical moderators for the Hedges d analyses.
- `Study_references`: source references.
- `Soil_type_mapping`: soil names and harmonized soil groups.

## Model specification

The main analyses use multilevel random-effects models with `metafor::rma.mv`. Random intercepts are nested as `Study/Expt`, and models use REML. The interaction models use the shared Hedges d effects and variances. Meta-regressions use treatment intensity and duration with a nested study and experiment structure.

## Running the code

Use R 4.4.2 or a compatible later version.

```r
install.packages(c("metafor", "openxlsx"))
setwd("shared_data_code")
source("code/run_core.R")
source("code/run_appendix_diagnostics.R")
```

Generated tables are written to `results/`.

The leave-one-study-out analysis can take a long time with the full dataset. For a quick test, set the environment variable `META_MAX_LOO_STUDIES` to a small integer before running the diagnostics.

## Data scope

The database contains study-level summary statistics extracted from published experiments. It does not contain investigator-level individual observations or redistributed source PDFs.

## Licence

The curated data and source data are released under the Creative Commons Attribution 4.0 International License (CC BY 4.0). The analysis code is released under the MIT License.
