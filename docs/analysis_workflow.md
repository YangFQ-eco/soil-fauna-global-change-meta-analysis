# Analysis workflow

1. Read the shared workbook.
2. Recalculate lnRR_A, lnRR_G and Hedges d from the raw four treatment combinations and verify them against the shared intermediate effect-size sheets.
3. Harmonize reported soil names into the analysis soil groups.
4. Join lnRR effect sizes to study metadata.
5. Fit multilevel lnRR models for ambient and global-change contexts and for each moderator subgroup.
6. Fit individual and interactive Hedges d models by global-change driver.
7. Fit treatment-intensity and duration meta-regressions.
8. Estimate the warming zero crossing.
9. Compute heterogeneity, publication-bias and leave-one-study-out diagnostics.

All models use `metafor::rma.mv`, nested `Study/Expt` random intercepts and REML.
