source(file.path("code", "00_utils.R"))

raw <- read_sheet("Raw_extraction_2x2")
ln_a <- read_sheet("lnRR_A")
ln_g <- read_sheet("lnRR_G")
hedges <- read_sheet("Hedges_d")

numeric_columns <- c(
  "Mean_CA", "SD_CA", "N_CA", "Mean_CF", "SD_CF", "N_CF",
  "Mean_TA", "SD_TA", "N_TA", "Mean_TF", "SD_TF", "N_TF"
)
for (column in numeric_columns) {
  raw[[column]] <- suppressWarnings(as.numeric(raw[[column]]))
}

calculate_lnrr <- function(data, treatment, control) {
  ratio <- data[[treatment]] / data[[control]]
  ratio <- ifelse(data$Ygen == "+", ratio, 1 / ratio)
  result <- data.frame(
    Study = data$Study,
    Expt = data$Expt,
    lnRR = suppressWarnings(log(ratio)),
    var_lnRR =
      data[[paste0("SD_", sub("^Mean_", "", treatment))]]^2 /
        (data[[paste0("N_", sub("^Mean_", "", treatment))]] * data[[treatment]]^2) +
      data[[paste0("SD_", sub("^Mean_", "", control))]]^2 /
        (data[[paste0("N_", sub("^Mean_", "", control))]] * data[[control]]^2)
  )
  result$SE_lnRR <- sqrt(result$var_lnRR)
  result[is.finite(result$lnRR) & is.finite(result$var_lnRR), ]
}

calculated_a <- calculate_lnrr(raw, "Mean_CF", "Mean_CA")
calculated_g <- calculate_lnrr(raw, "Mean_TF", "Mean_TA")

compare_effects <- function(calculated, provided, label) {
  merged <- merge(provided, calculated, by = c("Study", "Expt"), suffixes = c("_provided", "_calculated"))
  difference <- abs(merged$lnRR_provided - merged$lnRR_calculated)
  data.frame(
    Dataset = label,
    Provided_rows = nrow(provided),
    Recalculated_rows = nrow(calculated),
    Matched_rows = nrow(merged),
    Max_absolute_difference = max(difference, na.rm = TRUE),
    Differences_above_1e_8 = sum(difference > 1e-8, na.rm = TRUE)
  )
}

audit_lnrr <- rbind(
  compare_effects(calculated_a, ln_a, "lnRR_A"),
  compare_effects(calculated_g, ln_g, "lnRR_G")
)

hedges_raw <- merge(hedges, raw, by = c("Study", "Expt"))
hedges_raw$sign_factor <- ifelse(hedges_raw$Ygen == "+", 1, -1)
hedges_raw$pooled_sd <- sqrt(
  (
    (hedges_raw$N_CA - 1) * hedges_raw$SD_CA^2 +
      (hedges_raw$N_TA - 1) * hedges_raw$SD_TA^2 +
      (hedges_raw$N_CF - 1) * hedges_raw$SD_CF^2 +
      (hedges_raw$N_TF - 1) * hedges_raw$SD_TF^2
  ) /
    (hedges_raw$N_CA + hedges_raw$N_TA + hedges_raw$N_CF + hedges_raw$N_TF - 4)
)
hedges_raw$df_pooled <- with(
  hedges_raw,
  N_CA + N_TA + N_CF + N_TF - 4
)
hedges_raw$J <- 1 - 3 / (4 * hedges_raw$df_pooled - 1)
hedges_raw$calculated_climate <- with(
  hedges_raw,
  ((Mean_TA + Mean_TF) - (Mean_CF + Mean_CA)) / (2 * pooled_sd) * J * sign_factor
)
hedges_raw$calculated_fauna <- with(
  hedges_raw,
  ((Mean_CF + Mean_TF) - (Mean_TA + Mean_CA)) / (2 * pooled_sd) * J * sign_factor
)
hedges_raw$calculated_interaction <- with(
  hedges_raw,
  ((Mean_TF - Mean_TA) - (Mean_CF - Mean_CA)) / (2 * pooled_sd) * J * sign_factor
)

hedges_audit <- data.frame(
  Dataset = c("Hedges_d_climate", "Hedges_d_fauna", "Hedges_d_interaction"),
  Max_absolute_difference = c(
    max(abs(hedges_raw$d_climate - hedges_raw$calculated_climate), na.rm = TRUE),
    max(abs(hedges_raw$d_fauna - hedges_raw$calculated_fauna), na.rm = TRUE),
    max(abs(hedges_raw$d_interaction - hedges_raw$calculated_interaction), na.rm = TRUE)
  )
)

write.csv(calculated_a, file.path(results_dir, "recalculated_lnRR_A.csv"), row.names = FALSE)
write.csv(calculated_g, file.path(results_dir, "recalculated_lnRR_G.csv"), row.names = FALSE)
write.csv(audit_lnrr, file.path(results_dir, "effect_size_recalculation_audit_lnRR.csv"), row.names = FALSE)
write.csv(hedges_audit, file.path(results_dir, "effect_size_recalculation_audit_Hedges_d.csv"), row.names = FALSE)
