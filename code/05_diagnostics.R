source(file.path("code", "00_utils.R"))

ln_a <- read_sheet("lnRR_A")
ln_g <- read_sheet("lnRR_G")
hedges <- read_sheet("Hedges_d")

diagnose <- function(data, yi, vi, context, grouping, group) {
  complete <- data[is.finite(data[[yi]]) & is.finite(data[[vi]]), ]
  if (nrow(complete) < 3) return(NULL)
  multilevel <- tryCatch(fit_rma(complete, yi, vi), error = function(error) NULL)
  single <- tryCatch(
    metafor::rma(yi = complete[[yi]], vi = complete[[vi]], method = "REML"),
    error = function(error) NULL
  )
  if (is.null(multilevel) || is.null(single)) return(NULL)
  egger <- tryCatch(
    metafor::regtest(single, model = "lm", predictor = "sei"),
    error = function(error) NULL
  )
  fail_safe <- tryCatch(
    metafor::fsn(single, type = "Rosenthal", alpha = 0.05),
    error = function(error) NULL
  )
  mean_variance <- mean(complete[[vi]], na.rm = TRUE)
  denominator <- sum(multilevel$sigma2) + mean_variance
  i2 <- if (denominator > 0) sum(multilevel$sigma2) / denominator * 100 else NA_real_
  data.frame(
    Context = context,
    Grouping = grouping,
    Group = group,
    K = nrow(complete),
    Studies = length(unique(complete$Study)),
    Sigma2_study = multilevel$sigma2[1],
    Sigma2_experiment = multilevel$sigma2[2],
    Tau2_total = sum(multilevel$sigma2),
    I2 = i2,
    QE = multilevel$QE,
    QE_p = multilevel$QEp,
    Egger_z = if (is.null(egger)) NA_real_ else as.numeric(egger$z),
    Egger_p = if (is.null(egger)) NA_real_ else as.numeric(egger$pval),
    Fail_safe_N = if (is.null(fail_safe)) NA_real_ else as.numeric(fail_safe$fsnum),
    stringsAsFactors = FALSE
  )
}

rows <- list()
for (context in c("A", "G")) {
  context_data <- if (context == "A") ln_a else ln_g
  row <- diagnose(context_data, "lnRR", "var_lnRR", context, "Overall", "All")
  if (!is.null(row)) rows[[length(rows) + 1]] <- row
}

for (driver in unique(hedges$Gcds)) {
  driver_data <- hedges[hedges$Gcds == driver, ]
  row <- diagnose(driver_data, "d_interaction", "var_interaction", "Hedges_d", "GCF_type", driver)
  if (!is.null(row)) rows[[length(rows) + 1]] <- row
}

diagnostics <- do.call(rbind, rows)
write.csv(diagnostics, file.path(results_dir, "diagnostics.csv"), row.names = FALSE)

leave_one_out <- function(data, yi, vi, context, grouping, group) {
  complete <- data[is.finite(data[[yi]]) & is.finite(data[[vi]]), ]
  studies <- unique(complete$Study)
  max_studies <- suppressWarnings(as.integer(Sys.getenv("META_MAX_LOO_STUDIES", "0")))
  if (!is.na(max_studies) && max_studies > 0) {
    studies <- head(studies, max_studies)
  }
  if (length(studies) < 3) return(NULL)
  rows <- list()
  for (study in studies) {
    message("Leave-one-out: ", context, " / ", grouping, " / ", group, " / study ", study)
    subset <- complete[complete$Study != study, ]
    model <- tryCatch(fit_rma(subset, yi, vi), error = function(error) NULL)
    if (is.null(model)) next
    rows[[length(rows) + 1]] <- data.frame(
      Context = context,
      Grouping = grouping,
      Group = group,
      Excluded_study = study,
      Estimate = as.numeric(model$b[1]),
      CI_lower = as.numeric(model$ci.lb[1]),
      CI_upper = as.numeric(model$ci.ub[1]),
      P_value = as.numeric(model$pval[1]),
      K_remaining = model$k,
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0) NULL else do.call(rbind, rows)
}

loo_rows <- list()
for (context in c("A", "G")) {
  context_data <- if (context == "A") ln_a else ln_g
  row <- leave_one_out(context_data, "lnRR", "var_lnRR", context, "Overall", "All")
  if (!is.null(row)) loo_rows[[length(loo_rows) + 1]] <- row
}
for (driver in unique(hedges$Gcds)) {
  driver_data <- hedges[hedges$Gcds == driver, ]
  row <- leave_one_out(driver_data, "d_interaction", "var_interaction", "Hedges_d", "GCF_type", driver)
  if (!is.null(row)) loo_rows[[length(loo_rows) + 1]] <- row
}

if (length(loo_rows) > 0) {
  leave_one_out_results <- do.call(rbind, loo_rows)
  write.csv(
    leave_one_out_results,
    file.path(results_dir, "leave_one_study_out.csv"),
    row.names = FALSE
  )
}
