source(file.path("code", "00_utils.R"))

hedges <- read_sheet("Hedges_d")
moderators <- read_sheet("Interaction_moderators")
analysis <- merge(
  hedges,
  moderators,
  by = c("GCF_type", "Study", "Expt"),
  all.x = TRUE
)

effect_columns <- c(
  Climate = "d_climate",
  Fauna = "d_fauna",
  Interaction = "d_interaction"
)
variance_columns <- c(
  Climate = "var_climate",
  Fauna = "var_fauna",
  Interaction = "var_interaction"
)

model_rows <- list()
for (driver in unique(analysis$GCF_type)) {
  driver_data <- analysis[analysis$GCF_type == driver, ]
  for (effect in names(effect_columns)) {
    complete <- driver_data[
      is.finite(driver_data[[effect_columns[[effect]]]]) &
        is.finite(driver_data[[variance_columns[[effect]]]]),
    ]
    if (nrow(complete) < 3) next
    model <- tryCatch(
      fit_rma(complete, effect_columns[[effect]], variance_columns[[effect]]),
      error = function(error) NULL
    )
    if (!is.null(model)) {
      row <- model_row(model, driver, "Effect", effect)
      row$Effect <- effect
      model_rows[[length(model_rows) + 1]] <- row
    }
  }
}

main_interactions <- do.call(rbind, model_rows)
write.csv(main_interactions, file.path(results_dir, "interaction_main_effects.csv"), row.names = FALSE)

subgroup_columns <- c(
  Body_size = "Body_size",
  Faunal_group = "Faunal_group",
  Ecosystem = "Ecosystem_type",
  Location = "Location",
  Design = "Design",
  Fauna_method = "Fauna_method"
)
subgroup_rows <- list()
for (driver in unique(analysis$GCF_type)) {
  driver_data <- analysis[analysis$GCF_type == driver, ]
  for (grouping in names(subgroup_columns)) {
    column <- subgroup_columns[[grouping]]
    values <- unique(driver_data[[column]])
    values <- values[!is.na(values) & values != ""]
    for (value in values) {
      subset_group <- driver_data[driver_data[[column]] == value, ]
      if (nrow(subset_group) < 3) next
      row <- fit_group(
        subset_group,
        value,
        "d_interaction",
        "var_interaction",
        driver,
        grouping
      )
      if (!is.null(row)) subgroup_rows[[length(subgroup_rows) + 1]] <- row
    }
  }
}

subgroup_results <- do.call(rbind, subgroup_rows)
write.csv(subgroup_results, file.path(results_dir, "interaction_subgroups.csv"), row.names = FALSE)

regression_rows <- list()
for (driver in c("W", "D", "N")) {
  driver_data <- analysis[analysis$GCF_type == driver, ]
  model_data <- driver_data[
    is.finite(driver_data$d_interaction) &
      is.finite(driver_data$var_interaction) &
      is.finite(driver_data$Intensity) &
      is.finite(driver_data$Duration_days),
  ]
  if (nrow(model_data) < 5) next
  model_data$Duration_centered <- model_data$Duration_days - mean(model_data$Duration_days)
  model <- tryCatch(
    metafor::rma.mv(
      yi = d_interaction,
      V = var_interaction,
      mods = ~ Intensity + Duration_centered + Intensity:Duration_centered,
      random = ~ 1 | Study / Expt,
      data = model_data,
      method = "REML"
    ),
    error = function(error) NULL
  )
  if (is.null(model)) next
  covariance <- vcov(model)
  regression_rows[[length(regression_rows) + 1]] <- data.frame(
    GCF_type = driver,
    Term = rownames(covariance),
    Estimate = as.numeric(model$b),
    SE = sqrt(as.numeric(diag(covariance))),
    CI_lower = as.numeric(model$ci.lb),
    CI_upper = as.numeric(model$ci.ub),
    P_value = as.numeric(model$pval),
    K = model$k,
    Studies = model$s.nlevels[1],
    row.names = NULL
  )
}

if (length(regression_rows) > 0) {
  regression_results <- do.call(rbind, regression_rows)
  write.csv(
    regression_results,
    file.path(results_dir, "intensity_duration_models.csv"),
    row.names = FALSE
  )
}

warming <- analysis[analysis$GCF_type == "W", ]
warming <- warming[
  is.finite(warming$d_interaction) &
    is.finite(warming$var_interaction) &
    is.finite(warming$Intensity),
]
if (nrow(warming) >= 3) {
  warming_model <- metafor::rma.mv(
    yi = d_interaction,
    V = var_interaction,
    mods = ~ Intensity,
    random = ~ 1 | Study / Expt,
    data = warming,
    method = "REML"
  )
  b0 <- as.numeric(warming_model$b[1])
  b1 <- as.numeric(warming_model$b[2])
  covariance <- vcov(warming_model)
  zero_crossing <- -b0 / b1
  gradient <- c(-1 / b1, b0 / b1^2)
  zero_se <- sqrt(as.numeric(t(gradient) %*% covariance %*% gradient))
  write.csv(
    data.frame(
      Zero_crossing_C = zero_crossing,
      SE = zero_se,
      CI_lower = zero_crossing - 1.96 * zero_se,
      CI_upper = zero_crossing + 1.96 * zero_se,
      K = warming_model$k,
      Studies = warming_model$s.nlevels[1]
    ),
    file.path(results_dir, "warming_zero_crossing.csv"),
    row.names = FALSE
  )
}
