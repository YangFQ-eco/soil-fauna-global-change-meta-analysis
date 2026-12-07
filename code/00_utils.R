required_packages <- c("metafor", "openxlsx")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

project_root <- getwd()
database_file <- file.path(project_root, "data", "SoilFauna_GlobalChange_Database.xlsx")
results_dir <- file.path(project_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

read_sheet <- function(sheet) {
  as.data.frame(
    openxlsx::read.xlsx(database_file, sheet = sheet, check.names = FALSE)
  )
}

fit_rma <- function(data, yi, vi) {
  metafor::rma.mv(
    yi = data[[yi]],
    V = data[[vi]],
    random = ~ 1 | Study / Expt,
    data = data,
    method = "REML"
  )
}

model_row <- function(model, context, grouping, group) {
  data.frame(
    Context = context,
    Grouping = grouping,
    Group = group,
    Estimate = as.numeric(model$b[1]),
    SE = sqrt(as.numeric(model$vb[1, 1])),
    CI_lower = as.numeric(model$ci.lb[1]),
    CI_upper = as.numeric(model$ci.ub[1]),
    P_value = as.numeric(model$pval[1]),
    K = model$k,
    Studies = model$s.nlevels[1],
    Sigma2_study = model$sigma2[1],
    Sigma2_experiment = model$sigma2[2],
    Tau2_total = sum(model$sigma2),
    QE = model$QE,
    QE_p = model$QEp,
    stringsAsFactors = FALSE
  )
}

fit_group <- function(data, group_value, yi, vi, context, grouping) {
  result <- tryCatch(
    fit_rma(data, yi = yi, vi = vi),
    error = function(error) NULL
  )
  if (is.null(result)) {
    return(NULL)
  }
  model_row(result, context, grouping, as.character(group_value))
}
