source(file.path("code", "00_utils.R"))

raw <- read_sheet("Raw_extraction_2x2")
ln_a <- read_sheet("lnRR_A")
ln_g <- read_sheet("lnRR_G")
soil_map <- read_sheet("Soil_type_mapping")

ln_a$Global_context <- "A"
ln_g$Global_context <- "G"
effects <- rbind(ln_a, ln_g)
metadata <- unique(raw[, c(
  "Study", "Expt", "GCF_type", "Ecosystem_type", "Soil_type",
  "Function", "Soil_fauna_group", "Faunal_group", "Body_size"
)])
metadata$Body_size <- ifelse(metadata$Body_size == "macro and meso", "macro/meso", metadata$Body_size)
metadata$Body_size <- ifelse(metadata$Body_size == "meso and micro", "micro", metadata$Body_size)
metadata$Faunal_group <- ifelse(
  metadata$Faunal_group %in% c("Predator", "Bacterivore", "Fungivore", "Root-feeder"),
  "Consumers",
  ifelse(metadata$Faunal_group == "Ecosystem engineer", "Engineers", metadata$Faunal_group)
)
metadata <- merge(metadata, soil_map, by = "Soil_type", all.x = TRUE)
analysis <- merge(effects, metadata, by = c("Study", "Expt"))

overall_groups <- split(analysis, analysis$Global_context)
results <- list()
for (context in names(overall_groups)) {
  model <- tryCatch(fit_rma(overall_groups[[context]], "lnRR", "var_lnRR"), error = function(error) NULL)
  if (!is.null(model)) results[[length(results) + 1]] <- model_row(model, context, "Overall", "All")
}

groupings <- c(
  GCF_type = "GCF_type",
  Ecosystem = "Ecosystem_type",
  Soil_type = "Soil_group",
  Function = "Function",
  Body_size = "Body_size",
  Faunal_group = "Faunal_group"
)
for (grouping in names(groupings)) {
  column <- groupings[[grouping]]
  for (context in c("A", "G")) {
    subset_context <- overall_groups[[context]]
    values <- unique(subset_context[[column]])
    values <- values[!is.na(values) & values != ""]
    for (value in values) {
      subset_group <- subset_context[subset_context[[column]] == value, ]
      if (nrow(subset_group) < 3) next
      row <- fit_group(subset_group, value, "lnRR", "var_lnRR", context, grouping)
      if (!is.null(row)) results[[length(results) + 1]] <- row
    }
  }
}

main_results <- do.call(rbind, results)
write.csv(main_results, file.path(results_dir, "main_effects_and_subgroups.csv"), row.names = FALSE)
