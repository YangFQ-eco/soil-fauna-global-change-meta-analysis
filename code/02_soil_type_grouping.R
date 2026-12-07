source(file.path("code", "00_utils.R"))

raw <- read_sheet("Raw_extraction_2x2")
soil_values <- unique(as.character(raw$Soil_type))
soil <- trimws(tolower(soil_values))
soil <- ifelse(is.na(soil) | soil == "na", NA, soil)

classify_soil <- function(value) {
  if (is.na(value)) return(NA_character_)
  if (value %in% c("fagus sylvatica", paste0("carex", intToUtf8(8209), "sphagnum"))) {
    return(NA_character_)
  }
  if (grepl("organic|peat|histosol|mor", value)) return("Histosol")
  if (grepl("luvisol|acrisol|acriso|ultisol|ustalfs|ypic paleudult|luvisol on loess", value)) return("Luvisol")
  if (grepl("cambisol|inceptisol|eutric cambisol|humic cambisol|mat-cryic cambisol|stagni-vertic cambisol|brown earth|brown earths|brown earth and cinnamon soil|typic dysrudespts|orthic aquisol|gleysol|gleyed paddy soil|stagnic|silt loam glacial till", value)) return("Cambisol")
  if (grepl("ferralsol|oxisol|laterite|zonal red soil|fersalol", value)) return("Ferralsol")
  if (grepl("phaeozem|kastanozem|rendosol|pararendzina|heilutu|chestnut|chernozem|grassland soil|meadow soil|alpine meadow soil|dark brown forest soil", value)) return("Mollisol")
  if (grepl("calcareous soil|calcareous alluvial", value)) return("Calcisol")
  if (grepl("^sandy$|^sand$|loamy sand|sandy loam|sandy soil|sandy utilisol|bagshot sands", value)) return("Arenosol")
  if (grepl("dytric|eutric fluvials|surface water clay|alluvial", value)) return("Fluvisol")
  if (grepl("anthrosol|eum-orthic|chateauguay|nunn|canton|heilutu", value)) return("Anthrosol")
  "Other"
}

soil_map <- data.frame(
  Soil_type = soil_values,
  Soil_group = vapply(soil, classify_soil, character(1)),
  stringsAsFactors = FALSE
)
write.csv(soil_map, file.path(results_dir, "soil_type_grouping.csv"), row.names = FALSE)
