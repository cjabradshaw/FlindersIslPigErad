get_option <- function(name, default = NULL) {
  arguments <- commandArgs(trailingOnly = TRUE)
  prefix <- paste0(name, "=")
  matches <- arguments[startsWith(arguments, prefix)]
  if (length(matches) > 0) {
    return(sub(prefix, "", matches[[1]], fixed = TRUE))
  }
  position <- match(name, arguments)
  if (!is.na(position) && position < length(arguments)) {
    return(arguments[[position + 1]])
  }
  default
}

triangular_sample <- function(n, low, mode, high) {
  if (high == low) {
    return(rep(low, n))
  }
  u <- stats::runif(n)
  probability <- (mode - low) / (high - low)
  ifelse(
    u < probability,
    low + sqrt(u * (high - low) * (mode - low)),
    high - sqrt((1 - u) * (high - low) * (high - mode))
  )
}

parse_positive_list <- function(value, name) {
  parsed <- suppressWarnings(as.numeric(strsplit(value, ",", fixed = TRUE)[[1]]))
  if (length(parsed) == 0L || any(!is.finite(parsed)) || any(parsed <= 0)) {
    stop(sprintf("%s must be a comma-separated list of positive numbers.", name),
         call. = FALSE)
  }
  parsed
}

summary_row <- function(values, prefix) {
  c(
    setNames(unname(stats::quantile(values, 0.05)), paste0(prefix, "_p05")),
    setNames(stats::median(values), paste0(prefix, "_median")),
    setNames(unname(stats::quantile(values, 0.95)), paste0(prefix, "_p95"))
  )
}

parameters_path <- get_option(
  "--parameters",
  "data/input/flinders_island_pig_subanalysis.csv"
)
national_output_path <- get_option("--national-output")
if (is.null(national_output_path)) {
  stop(
    paste(
      "--national-output is required. Run the full AusVertPestErad",
      "pipeline first and provide its data/output directory."
    ),
    call. = FALSE
  )
}
cost_draws_path <- file.path(national_output_path, "simulation_draws.csv")
scenario_inputs_path <- file.path(
  national_output_path,
  "scenario_inputs_used.csv"
)
pig_layer_path <- get_option(
  "--pig-layer"
)
output_directory <- get_option(
  "--output",
  "data/output/flinders_island_pig_subanalysis"
)
draws <- as.integer(get_option("--draws", "10000"))
seed <- as.integer(get_option("--seed", "20261218"))
section_counts <- parse_positive_list(
  get_option("--sections", "3,4"),
  "--sections"
)
section_counts <- as.integer(section_counts)

if (is.na(draws) || draws < 1L || is.na(seed)) {
  stop("--draws and --seed must be valid integers.", call. = FALSE)
}
if (any(section_counts < 2L | section_counts > 10L)) {
  stop("--sections must contain integers between 2 and 10.", call. = FALSE)
}
if (!file.exists(parameters_path) || !file.exists(cost_draws_path) ||
    !file.exists(scenario_inputs_path)) {
  stop(
    paste(
      "Missing local parameters or national pipeline outputs:",
      "simulation_draws.csv and scenario_inputs_used.csv are required."
    ),
       call. = FALSE)
}

scenario_inputs <- read.csv(scenario_inputs_path, stringsAsFactors = FALSE)
if (!"analysis_unit" %in% names(scenario_inputs) ||
    !any(scenario_inputs$analysis_unit == "pigs")) {
  stop(
    "scenario_inputs_used.csv does not contain the national pig scenario.",
    call. = FALSE
  )
}

parameters <- read.csv(parameters_path, stringsAsFactors = FALSE)
required_parameter_columns <- c(
  "parameter", "low", "mode", "high", "units", "source", "interpretation"
)
missing <- setdiff(required_parameter_columns, names(parameters))
if (length(missing) > 0L) {
  stop(sprintf("Parameter file missing columns: %s", paste(missing, collapse = ", ")),
       call. = FALSE)
}
if (anyDuplicated(parameters$parameter)) {
  stop("Parameter names must be unique.", call. = FALSE)
}
parameter_value <- function(name) {
  row <- parameters[parameters$parameter == name, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop(sprintf("Missing parameter: %s", name), call. = FALSE)
  }
  values <- as.numeric(row[c("low", "mode", "high")])
  if (any(!is.finite(values)) || values[1] > values[2] || values[2] > values[3]) {
    stop(sprintf("Invalid low/mode/high values for %s", name), call. = FALSE)
  }
  values
}

cost_draws <- read.csv(cost_draws_path, stringsAsFactors = FALSE)
pig_cost_draws <- cost_draws[cost_draws$analysis_unit == "pigs", , drop = FALSE]
required_cost_columns <- c(
  "helicopter_hourly_aud", "helicopter_hours_per_animal",
  "vehicle_hourly_aud", "vehicle_hours_per_animal",
  "labour_hourly_aud", "labour_hours_per_animal",
  "consumables_per_animal_aud", "processing_per_animal_aud",
  "monitoring_cost_aud", "mobilisation_cost_aud",
  "functional_response_scale", "functional_response_shape"
)
missing <- setdiff(required_cost_columns, names(pig_cost_draws))
if (nrow(pig_cost_draws) == 0L || length(missing) > 0L) {
  stop("Pig cost draws are missing or incomplete.", call. = FALSE)
}

set.seed(seed)
draw_index <- sample(seq_len(nrow(pig_cost_draws)), draws, replace = TRUE)
cost <- pig_cost_draws[draw_index, , drop = FALSE]

sample_parameter <- function(name) {
  values <- parameter_value(name)
  triangular_sample(draws, values[1], values[2], values[3])
}

population <- sample_parameter("initial_population")
park_share <- sample_parameter("strzelecki_population_share")
fire_reduction <- sample_parameter("fire_reduction")
fence_length <- sample_parameter("internal_fence_length_per_barrier")
fence_capital_cost <- sample_parameter("fence_capital_cost_per_km")
fence_years <- sample_parameter("fence_maintenance_years")
fence_maintenance <- sample_parameter("fence_maintenance_cost_per_km_year")
ki_programme_cost <- sample_parameter("ki_programme_cost_aud")
ki_animals_removed <- parameter_value("ki_animals_removed")[[2]]
ki_proof_fraction <- sample_parameter("ki_proof_of_freedom_fraction")
state_programme_scale <- sample_parameter("state_programme_scale")
state_mobilisation_share <- sample_parameter("state_mobilisation_share")
northern_monitoring_fraction <- sample_parameter(
  "northern_section_monitoring_fraction"
)
park_helicopter_fraction <- sample_parameter(
  "park_helicopter_hours_fraction_after_fire"
)
target_residual <- parameter_value("target_residual_fraction")[[2]]

helicopter_cost_per_animal <- cost$helicopter_hourly_aud *
  cost$helicopter_hours_per_animal
ground_cost_per_animal <- cost$vehicle_hourly_aud *
  cost$vehicle_hours_per_animal +
  cost$labour_hourly_aud * cost$labour_hours_per_animal +
  cost$consumables_per_animal_aud +
  cost$processing_per_animal_aud

stage_residual <- seq(
  from = 1 - (1 - target_residual) / 25,
  to = target_residual,
  length.out = 25
)
functional_response_multiplier <- vapply(
  seq_len(draws),
  function(index) {
    mean(
      1 + cost$functional_response_scale[[index]] *
        (1 - stage_residual)^cost$functional_response_shape[[index]]
    )
  },
  numeric(1)
)
ki_operational_cost <- ki_animals_removed *
  (helicopter_cost_per_animal + ground_cost_per_animal) *
  functional_response_multiplier
ki_nonproof_local_allowance <- pmax(
  0,
  ki_programme_cost - ki_operational_cost
) * (1 - ki_proof_fraction)

section_results <- list()
summary_results <- list()
section_index <- 0L
summary_index <- 0L

append_summary <- function(
  scenario_type,
  section_count,
  barriers,
  target_section_population,
  park_population_after_fire,
  fire_reduction_value,
  fence_capital,
  fence_maintenance_total,
  mobilisation_cost,
  monitoring_cost,
  animals_removed,
  total_cost
) {
  summary_values <- c(
    scenario_type = scenario_type,
    section_count = section_count,
    barriers = barriers,
    summary_row(population, "initial_population"),
    summary_row(target_section_population, "target_section_population"),
    summary_row(park_population_after_fire, "park_population_after_fire"),
    summary_row(fire_reduction_value, "fire_reduction"),
    summary_row(fence_capital, "fence_capital_cost_aud"),
    summary_row(fence_maintenance_total, "fence_maintenance_cost_aud"),
    summary_row(mobilisation_cost, "local_mobilisation_cost_aud"),
    summary_row(monitoring_cost, "local_monitoring_cost_aud"),
    summary_row(mobilisation_cost + monitoring_cost, "local_fixed_cost_aud"),
    summary_row(animals_removed, "animals_removed"),
    summary_row(total_cost, "total_cost_aud"),
    summary_row(total_cost / animals_removed, "cost_per_animal_removed_aud")
  )
  as.data.frame(
    as.list(summary_values),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

for (section_count in section_counts) {
  barriers <- section_count - 1L
  nonpark_population <- population * (1 - park_share)
  park_population <- population * park_share * (1 - fire_reduction)
  section_population <- nonpark_population / barriers
  removed_nonpark <- section_population * (1 - target_residual)
  removed_park <- park_population * (1 - target_residual)
  nonpark_helicopter_cost <- helicopter_cost_per_animal * removed_nonpark *
    functional_response_multiplier
  park_helicopter_cost <- helicopter_cost_per_animal *
    park_helicopter_fraction * removed_park * functional_response_multiplier
  nonpark_ground_cost <- ground_cost_per_animal * removed_nonpark *
    functional_response_multiplier
  park_ground_cost <- ground_cost_per_animal * removed_park *
    functional_response_multiplier

  fence_capital <- barriers * fence_length * fence_capital_cost
  fence_maintenance_total <- barriers * fence_length *
    fence_maintenance * fence_years
  local_fixed_cost <- ki_nonproof_local_allowance * state_programme_scale
  local_mobilisation_cost <- local_fixed_cost * state_mobilisation_share
  local_monitoring_cost <- local_fixed_cost * (1 - state_mobilisation_share)

  total_cost <- local_fixed_cost + fence_capital + fence_maintenance_total +
    barriers * (nonpark_helicopter_cost + nonpark_ground_cost) +
    park_helicopter_cost + park_ground_cost

  for (section_order in seq_len(barriers)) {
    section_index <- section_index + 1L
    section_results[[section_index]] <- data.frame(
      draw_index = seq_len(draws),
      section_count = section_count,
      section_order = section_order,
      section_type = "nonpark",
      population_before_control = section_population,
      fire_reduction = rep(0, draws),
      animals_removed = removed_nonpark,
      helicopter_cost_aud = nonpark_helicopter_cost,
      ground_cost_aud = nonpark_ground_cost,
      stringsAsFactors = FALSE
    )
  }
  section_index <- section_index + 1L
  section_results[[section_index]] <- data.frame(
    draw_index = seq_len(draws),
    section_count = section_count,
    section_order = section_count,
    section_type = "strzelecki_national_park",
    population_before_control = park_population,
    fire_reduction = fire_reduction,
    animals_removed = removed_park,
    helicopter_cost_aud = park_helicopter_cost,
    ground_cost_aud = park_ground_cost,
    stringsAsFactors = FALSE
  )

  summary_index <- summary_index + 1L
  summary_results[[summary_index]] <- append_summary(
    "full_island",
    section_count,
    barriers,
    population,
    park_population,
    fire_reduction,
    fence_capital,
    fence_maintenance_total,
    local_mobilisation_cost,
    local_monitoring_cost,
    removed_nonpark * barriers + removed_park,
    total_cost
  )

  northern_fence_capital <- fence_length * fence_capital_cost
  northern_fence_maintenance <- fence_length *
    fence_maintenance * fence_years
  northern_mobilisation <- local_mobilisation_cost
  northern_monitoring <- local_monitoring_cost * northern_monitoring_fraction
  northern_fixed <- northern_mobilisation + northern_monitoring
  northern_total <- northern_fixed + northern_fence_capital +
    northern_fence_maintenance + nonpark_helicopter_cost +
    nonpark_ground_cost
  summary_index <- summary_index + 1L
  summary_results[[summary_index]] <- append_summary(
    "northern_section_only",
    section_count,
    1,
    section_population,
    rep(0, draws),
    rep(0, draws),
    northern_fence_capital,
    northern_fence_maintenance,
    northern_mobilisation,
    northern_monitoring,
    removed_nonpark,
    northern_total
  )
}

section_results <- do.call(rbind, section_results)
summary_results <- do.call(rbind, summary_results)

raster_audit <- data.frame(
  pig_layer_path = if (is.null(pig_layer_path)) "" else pig_layer_path,
  raster_available = !is.null(pig_layer_path) &&
    file.exists(pig_layer_path),
  interpretation = paste(
    "The national relative-intensity raster is retained as a spatial",
    "presence check only; it is not used to convert Flinders Island",
    "intensity into absolute population or cost."
  ),
  stringsAsFactors = FALSE
)
if (!is.null(pig_layer_path) && file.exists(pig_layer_path) &&
    requireNamespace("terra", quietly = TRUE)) {
  pig_layer <- terra::rast(pig_layer_path)
  flinders_point <- terra::project(
    terra::vect(
      data.frame(longitude = 148.05, latitude = -40.05),
      geom = c("longitude", "latitude"),
      crs = "EPSG:4326"
    ),
    terra::crs(pig_layer)
  )
  cell <- terra::cellFromXY(pig_layer, terra::crds(flinders_point))
  raster_audit$median_log_intensity_at_flinders <- terra::values(
    pig_layer[["Median"]]
  )[cell]
  raster_audit$lower_log_intensity_at_flinders <- terra::values(
    pig_layer[["Lower_CI"]]
  )[cell]
  raster_audit$upper_log_intensity_at_flinders <- terra::values(
    pig_layer[["Upper_CI"]]
  )[cell]
} else {
  raster_audit$median_log_intensity_at_flinders <- NA_real_
  raster_audit$lower_log_intensity_at_flinders <- NA_real_
  raster_audit$upper_log_intensity_at_flinders <- NA_real_
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
write.csv(
  summary_results,
  file.path(output_directory, "flinders_island_pig_cost_summary.csv"),
  row.names = FALSE
)
write.csv(
  summary_results[
    summary_results$scenario_type == "northern_section_only",
    ,
    drop = FALSE
  ],
  file.path(output_directory, "flinders_island_pig_northern_section_summary.csv"),
  row.names = FALSE
)
write.csv(
  section_results,
  file.path(output_directory, "flinders_island_pig_section_costs.csv"),
  row.names = FALSE
)
write.csv(
  parameters,
  file.path(output_directory, "flinders_island_pig_parameters_used.csv"),
  row.names = FALSE
)
write.csv(
  raster_audit,
  file.path(output_directory, "flinders_island_pig_raster_audit.csv"),
  row.names = FALSE
)

message(sprintf(
  "wrote Flinders Island pig sub-analysis for %d draws and %d section layouts to %s",
  draws, length(section_counts), normalizePath(output_directory)
))
