# Start at the repository root after reviewing exclusions and detector-join settings.
if (!file.exists("analyses/auxiliary/workflow.R")) stop("Run from the repository root.")
steps <- c("01_review_datasets.R", "02_preview_sensor_joins.R", "03_preprocess.R",
           "04_material_and_machine_repeatability.R", "05_internal_consistency.R",
           "06_plot_median_spectra.R", "07_between_machine_consistency.R", "08_optic_agreement.R", "09_primary_instrument_agreement.R")
if ("--transfer" %in% commandArgs(trailingOnly = TRUE)) steps <- c(steps, "10_compare_transformations.R")

# Run each script in its own environment so functions and settings cannot leak between steps.
for (step in steps) {
  message("Running ", step)
  sys.source(file.path("analyses/scripts", step), envir = new.env(parent = globalenv()))
}
