# Validate the retained metadata and require a confirmed detector decision.
source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/preprocessing.R")
review <- workflow_review()
settings <- workflow_csv(review)
pending <- with(settings, !nzchar(instrument_standard) | !nzchar(optic_standard) |
                  !nzchar(configurationId) | !toupper(apply_sensor_matching) %in% c("TRUE", "FALSE"))
if (any(pending)) stop("Complete ", review_path, " for: ",
                       paste(unique(settings$source_folder[pending]), collapse = ", "))

# Reuse the reviewed sensor-matching and Gaussian-resampling implementation.
preprocess <- workflow_load_detector("06_preprocess_shared_folders.R")
result <- preprocess$preprocess_shared_folders(review_file = review, output_root = file.path(qc_root, "preprocessing"))
data <- workflow_csv(result$master_csv)
bands <- as.character(workflow_bands)
reflectance <- as.matrix(as.data.frame(lapply(data[bands], as.numeric)))
vn <- vector_normalize(reflectance)
data$vector_norm <- vn$norms
data$vector_normalized <- FALSE
normalized <- data
normalized[bands] <- as.data.frame(vn$spectra)
normalized$vector_normalized <- TRUE

# Stage both tables before publishing. Keep a copy in the run directory for provenance.
dir.create(processed_root, recursive = TRUE, showWarnings = FALSE)
paths <- c(workflow_master(), workflow_master("vn"))
stage <- file.path(result$output_dir, basename(paths))
write.csv(data, stage[1], row.names = FALSE, na = "")
write.csv(normalized, stage[2], row.names = FALSE, na = "")
publish <- function(stage, paths) {
  temporary <- vapply(paths, function(path) tempfile(".processed-", tmpdir = dirname(path)), "")
  backup <- paste0(temporary, ".backup")
  on.exit(unlink(c(temporary, backup)))
  existed <- file.exists(paths)
  if (!all(file.copy(stage, temporary)) ||
      (any(existed) && !all(file.copy(paths[existed], backup[existed])))) {
    stop("Could not stage the processed CSVs")
  }
  for (i in seq_along(paths)) {
    if (file.rename(temporary[i], paths[i])) next
    previous <- seq_len(i - 1L)
    restore <- previous[existed[previous]]
    if (length(restore)) file.copy(backup[restore], paths[restore], overwrite = TRUE)
    unlink(paths[previous[!existed[previous]]])
    stop("Could not publish ", paths[i])
  }
}
publish(stage, paths)
message("Analysis tables: ", paste(paths, collapse = ", "))

# Plot the mean spectra after both processed CSVs are published.
source("analyses/auxiliary/agreement_workflow.R")
source("analyses/auxiliary/plot_preprocessed_mean_spectra.R")
plot_preprocessed_mean_spectra()
