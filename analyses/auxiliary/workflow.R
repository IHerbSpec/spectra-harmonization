# Define repository-relative locations shared by the workflow entry points.
shared_root <- "analyses/data/shared-folders"
processed_root <- "analyses/data/processed-datasets"
qc_root <- "analyses/outputs/qc"
agreement_root <- "analyses/outputs/agreement"
review_path <- "analyses/config/instrument_optic_review.csv"
exclusions_path <- "analyses/config/list_excluded_datasets.txt"
workflow_bands <- seq(400, 2400, by = 5)
workflow_master <- function(scale = "reflectance") {
  file.path(processed_root, paste0("master_spectra_400-2400_5nm",
                                  if (scale == "vn") "_vn", ".csv"))
}

# Read tables without coercing identifiers or dropping leading zeroes.
workflow_csv <- function(path) {
  read.csv(path, colClasses = "character", check.names = FALSE, na.strings = NULL)
}

# Read the hand-edited exclusion list and locate top-level submissions.
workflow_exclusions <- function() {
  entries <- trimws(sub("#.*$", "", readLines(exclusions_path, warn = FALSE)))
  unique(tolower(entries[nzchar(entries)]))
}

workflow_folders <- function() {
  folders <- list.dirs(shared_root, full.names = TRUE, recursive = FALSE)
  if (!length(folders)) stop("Add the unzipped submissions under ", shared_root, ".")
  setNames(folders, basename(folders))
}

# Prefer a QC export directory and recurse within the chosen input tree.
workflow_files <- function(folder, pattern = "[.](sed|sig|asd|txt)$") {
  good <- file.path(folder, "good_files_full_filenames")
  input <- if (dir.exists(good)) good else folder
  list.files(input, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
}

# Resolve the retained submissions against confirmed settings and seed new rows.
workflow_review <- function() {
  folders <- workflow_folders()
  folders <- folders[!tolower(names(folders)) %in% workflow_exclusions()]
  if (!length(folders)) stop("The exclusion list leaves no retained submissions.")
  saved <- workflow_csv(review_path)
  result <- list()
  for (name in names(folders)) {
    folder <- folders[[name]]
    row <- saved[tolower(saved$source_folder) == tolower(name), , drop = FALSE]
    available <- list.files(folder, "^metadata-.*[.]csv$", ignore.case = TRUE)
    if (!length(available)) stop("No metadata-*.csv found in ", folder)
    if (nrow(row) && all(row$metadata_file %in% available)) {
      row$source_folder <- name
    } else {
      if (length(available) != 1L) stop("Select a metadata_file for ", name, " in ", review_path)
      if (nrow(row) > 1L) stop("Update metadata_file for all configurations in ", name)
      metadata <- workflow_csv(file.path(folder, available))
      fields <- intersect(c("herbariumCode", "instrumentModel", "opticalSetupDescription",
                            "measurementAreaDiameter", "lensFieldOfView", "distanceTargetToSensor",
                            "angleLightToSensor"), names(metadata))
      profiles <- unique(metadata[fields])
      if (!nrow(metadata) || !length(fields)) stop("Incomplete configuration metadata in ", name)
      if (!nrow(row)) {
        row <- saved[rep(NA_integer_, nrow(profiles)), , drop = FALSE]
        row[] <- lapply(row, function(x) rep("", length(x)))
        row$configurationId <- if (nrow(row) == 1L) name else paste0(name, "-", seq_len(nrow(row)))
        row$apply_sensor_matching <- "REVIEW"
      } else if (nrow(profiles) > 1L) {
        stop("Add one review row per configuration for ", name)
      }
      row$source_folder <- name
      row$metadata_file <- available
      row[fields] <- profiles
    }
    result[[name]] <- row
  }

  # Keep the user's settings for submissions absent from the current run.
  active <- do.call(rbind, result)
  inactive <- saved[!tolower(saved$source_folder) %in% tolower(active$source_folder), , drop = FALSE]
  updated <- rbind(active, inactive)
  if (!identical(unname(as.matrix(updated)), unname(as.matrix(saved)))) {
    write.csv(updated, review_path, row.names = FALSE, na = "")
  }
  dir.create(qc_root, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(qc_root, "retained_instrument_optic_review.csv")
  write.csv(active, path, row.names = FALSE, na = "")
  path
}

# Load reviewed detector helpers without triggering their original standalone runs.
workflow_load_detector <- function(file) {
  old <- options(iherbspec.diagnostics.autorun = FALSE, iherbspec.preview.autorun = FALSE,
                 iherbspec.preprocess.autorun = FALSE)
  on.exit(options(old))
  env <- new.env(parent = globalenv())
  sys.source(file.path("analyses/auxiliary", file), envir = env)
  env
}


# Keep the report titles synchronized with the questions in the README.
agreement_question <- function(step) {
  questions <- c(
  "04" = "Material and machine repeatability",
  "06" = "How do median spectra differ among machines?",
  "05" = "Do some instrument models have greater within-machine variability?",
  "07" = "How much do machines of the same model differ?",
  "08" = "Which instrument–optic setups agree closely enough to pool?",
  "09" = "Do additional transformations improve agreement on held-out materials?"
  )
  unname(questions[[sprintf("%02d", step)]])
}

# Order materials by the median Step 05 reflectance RMS SD across setups.
agreement_material_order <- function(materials) {
  materials <- sort(unique(as.character(materials)))
  files <- file.path(agreement_root, c("04_material_and_machine_repeatability.csv",
                                       "04_material_and_machine_repeatability.csv"))
  files <- files[file.exists(files)]
  if (!length(files)) stop("Run Step 04 to create the reflectance repeatability ranking.")
  path <- files[which.max(file.info(files)$mtime)]
  d <- read.csv(path, stringsAsFactors = FALSE)
  raw <- d[d$scale == "reflectance" & is.finite(d$rms_sd), , drop = FALSE]
  ranks <- tapply(raw$rms_sd, tolower(raw$material), median)
  score <- unname(ranks[tolower(materials)])
  materials[order(score, materials, na.last = TRUE)]
}
