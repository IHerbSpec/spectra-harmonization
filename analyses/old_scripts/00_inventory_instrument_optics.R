# Initial inventory only. An existing edited review table is never overwritten.
# Run from repository root: source("analyses/old_scripts/00_inventory_instrument_optics.R")
local({
  root <- "analyses/data/shared-folders"
  out <- "analyses/config/instrument_optic_review.csv"
  if (file.exists(out)) stop("Review CSV already exists. Keep your edits and skip inventory creation: ", out)
  files <- list.files(root, pattern = "^metadata-.*[.]csv$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(files)) stop("No metadata CSVs found in ", root)
  fields <- c("herbariumCode", "instrumentModel", "opticalSetupDescription", "measurementAreaDiameter",
    "lensFieldOfView", "distanceTargetToSensor", "angleLightToSensor")
  inventory <- do.call(rbind, lapply(files, function(f) {
    m <- read.csv(f, check.names = FALSE, colClasses = "character", stringsAsFactors = FALSE, na.strings = c("", "NA"))
    if (!all(fields %in% names(m)) || !nrow(m)) stop("Missing metadata fields or no rows: ", f)
    d <- m[fields]
    d[] <- lapply(d, function(x) {x[is.na(x)] <- ""; x})
    d$source_folder <- substring(dirname(f), nchar(root) + 2L)
    d$metadata_file <- basename(f)
    aggregate(list(n_measurements = rep(1L, nrow(d))), by = d, FUN = sum)
  }))
  inventory <- inventory[order(inventory$instrumentModel, inventory$source_folder),
    c("source_folder", "metadata_file", fields, "n_measurements")]
  inventory$instrument_standard <- ""
  inventory$optic_standard <- ""
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  write.csv(inventory, out, row.names = FALSE, na = "")
  message("Created review CSV: ", out)
  print(inventory, row.names = FALSE)
})
