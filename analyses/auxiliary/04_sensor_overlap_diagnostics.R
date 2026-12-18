# IHerbSpec: inspect native sensor transitions and extend the SAME review CSV.
# Save under analyses/scripts/, close the review CSV in Excel/Numbers, then run:
#   source("analyses/auxiliary/04_sensor_overlap_diagnostics.R")
# Requires the same spectrolab installation used by the QC app.
# No matching, smoothing, normalization, resampling, or raw-file edits occur.
# Defaults select up to 3 scans per pnt1/pnt2/pnt3/pnt4/tvk/fab2, per review row.
# To inspect all materials/files after sourcing once:
#   run_sensor_diagnostics(materials = NULL, max_per_material = Inf)
# To load functions without running: options(iherbspec.diagnostics.autorun=FALSE)

# Read review metadata as text to preserve scan and kit identifiers.
diag_read_csv <- function(path) {
  read.csv(path, check.names = FALSE, colClasses = "character",
           stringsAsFactors = FALSE, na.strings = c("", "NA"))
}

# Normalize metadata text for exact configuration matching.
diag_clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x
}

# Supply diagnostic columns while preserving confirmed settings.
diag_add_settings <- function(review) {
  # Only add missing columns. Preserve every existing value, including blanks.
  defaults <- c(
    apply_sensor_matching = "REVIEW", splice_1_nm = "", splice_2_nm = "",
    window_1_nm = "5", window_2_nm = "1", fixed_sensor = "2",
    matching_notes = "", suggested_splice_1_nm = "", suggested_splice_2_nm = "",
    diagnostic_status = "", diagnostic_notes = ""
  )
  for (nm in names(defaults)) {
    if (!nm %in% names(review)) review[[nm]] <- rep(defaults[[nm]], nrow(review))
  }
  review
}

# Split native wavelengths into detector segments at resets.
diag_segments <- function(w) {
  # Do not globally sort bands: a decrease can identify detector overlap.
  split(seq_along(w), cumsum(c(1L, as.integer(diff(w) < 0))))
}

# Select representative scans for each requested material.
diag_pick_rows <- function(metadata, materials, max_per_material) {
  material <- sub("^TC", "", metadata$targetClass)
  use <- if (is.null(materials)) seq_len(nrow(metadata)) else which(material %in% materials)
  groups <- split(use, material[use])
  unlist(lapply(groups, function(ii) {
    if ("measurementIndex" %in% names(metadata)) {
      index <- suppressWarnings(as.numeric(metadata$measurementIndex[ii]))
      ii <- ii[order(index, metadata$fullFilename[ii], na.last = TRUE)]
    } else ii <- ii[order(metadata$fullFilename[ii])]
    if (is.infinite(max_per_material)) ii else head(ii, max_per_material)
  }), use.names = FALSE)
}

# Locate a unique native spectrum using the exported metadata filenames.
diag_find_file <- function(metadata_row, files) {
  for (field in c("fullFilename", "originalFilename")) {
    if (!field %in% names(metadata_row)) next
    nm <- metadata_row[[field]][1]
    if (is.na(nm) || !nzchar(nm)) next
    if (basename(nm) != nm) stop(field, " must contain a filename, not a path")
    hit <- which(basename(files) == nm)
    if (length(hit) > 1L) stop("Ambiguous duplicate filename: ", nm)
    if (length(hit) == 1L) return(list(path = files[hit], matched_by = field))
  }
  stop("No native file matches fullFilename or originalFilename")
}

# Read one spectrum and verify native wavelength and value dimensions.
diag_read_native <- function(path) {
  ext <- tolower(tools::file_ext(path))
  # Official spectrolab reader supports sig/sed/asd. Unsupported txt files are
  # logged rather than silently read as another format.
  if (!ext %in% c("sig", "sed", "asd")) stop("Unsupported extension: ", ext)
  obj <- spectrolab::read_spectra(
    path = path, format = ext, type = "target_reflectance",
    extract_metadata = FALSE
  )
  if (!inherits(obj, "spectra")) stop("Reader returned incompatible spectra/list")
  x <- as.matrix(obj)
  w <- as.numeric(spectrolab::bands(obj))
  if (nrow(x) != 1L || ncol(x) != length(w) || length(w) < 4L)
    stop("Expected one spectrum with at least four bands per file")
  if (any(!is.finite(w)) || any(!is.finite(x))) stop("Non-finite native wavelengths or reflectance")
  list(w = w, x = as.numeric(x[1, ]), id = basename(path))
}

# Estimate candidate joins from spectra sharing a native grid.
diag_guess_grid <- function(records) {
  # Guess using several representative spectra sharing the exact native grid.
  obj <- spectrolab::spectra(
    value = do.call(rbind, lapply(records, `[[`, "x")),
    bands = records[[1]]$w,
    names = make.unique(vapply(records, `[[`, character(1), "id"))
  )
  notices <- character()
  g <- tryCatch(withCallingHandlers(
    spectrolab::guess_splice_at(obj),
    warning = function(w) {notices <<- c(notices, conditionMessage(w)); invokeRestart("muffleWarning")},
    message = function(m) {notices <<- c(notices, conditionMessage(m)); invokeRestart("muffleMessage")}
  ), error = function(e) {notices <<- c(notices, conditionMessage(e)); numeric()})
  g <- sort(unique(as.numeric(g)))
  g <- g[is.finite(g) & g > min(records[[1]]$w) & g < max(records[[1]]$w)]
  list(values = g, note = paste(unique(notices), collapse = " / "))
}

# Read the configured numeric settings for a review row.
diag_numbers <- function(row, columns) {
  raw <- diag_clean(unlist(row[columns], use.names = FALSE))
  numbers <- suppressWarnings(as.numeric(raw))
  if (any(nzchar(raw) & !is.finite(numbers))) stop("Non-numeric confirmed splice wavelength")
  if (any(is.finite(numbers) & numbers <= 0)) stop("Confirmed splice wavelengths must be positive")
  numbers[is.finite(numbers)]
}

# Draw a native spectral panel and mark proposed and confirmed joins.
diag_plot_panel <- function(records, limits, title, guessed, confirmed) {
  values <- unlist(lapply(records, function(z) z$x[z$w >= limits[1] & z$w <= limits[2]]))
  if (!length(values)) {plot.new(); title(main = paste(title, "(outside native range)")); return(invisible(NULL))}
  ylim <- range(values, finite = TRUE)
  if (diff(ylim) == 0) ylim <- ylim + c(-1, 1) * max(0.001, abs(ylim[1]) * 0.01)
  plot(limits, ylim, type = "n", xlab = "Wavelength (nm)",
       ylab = "Reflectance (reader output)", main = title, cex.main = 0.9)
  colors <- grDevices::hcl.colors(length(records), "Dark 3")
  for (i in seq_along(records)) {
    z <- records[[i]]
    segments <- diag_segments(z$w)
    for (j in seq_along(segments)) {
      ii <- segments[[j]]
      lines(z$w[ii], z$x[ii], col = colors[i], lty = 1 + (j - 1) %% 3, lwd = 1)
    }
  }
  guessed <- guessed[guessed >= limits[1] & guessed <= limits[2]]
  confirmed <- confirmed[confirmed >= limits[1] & confirmed <= limits[2]]
  if (length(guessed)) abline(v = guessed, col = "#C76419", lty = 3, lwd = 1.5)
  if (length(confirmed)) abline(v = confirmed, col = "#17623E", lty = 2, lwd = 1.5)
}

# Save the full-spectrum and detector-window diagnostics for a native grid.
diag_plot_grid <- function(records, file, label, guessed, confirmed) {
  pdf(file, width = 11, height = 10, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  groups <- split(seq_along(records), vapply(records, `[[`, character(1), "material"))
  # Broad fallback windows are inspection ranges, NOT assigned boundaries.
  focus <- if (length(confirmed)) confirmed else if (length(guessed) <= 2L) guessed else numeric()
  zooms <- list(c(850, 1150), c(1550, 2050))
  for (j in seq_len(min(2L, length(focus)))) zooms[[j]] <- focus[j] + c(-60, 60)
  # Do not silently omit extra guesses: give each additional candidate a panel.
  if (length(guessed) > 2L) zooms <- c(zooms, lapply(guessed, function(g) g + c(-40, 40)))
  for (material in names(groups)) {
    rr <- records[groups[[material]]]
    panels <- c(list(c(400, 2400)), zooms)
    for (start in seq(1L, length(panels), by = 3L)) {
      par(mfrow = c(3, 1), mar = c(4, 4.5, 2.5, 1), oma = c(4.5, 0, 3.5, 0))
      for (j in start:min(start + 2L, length(panels))) {
        diag_plot_panel(rr, panels[[j]], if (j == 1L) paste(material, "native spectra") else
          paste(material, "transition inspection"), guessed, confirmed)
      }
      mtext(paste(label, " / ", material, " / n = ", length(rr), sep = ""), side = 3, outer = TRUE, line = 1, cex = 0.8)
      mtext("Orange dotted: algorithm suggestion   Green dashed: entered splice   Line styles: native detector blocks", side = 1, outer = TRUE, line = 0.5, cex = 0.7)
      mtext("Uncorrected reader output; no matching or resampling. Exact plotted files are recorded in selected_files.csv.", side = 1, outer = TRUE, line = 2, cex = 0.7)
    }
  }
}

# Generate native detector diagnostics and record candidate boundaries.
run_sensor_diagnostics <- function(
    review_file = "analyses/config/instrument_optic_review.csv",
    data_root = "analyses/data/shared-folders",
    output_root = "analyses/outputs/sensor_diagnostics",
    materials = c("pnt1", "pnt2", "pnt3", "pnt4", "tvk", "fab2"),
    max_per_material = 3L) {
  if (!requireNamespace("spectrolab", quietly = TRUE)) stop("Install/load the spectrolab version used by your QC app before running this script.")
  if (length(max_per_material) != 1L || is.na(max_per_material) || max_per_material < 1 ||
      (!is.infinite(max_per_material) && max_per_material != floor(max_per_material))) stop("max_per_material must be a positive integer or Inf")
  if (!file.exists(review_file)) stop("Review CSV not found. Run from the repository root: ", review_file)
  if (!dir.exists(data_root)) stop("Shared-folders directory not found: ", data_root)
  review_file <- normalizePath(review_file, winslash = "/", mustWork = TRUE)
  data_root <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  original_md5 <- unname(tools::md5sum(review_file))
  review <- diag_read_csv(review_file)
  required <- c("source_folder", "metadata_file", "instrument_standard", "optic_standard")
  if (!all(required %in% names(review)) || anyDuplicated(names(review))) stop("Review CSV has missing or duplicate column names")
  if (!nrow(review)) stop("Review CSV has no rows")
  for (nm in c("source_folder", "metadata_file")) if (any(!nzchar(diag_clean(review[[nm]])))) stop("Blank ", nm, " in review CSV")
  review <- diag_add_settings(review)
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  out <- tempfile(paste0("run_", stamp, "_"), tmpdir = output_root)
  dir.create(out, recursive = TRUE)
  logs <- grids_log <- list()
  add_log <- function(i, fullFilename = "", material = "", file = "", matched_by = "", status, note = "") {
    logs[[length(logs) + 1L]] <<- data.frame(review_row = i, source_folder = review$source_folder[i],
      metadata_file = review$metadata_file[i], fullFilename = fullFilename, material = material,
      file = file, matched_by = matched_by, status = status, note = note)
  }
  for (i in seq_len(nrow(review))) {
    row <- review[i, , drop = FALSE]
    message("[", i, "/", nrow(review), "] ", row$source_folder)
    review$diagnostic_status[i] <- "ERROR"
    review$diagnostic_notes[i] <- ""
    # Suggestions are regenerated. Confirmed fields and categories are untouched.
    review$suggested_splice_1_nm[i] <- ""
    review$suggested_splice_2_nm[i] <- ""
    tryCatch({
      folder <- normalizePath(file.path(data_root, row$source_folder), winslash = "/", mustWork = TRUE)
      if (!startsWith(folder, paste0(data_root, "/"))) stop("source_folder must be inside data_root")
      if (basename(row$metadata_file) != row$metadata_file) stop("metadata_file must be a basename")
      m <- diag_read_csv(file.path(folder, row$metadata_file))
      if (!all(c("fullFilename", "targetClass") %in% names(m))) stop("Metadata lacks fullFilename or targetClass")
      if (!nrow(m) || any(!nzchar(diag_clean(m$fullFilename))) || anyDuplicated(m$fullFilename)) stop("Empty metadata, blank filenames, or duplicate fullFilename")
      if (any(!nzchar(diag_clean(m$targetClass)))) stop("Blank targetClass")
      # Multiple review rows for one metadata file require exact configuration
      # matching, so measurements are not counted under multiple categories.
      repeated <- sum(review$source_folder == row$source_folder & review$metadata_file == row$metadata_file) > 1L
      fields <- intersect(c("herbariumCode", "instrumentModel", "opticalSetupDescription",
        "measurementAreaDiameter", "lensFieldOfView", "distanceTargetToSensor", "angleLightToSensor"), intersect(names(m), names(review)))
      if (repeated) {
        if (!length(fields)) stop("Multiple review rows cannot be disambiguated")
        keep <- rep(TRUE, nrow(m))
        for (field in fields) keep <- keep & diag_clean(m[[field]]) == diag_clean(row[[field]])
        m <- m[keep, , drop = FALSE]
        if (!nrow(m)) stop("No metadata rows match this review configuration")
      } else if (length(fields) && nrow(unique(m[fields])) > 1L) stop("Metadata contains multiple configurations; rebuild review table to separate them")
      selected <- diag_pick_rows(m, materials, max_per_material)
      if (!length(selected)) stop("None of the requested materials are present; use materials=NULL to inspect all")
      # Prefer the accepted scan export when submissions also contain source files.
      good <- file.path(folder, "good_files_full_filenames")
      scan_dir <- if (dir.exists(good)) good else folder
      files <- list.files(scan_dir, recursive = TRUE, full.names = TRUE, ignore.case = TRUE,
        pattern = "[.](sig|sed|asd|txt)$")
      records <- list()
      for (j in selected) {
        file <- matched_by <- ""
        material <- sub("^TC", "", m$targetClass[j])
        tryCatch({
          hit <- diag_find_file(m[j, , drop = FALSE], files)
          file <- hit$path; matched_by <- hit$matched_by
          z <- diag_read_native(file)
          z$material <- material
          z$fullFilename <- m$fullFilename[j]
          records[[length(records) + 1L]] <- z
          add_log(i, m$fullFilename[j], material, file, matched_by, "READ")
        }, error = function(e) add_log(i, m$fullFilename[j], material, file, matched_by, "ERROR", conditionMessage(e)))
      }
      if (!length(records)) stop("No selected files could be read; inspect selected_files.csv")
      keys <- vapply(records, function(z) paste(sprintf("%.17g", z$w), collapse = ";"), character(1))
      groups <- split(seq_along(records), match(keys, unique(keys)))
      guesses <- list()
      for (g in seq_along(groups)) {
        rr <- records[groups[[g]]]
        w <- rr[[1]]$w
        guess <- diag_guess_grid(rr)
        guesses[[g]] <- guess$values
        confirmed <- diag_numbers(row, c("splice_1_nm", "splice_2_nm"))
        filename <- sprintf("%02d_%s_grid%02d.pdf", i, gsub("[^A-Za-z0-9_-]", "_", row$source_folder), g)
        label <- paste(row$source_folder, row$instrument_standard, row$optic_standard, paste0("grid ", g), sep = " / ")
        diag_plot_grid(rr, file.path(out, filename), label, guess$values, confirmed)
        grids_log[[length(grids_log) + 1L]] <- data.frame(review_row = i,
          source_folder = row$source_folder, grid = g, n_spectra = length(rr),
          n_bands = length(w), min_nm = min(w), max_nm = max(w),
          n_wavelength_resets = sum(diff(w) < 0), n_duplicate_wavelengths = sum(duplicated(w)),
          suggested_splices_nm = paste(format(guess$values, digits = 10), collapse = ";"),
          guess_note = guess$note, pdf = filename)
      }
      same_guesses <- all(vapply(guesses, function(x) identical(round(x, 6), round(guesses[[1]], 6)), logical(1)))
      proposed <- guesses[[1]]
      if (same_guesses && length(proposed) %in% 1:2) {
        review$suggested_splice_1_nm[i] <- format(proposed[1], digits = 10)
        if (length(proposed) == 2L) review$suggested_splice_2_nm[i] <- format(proposed[2], digits = 10)
      }
      failures <- length(selected) - length(records)
      review$diagnostic_status[i] <- if (failures) "PARTIAL" else "PLOTTED"
      review$diagnostic_notes[i] <- paste(length(records), "of", length(selected), "selected files read;", length(groups),
        "native grid(s).", if (!same_guesses) "Guesses differ across grids: inspect grid_diagnostics.csv." else
        if (!length(proposed)) "No boundary guessed; inspect broad windows." else
        if (length(proposed) > 2L) "More than 2 guesses; none copied into settings. Inspect all candidates." else
        "Guessed boundaries require visual review; no correction applied.")
    }, error = function(e) {
      review$diagnostic_notes[i] <<- conditionMessage(e)
      add_log(i, status = "DATASET_ERROR", note = conditionMessage(e))
      warning(row$source_folder, ": ", conditionMessage(e), call. = FALSE)
    })
  }
  if (length(logs)) write.csv(do.call(rbind, logs), file.path(out, "selected_files.csv"), row.names = FALSE, na = "")
  if (length(grids_log)) write.csv(do.call(rbind, grids_log), file.path(out, "grid_diagnostics.csv"), row.names = FALSE, na = "")
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  writeLines(c("Diagnostic run: no spectral corrections applied.",
    paste("Selected materials:", if (is.null(materials)) "ALL" else paste(materials, collapse = ", ")),
    paste("Maximum scans per material:", max_per_material),
    paste("spectrolab version:", as.character(packageVersion("spectrolab"))),
    "Native wavelength order retained. Reader output units have not been rescaled.",
    "Guesses on monotonic grids can reflect absorption features, not detector boundaries.",
    "5/1 nm windows and fixed_sensor=2 are starting settings, not validated decisions.",
    "Review PARTIAL/ERROR rows and selected_files.csv before selecting splice settings."), file.path(out, "README.txt"))
  # Save diagnostic results even if the user edited the table during the run.
  # In that case never overwrite their newer edits.
  if (!identical(unname(tools::md5sum(review_file)), original_md5)) {
    write.csv(review, file.path(out, "review_update_not_applied.csv"), row.names = FALSE, na = "")
    stop("Review CSV changed during this run. It was NOT overwritten. Proposed diagnostic updates are in: ", out)
  }
  backup <- tempfile(paste0(basename(review_file), ".backup_", stamp, "_"), tmpdir = dirname(review_file), fileext = ".csv")
  if (!file.copy(review_file, backup, overwrite = FALSE)) stop("Could not back up review CSV")
  staged <- tempfile("review_stage_", tmpdir = dirname(review_file), fileext = ".csv")
  on.exit(unlink(staged), add = TRUE)
  write.csv(review, staged, row.names = FALSE, na = "")
  if (!file.copy(staged, review_file, overwrite = TRUE)) stop("Could not update review CSV; backup: ", backup)
  message("Updated SAME review table: ", review_file)
  message("Backup: ", backup)
  message("Diagnostics: ", normalizePath(out, winslash = "/"))
  print(review[c("source_folder", "suggested_splice_1_nm", "suggested_splice_2_nm", "diagnostic_status")], row.names = FALSE)
  invisible(list(review = review, output_dir = normalizePath(out, winslash = "/"), backup = backup))
}

if (isTRUE(getOption("iherbspec.diagnostics.autorun", TRUE))) {
  sensor_diagnostics_result <- run_sensor_diagnostics()
}
