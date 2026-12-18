# Step 1: shared folders -> original metadata + configured processing + spectra.
# Run from repository root:
#   source("analyses/auxiliary/06_preprocess_shared_folders.R")
# Reads EVERY metadata-listed scan. No normalization or model fitting.

# Load detector and shared-folder helpers without starting their workflows.
sf_load_functions <- function() {
  paths <- c("analyses/auxiliary/04_sensor_overlap_diagnostics.R", "analyses/auxiliary/05_sensor_matching_preview.R",
    "analyses/auxiliary/shared_folder_preprocessing.R")
  if (any(!file.exists(paths))) stop("Missing script/helper: ", paste(paths[!file.exists(paths)], collapse = ", "))
  old <- options(iherbspec.diagnostics.autorun = FALSE, iherbspec.preview.autorun = FALSE)
  on.exit(options(old), add = TRUE)
  env <- new.env(parent = globalenv())
  for (path in paths) sys.source(path, envir = env)
  env
}

# Join, match, and resample one reviewed collection of submissions.
preprocess_shared_folders <- function(
    review_file = "analyses/config/instrument_optic_review.csv",
    data_root = "analyses/data/shared-folders",
    output_root = "analyses/outputs/preprocessing",
    wavelength_min_nm = 400, wavelength_max_nm = 2400, spacing_nm = 5,
    target_fwhm_nm = 5, max_source_gap_nm = 8, allow_partial = FALSE) {
  if (!requireNamespace("spectrolab", quietly = TRUE)) stop("Use the spectrolab installation used by your QC app")
  if (!is.logical(allow_partial) || length(allow_partial) != 1L || is.na(allow_partial)) stop("allow_partial must be TRUE or FALSE")
  numbers <- list(wavelength_min_nm, wavelength_max_nm, spacing_nm, target_fwhm_nm, max_source_gap_nm)
  if (any(!vapply(numbers, function(x) length(x) == 1L && is.finite(x) && x > 0, logical(1)))) stop("Invalid wavelength/resampling parameters")
  intervals <- (wavelength_max_nm - wavelength_min_nm) / spacing_nm
  if (intervals <= 0 || abs(intervals - round(intervals)) > 1e-8) stop("Output endpoints must align with positive spacing")
  target <- seq(wavelength_min_nm, wavelength_max_nm, by = spacing_nm)
  f <- sf_load_functions()
  # Resolve input paths and validate the reviewed configuration table.
  review_file <- normalizePath(review_file, winslash = "/", mustWork = TRUE)
  data_root <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  review_hash <- unname(tools::md5sum(review_file))
  review <- f$diag_read_csv(review_file)
  required <- c("source_folder", "metadata_file", "instrument_standard", "optic_standard", "apply_sensor_matching",
    "splice_1_nm", "splice_2_nm", "window_1_nm", "window_2_nm", "fixed_sensor")
  if (!nrow(review) || anyDuplicated(names(review)) || !all(required %in% names(review))) stop("Invalid or incomplete review-table columns")
  for (n in c("source_folder", "metadata_file", "instrument_standard", "optic_standard"))
    if (any(!nzchar(f$diag_clean(review[[n]])))) stop("Review table has blank ", n)
  if (anyDuplicated(review[c("source_folder", "metadata_file", "instrument_standard", "optic_standard")]))
    warning("Review table has repeated folder/configuration keys. Duplicate scan assignment will block final export.", call. = FALSE)
  matcher <- f$preview_load_matcher()
  if (!identical(attr(matcher, "iherbspec_patch"), "apply_all_calculated_detector_factors")) stop("The corrected local matching helper is required")
  # Start a run directory and record settings and reader provenance.
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  out <- tempfile(paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = output_root)
  dir.create(out, recursive = TRUE)
  for (folder in c("provenance", "tables")) dir.create(file.path(out, folder))
  writeLines("RUNNING", file.path(out, "RUN_STATUS.txt"))
  if (!file.copy(review_file, file.path(out, "provenance/instrument_optic_review_snapshot.csv"))) stop("Could not copy review settings")
  dput(matcher, file = file.path(out, "provenance/matching_method_local.R"))
  original <- utils::getS3method("match_sensors", "spectra", envir = asNamespace("spectrolab"))
  dput(original, file = file.path(out, "provenance/matching_method_original.R"))
  config <- list(review_file = review_file, data_root = data_root, wavelength_min_nm = wavelength_min_nm,
    wavelength_max_nm = wavelength_max_nm, spacing_nm = spacing_nm, target_fwhm_nm = target_fwhm_nm,
    max_source_gap_nm = max_source_gap_nm, allow_partial = allow_partial,
    resampling_method = "discrete Gaussian target-band integration; no native-resolution equalization",
    reflectance_scale = "spectrolab reader output; no additional unit conversion or normalization")
  dput(config, file = file.path(out, "provenance/preprocessing_config.R"))
  writeLines(capture.output(sessionInfo()), file.path(out, "provenance/sessionInfo.txt"))
  log <- support <- metadata_parts <- spectral_parts <- list()
  original_column_order <- character()
  input_paths <- review_file; input_hashes <- review_hash
  seen_keys <- seen_paths <- resolved_paths <- all_paths <- character()
  append_log <- function(i, filename = "", status = "PENDING", path = "", note = "", matched_by = "") {
    k <- length(log) + 1L
    log[[k]] <<- data.frame(review_row = i, source_folder = review$source_folder[i], metadata_file = review$metadata_file[i],
      fullFilename = filename, source_path = path, matched_by = matched_by, status = status, note = note,
      n_native_bands = NA_integer_, native_min_nm = NA_real_, native_max_nm = NA_real_,
      matching_applied = NA, overlap_selection_applied = NA, output_min = NA_real_, output_max = NA_real_)
    k
  }
  # Read metadata-linked native spectra, match detectors and resample by grid.
  for (i in seq_len(nrow(review))) {
    row <- review[i, , drop = FALSE]
    message("[", i, "/", nrow(review), "] ", row$source_folder)
    tryCatch({
      settings <- f$preview_settings(row)
      if (settings$flag == "REVIEW") stop("Unresolved apply_sensor_matching=REVIEW; choose TRUE or FALSE")
      folder <- normalizePath(file.path(data_root, row$source_folder), winslash = "/", mustWork = TRUE)
      if (!startsWith(folder, paste0(data_root, "/")) || basename(row$metadata_file) != row$metadata_file) stop("Invalid source folder or metadata path")
      metadata_path <- file.path(folder, row$metadata_file)
      input_paths <- c(input_paths, metadata_path); input_hashes <- c(input_hashes, unname(tools::md5sum(metadata_path)))
      m <- f$diag_read_csv(metadata_path)
      if (anyDuplicated(names(m)) || !all(c("fullFilename", "targetClass", "kitNumber") %in% names(m)) || !nrow(m)) stop("Invalid metadata columns or empty metadata")
      for (n in c("fullFilename", "targetClass", "kitNumber")) if (any(!nzchar(f$diag_clean(m[[n]])))) stop("Blank metadata field: ", n)
      if (anyDuplicated(m$fullFilename)) stop("Duplicate fullFilename in folder metadata")
      original_columns <- names(m)
      original_column_order <- union(original_column_order, original_columns)
      reserved <- c("sample_key", "dataset_id", "source_spectrum_path", "matched_filename_field", "sensor_matching_applied",
        "sensor_matching_implementation", "overlap_selection_applied", "processing_min_nm", "processing_max_nm",
        "processing_spacing_nm", "processing_gaussian_fwhm_nm", "processing_resampling_method")
      if (any(reserved %in% names(m))) stop("Metadata has reserved processing columns: ", paste(intersect(reserved, names(m)), collapse = ", "))
      # Do not silently prefer a pre-existing metadata category over review edits.
      if (any(c("instrument_standard", "optic_standard", "apply_sensor_matching") %in% names(m))) stop("Put standardized categories and matching settings in the review table, not duplicate columns in source metadata")
      m <- f$sf_subset_metadata(m, row, review, f$diag_clean)
      # Prefer the accepted scan export when submissions also contain source files.
      good <- file.path(folder, "good_files_full_filenames")
      scan_dir <- if (dir.exists(good)) good else folder
      files <- list.files(scan_dir, recursive = TRUE, full.names = TRUE, ignore.case = TRUE, pattern = "[.](sig|sed|asd|txt)$")
      files <- normalizePath(files, winslash = "/", mustWork = TRUE)
      all_paths <- union(all_paths, files)
      records <- list()
      for (j in seq_len(nrow(m))) {
        li <- append_log(i, m$fullFilename[j])
        tryCatch({
          key <- paste(row$source_folder, m$fullFilename[j], sep = "::")
          if (key %in% seen_keys) stop("Measurement assigned by more than one review row")
          seen_keys <- c(seen_keys, key)
          hit <- f$diag_find_file(m[j, , drop = FALSE], files)
          path <- hit$path
          resolved_paths <- union(resolved_paths, path)
          if (path %in% seen_paths) stop("Native file matched to more than one metadata row")
          seen_paths <- c(seen_paths, path)
          log[[li]]$source_path <- path; log[[li]]$matched_by <- hit$matched_by
          input_paths <- c(input_paths, path); input_hashes <- c(input_hashes, unname(tools::md5sum(path)))
          notices <- character()
          z <- withCallingHandlers(f$diag_read_native(path),
            message = function(e) {notices <<- c(notices, conditionMessage(e)); invokeRestart("muffleMessage")},
            warning = function(e) {notices <<- c(notices, conditionMessage(e)); invokeRestart("muffleWarning")})
          z$material <- m$targetClass[j]; z$metadata_index <- j; z$log_index <- li
          z$path <- path; z$key <- key; z$matched_by <- hit$matched_by
          records[[length(records) + 1L]] <- z
          log[[li]]$note <- paste(unique(notices), collapse = " / ")
          log[[li]]$n_native_bands <- length(z$w); log[[li]]$native_min_nm <- min(z$w); log[[li]]$native_max_nm <- max(z$w)
        }, error = function(e) {
          log[[li]]$status <<- "READ_ERROR"
          log[[li]]$note <<- conditionMessage(e)
        })
      }
      message("  Read ", length(records), " / ", nrow(m), " metadata-listed spectra")
      if (!length(records)) stop("No readable spectra")
      keys <- vapply(records, function(z) paste(sprintf("%.17g", z$w), collapse = ";"), character(1))
      groups <- split(seq_along(records), match(keys, unique(keys)))
      for (g in seq_along(groups)) {
        rr <- records[groups[[g]]]
        tryCatch({
          notices <- character()
          w <- rr[[1]]$w
          overlap_selection <- any(diff(w) < 0)
          if (settings$flag == "TRUE") {
            pair <- withCallingHandlers(f$preview_match_grid(rr, settings),
              warning = function(e) {notices <<- c(notices, conditionMessage(e)); invokeRestart("muffleWarning")})
            x <- pair$after; w <- pair$w
            for (k in seq_along(settings$splice)) {
              picks <- f$preview_window_bands(w, settings$splice[k], settings$windows[k], allow_nearest = TRUE)
              support[[length(support) + 1L]] <- data.frame(review_row = i, source_folder = row$source_folder, grid = g,
                splice_nm = settings$splice[k], window_nm = settings$windows[k], n_left = length(picks$left), n_right = length(picks$right),
                left_min_nm = min(w[picks$left]), left_max_nm = max(w[picks$left]),
                right_min_nm = min(w[picks$right]), right_max_nm = max(w[picks$right]), used_nearest_band = picks$used_nearest)
            }
          } else {
            x <- do.call(rbind, lapply(rr, `[[`, "x"))
            if (overlap_selection) {
              ii <- f$preview_splice_indices(w, f$sf_unmatched_splices(row))
              x <- x[, ii, drop = FALSE]; w <- w[ii]
              notices <- c(notices, "Overlapping channels selected with confirmed splice values; reflectance not scaled (matching=FALSE)")
            }
          }
          resampled <- f$sf_resample(x, w, target, target_fwhm_nm, max_source_gap_nm)
          mi <- vapply(rr, `[[`, integer(1), "metadata_index")
          n <- length(rr)
          provenance <- list(
            sample_key = vapply(rr, `[[`, character(1), "key"), dataset_id = rep(row$source_folder, n),
            source_spectrum_path = vapply(rr, `[[`, character(1), "path"),
            matched_filename_field = vapply(rr, `[[`, character(1), "matched_by"),
            sensor_matching_applied = rep(settings$flag == "TRUE", n),
            sensor_matching_implementation = rep(if (settings$flag == "TRUE") "spectrolab_local_apply_all_factors" else "none", n),
            overlap_selection_applied = rep(overlap_selection, n), processing_min_nm = rep(wavelength_min_nm, n),
            processing_max_nm = rep(wavelength_max_nm, n), processing_spacing_nm = rep(spacing_nm, n),
            processing_gaussian_fwhm_nm = rep(target_fwhm_nm, n),
            processing_resampling_method = rep("discrete_gaussian_target_band", n))
          metadata <- f$sf_attach_metadata(m[mi, , drop = FALSE], row, original_columns, provenance)
          if (any(as.character(target) %in% names(metadata))) stop("Metadata column collides with an output wavelength name")
          metadata_parts[[length(metadata_parts) + 1L]] <- metadata
          spectral_parts[[length(spectral_parts) + 1L]] <- resampled
          for (k in seq_along(rr)) {
            li <- rr[[k]]$log_index
            outside <- any(resampled[k, ] < 0 | resampled[k, ] > 1)
            log[[li]]$status <- if (outside || length(notices)) "PROCESSED_WITH_NOTES" else "PROCESSED"
            log[[li]]$note <- paste(c(log[[li]]$note, unique(notices), if (outside) "Output reflectance outside [0,1] retained; verify source and reader scale"), collapse = " / ")
            log[[li]]$matching_applied <- settings$flag == "TRUE"
            log[[li]]$overlap_selection_applied <- overlap_selection
            log[[li]]$output_min <- min(resampled[k, ]); log[[li]]$output_max <- max(resampled[k, ])
          }
        }, error = function(e) {
          for (z in rr) {
            log[[z$log_index]]$status <<- "PROCESSING_ERROR"
            log[[z$log_index]]$note <<- paste(log[[z$log_index]]$note, conditionMessage(e), sep = " / ")
          }
        })
      }
    }, error = function(e) append_log(i, status = "DATASET_ERROR", note = conditionMessage(e)))
  }
  # Write data, code and file-level QC logs before any final export.
  log <- do.call(rbind, log)
  write.csv(log, file.path(out, "preprocessing_log.csv"), row.names = FALSE, na = "")
  if (length(support)) write.csv(do.call(rbind, support), file.path(out, "tables/sensor_window_support.csv"), row.names = FALSE)
  extras <- setdiff(all_paths, resolved_paths)
  write.csv(data.frame(source_path = extras, reason = rep("Not matched to included folder metadata; not processed", length(extras))),
    file.path(out, "tables/unlisted_spectral_files.csv"), row.names = FALSE)
  checksums <- data.frame(path = input_paths, md5_at_read = input_hashes, md5_at_finish = unname(tools::md5sum(input_paths)))
  checksums$unchanged <- !is.na(checksums$md5_at_read) & !is.na(checksums$md5_at_finish) & checksums$md5_at_read == checksums$md5_at_finish
  write.csv(unique(checksums), file.path(out, "provenance/input_checksums.csv"), row.names = FALSE)
  code <- c("analyses/auxiliary/06_preprocess_shared_folders.R", "analyses/auxiliary/05_sensor_matching_preview.R", "analyses/auxiliary/04_sensor_overlap_diagnostics.R",
    "analyses/auxiliary/shared_folder_preprocessing.R", "analyses/auxiliary/match_sensors_both.R")
  write.csv(data.frame(path = code, md5 = unname(tools::md5sum(code))), file.path(out, "provenance/code_checksums.csv"), row.names = FALSE)
  counts <- as.data.frame(table(log$source_folder, log$status), stringsAsFactors = FALSE)
  names(counts) <- c("source_folder", "status", "n_entries")
  write.csv(counts[counts$n_entries > 0, ], file.path(out, "tables/processing_counts.csv"), row.names = FALSE)
  errors <- any(!grepl("^PROCESSED", log$status)) || any(!checksums$unchanged)
  if (!length(metadata_parts) || (errors && !allow_partial)) {
    writeLines("BLOCKED_NO_MASTER_EXPORT", file.path(out, "RUN_STATUS.txt"))
    writeLines(c("Master export withheld: resolve errors in preprocessing_log.csv and input_checksums.csv.",
      "Each input must match metadata and a resolved review configuration. No raw files were changed."), file.path(out, "README.txt"))
    stop("No final master file exported. Inspect logs in: ", normalizePath(out, winslash = "/"), call. = FALSE)
  }
  # Align all spectrum rows with their metadata and publish the master table.
  metadata <- f$sf_bind_metadata(metadata_parts)
  metadata <- metadata[, c(intersect(original_column_order, names(metadata)), setdiff(names(metadata), original_column_order)), drop = FALSE]
  spectra <- do.call(rbind, spectral_parts)
  if (nrow(metadata) != nrow(spectra) || anyDuplicated(metadata$sample_key)) stop("Internal metadata/spectrum alignment or duplicate sample-key error")
  # Deterministic output order, applied to BOTH metadata and spectra.
  ii <- order(metadata$source_folder, metadata$fullFilename)
  metadata <- metadata[ii, , drop = FALSE]; spectra <- spectra[ii, , drop = FALSE]
  master <- data.frame(metadata, spectra, check.names = FALSE)
  suffix <- paste0(wavelength_min_nm, "-", wavelength_max_nm, "_", spacing_nm, "nm")
  stem <- paste0("master_spectra_", if (errors) "PARTIAL_" else "", suffix)
  write.csv(master, file.path(out, paste0(stem, ".csv")), row.names = FALSE, na = "")
  saveRDS(list(metadata = metadata, reflectance = spectra, wavelengths = target, config = config), file.path(out, paste0(stem, ".rds")))
  writeLines(c(paste("Export:", paste0(stem, ".csv")), paste("Measurements:", nrow(master)), paste("Spectral bands:", length(target)),
    paste("Metadata columns:", ncol(metadata)), "Original folder metadata first, review and processing metadata next, reflectance last.",
    "Gaussian resampling retained native endpoint support. No vector normalization or model fitting.",
    "Reflectance remains on the spectrolab reader's scale; out-of-range values are retained and flagged.",
    "Inspect PROCESSED_WITH_NOTES entries, sensor_window_support.csv, and unlisted_spectral_files.csv.",
    if (errors) "PARTIAL export explicitly requested: not every input succeeded." else "All review rows and metadata-listed scans completed processing."), file.path(out, "README.txt"))
  final_status <- if (errors) "PARTIAL_EXPLICITLY_REQUESTED" else if (any(log$status == "PROCESSED_WITH_NOTES") || length(extras)) "COMPLETE_WITH_NOTES" else "COMPLETE"
  writeLines(final_status, file.path(out, "RUN_STATUS.txt"))
  message("Master CSV: ", normalizePath(file.path(out, paste0(stem, ".csv")), winslash = "/"))
  message(nrow(master), " measurements; ", length(target), " reflectance bands; ", ncol(metadata), " metadata columns")
  invisible(list(output_dir = normalizePath(out, winslash = "/"), master_csv = file.path(out, paste0(stem, ".csv")), status = final_status))
}

# Run preprocessing when invoked directly or with autorun enabled.
if (isTRUE(getOption("iherbspec.preprocess.autorun", TRUE))) {
  shared_preprocessing_result <- preprocess_shared_folders()
}
