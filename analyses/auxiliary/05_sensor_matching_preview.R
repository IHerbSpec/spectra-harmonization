# Before/after sensor matching, using the SAME instrument_optic_review.csv.
# From the repository root:
#   source("analyses/auxiliary/05_sensor_matching_preview.R")
# Requires 04_sensor_overlap_diagnostics.R and the QC app's spectrolab install.
# Reads the review CSV without changing it. Raw files are never modified.

# Load the local detector-matching implementation.
preview_load_matcher <- function() {
  path <- "analyses/auxiliary/match_sensors_both.R"
  if (!file.exists(path)) stop("Missing local matching helper: ", path)
  env <- new.env(parent = baseenv())
  sys.source(path, envir = env)
  env$make_match_sensors_both()
}

# Load native-reader functions with diagnostic autorun disabled.
preview_load_helpers <- function() {
  path <- "analyses/auxiliary/04_sensor_overlap_diagnostics.R"
  if (!file.exists(path)) stop("Missing ", path, "; install the diagnostic script first")
  old <- options(iherbspec.diagnostics.autorun = FALSE)
  on.exit(options(old), add = TRUE)
  env <- new.env(parent = globalenv())
  sys.source(path, envir = env)
  env
}

# Interpret the review table matching decision.
preview_flag <- function(value) {
  if (length(value) != 1L) stop("Expected one apply_sensor_matching value")
  if (is.na(value) || !nzchar(trimws(value))) return("REVIEW")
  value <- toupper(trimws(value))
  if (!value %in% c("TRUE", "FALSE", "REVIEW")) stop("apply_sensor_matching must be TRUE, FALSE, or REVIEW")
  value
}

# Validate splice wavelengths, window widths, and the fixed detector.
preview_settings <- function(row) {
  flag <- preview_flag(row$apply_sensor_matching)
  if (flag != "TRUE") return(list(flag = flag, splice = numeric(), windows = numeric(), fixed = NA_integer_))
  num <- function(field, required = TRUE) {
    raw <- row[[field]]
    if (is.null(raw) || length(raw) != 1L || is.na(raw) || !nzchar(trimws(raw))) {
      if (required) stop("Missing ", field)
      return(NA_real_)
    }
    value <- suppressWarnings(as.numeric(raw))
    if (!is.finite(value) || value <= 0) stop("Invalid positive number in ", field)
    value
  }
  s <- c(num("splice_1_nm"), num("splice_2_nm", FALSE))
  s <- s[!is.na(s)]
  if (any(diff(s) <= 0)) stop("Splice wavelengths must increase")
  windows <- num("window_1_nm")
  if (length(s) == 2L) windows <- c(windows, num("window_2_nm"))
  fixed <- num("fixed_sensor")
  if (fixed != floor(fixed) || fixed > length(s) + 1L) stop("Invalid fixed_sensor")
  if (length(s) == 2L && fixed != 2L) stop("Three-detector matching requires fixed_sensor=2")
  list(flag = flag, splice = s, windows = windows, fixed = as.integer(fixed))
}

# Select native bands on either side of the confirmed detector joins.
preview_splice_indices <- function(w, splice) {
  # Baseline removes overlapping channels at the selected switch points, but
  # applies NO reflectance scaling. This separates splicing from matching.
  if (!length(splice) || any(!is.finite(splice)) || any(diff(splice) <= 0)) stop("Invalid splice vector")
  if (any(splice <= min(w) | splice >= max(w))) stop("Splice outside native coverage")
  blocks <- split(seq_along(w), cumsum(c(1L, as.integer(diff(w) < 0))))
  if (length(blocks) == 1L) {
    if (any(diff(w) <= 0)) stop("Duplicate wavelengths without identifiable detector blocks")
    return(seq_along(w))
  }
  if (length(blocks) != length(splice) + 1L) stop("Splice count does not match native detector blocks")
  for (j in seq_along(splice)) {
    right <- blocks[[j + 1L]]
    right <- right[w[right] >= splice[j]]
    if (!length(right)) stop("No right-detector channels at selected splice")
    left <- blocks[[j]]
    left <- left[w[left] < min(w[right])]
    if (!length(left)) stop("No left-detector channels before selected splice")
    blocks[[j]] <- left
    blocks[[j + 1L]] <- right
  }
  ii <- unlist(blocks, use.names = FALSE)
  if (any(diff(w[ii]) <= 0)) stop("Splicing did not produce a unique increasing grid")
  ii
}

# Locate native bands for estimating a detector adjustment.
preview_window_bands <- function(w, splice, half_width, allow_nearest = FALSE, warn = FALSE) {
  left <- which(w < splice & w >= splice - half_width)
  right <- which(w >= splice & w <= splice + half_width)
  used_nearest <- !length(left) || !length(right)
  if (used_nearest && !allow_nearest) stop("Matching window has no native bands on one side of splice; adjust window width")
  if (!length(left)) {
    candidates <- which(w < splice)
    if (!length(candidates)) stop("No left-detector band before splice")
    left <- tail(candidates, 1L)
  }
  if (!length(right)) {
    candidates <- which(w >= splice)
    if (!length(candidates)) stop("No right-detector band at/after splice")
    right <- head(candidates, 1L)
  }
  if (used_nearest && warn) warning(sprintf(
    "NEAREST_BAND: splice %.6f nm, window %.6f nm; native left %.6f to %.6f, right %.6f to %.6f nm. Using spectrolab's nearest-band fallback; inspect support.",
    splice, half_width, min(w[left]), max(w[left]), min(w[right]), max(w[right])), call. = FALSE)
  list(left = left, right = right, used_nearest = used_nearest)
}

# Calculate local jumps before and after detector matching.
preview_local_jump <- function(w, x, splice, half_width, allow_nearest = FALSE) {
  picks <- preview_window_bands(w, splice, half_width, allow_nearest = allow_nearest)
  left <- picks$left; right <- picks$right
  rowMeans(x[, right, drop = FALSE]) - rowMeans(x[, left, drop = FALSE])
}

# Apply the reviewed detector decision on one native wavelength grid.
preview_match_grid <- function(records, settings) {
  w <- records[[1]]$w
  raw <- do.call(rbind, lapply(records, `[[`, "x"))
  if (settings$flag == "FALSE") return(list(w = w, baseline = raw, after = raw, raw = raw, raw_w = w))
  ii <- preview_splice_indices(w, settings$splice)
  baseline <- raw[, ii, drop = FALSE]
  wb <- w[ii]
  # Match spectrolab's native-band fallback; the original strict preflight
  # incorrectly rejected otherwise supported SVC grids with narrow windows.
  for (j in seq_along(settings$splice)) preview_window_bands(wb, settings$splice[j], settings$windows[j], allow_nearest = TRUE, warn = TRUE)
  ids <- make.unique(vapply(records, `[[`, character(1), "id"))
  obj <- spectrolab::spectra(value = raw, bands = w, names = ids)
  # Local copy of the installed method, with only the factor-application branch
  # corrected so overlap data receive BOTH calculated detector adjustments.
  match_both <- preview_load_matcher()
  matched <- match_both(
    x = obj, splice_at = settings$splice, fixed_sensor = settings$fixed,
    interpolate_wvl = settings$windows
  )
  after <- as.matrix(matched)
  wa <- as.numeric(spectrolab::bands(matched))
  if (!isTRUE(all.equal(wa, wb, check.attributes = FALSE, tolerance = 1e-8)))
    stop("Matched grid differs from expected splice-only grid; inspect installed spectrolab behavior")
  returned_ids <- names(matched)
  if (length(returned_ids) != length(ids) || !setequal(returned_ids, ids)) stop("Matching changed sample identities")
  after <- after[match(ids, returned_ids), , drop = FALSE]
  if (!identical(dim(after), dim(baseline)) || any(!is.finite(after))) stop("Matching returned invalid spectra")
  list(w = wa, baseline = baseline, after = after, raw = raw, raw_w = w)
}

# Overlay original and matched scans in the same wavelength window.
preview_draw_panel <- function(pair, records, limits, title) {
  ruse <- pair$raw_w >= limits[1] & pair$raw_w <= limits[2]
  ause <- pair$w >= limits[1] & pair$w <= limits[2]
  values <- c(pair$raw[, ruse, drop = FALSE], pair$after[, ause, drop = FALSE])
  if (!length(values)) {plot.new(); graphics::title(main = paste(title, "outside native range")); return(invisible(NULL))}
  ylim <- range(values)
  if (diff(ylim) == 0) ylim <- ylim + c(-0.001, 0.001)
  plot(limits, ylim, type = "n", xlab = "Wavelength (nm)", ylab = "Reflectance (reader output)", main = title, cex.main = 0.9)
  colors <- grDevices::hcl.colors(nrow(pair$raw), "Dark 3")
  blocks <- split(seq_along(pair$raw_w), cumsum(c(1L, as.integer(diff(pair$raw_w) < 0))))
  ablocks <- split(seq_along(pair$w), cumsum(c(1L, as.integer(diff(pair$w) < 0))))
  for (i in seq_len(nrow(pair$raw))) {
    for (jj in blocks) lines(pair$raw_w[jj], pair$raw[i, jj], col = adjustcolor(colors[i], alpha.f = 0.55), lty = 3, lwd = 1)
    for (jj in ablocks) lines(pair$w[jj], pair$after[i, jj], col = colors[i], lty = 1, lwd = 1.4)
  }
}

# Write one before/after plot for a dataset and native wavelength grid.
preview_plot <- function(pair, records, settings, path, label) {
  pdf(path, width = 13, height = 9, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  groups <- split(seq_along(records), vapply(records, `[[`, character(1), "material"))
  for (material in names(groups)) {
    ii <- groups[[material]]
    p <- pair
    for (field in c("raw", "baseline", "after")) p[[field]] <- pair[[field]][ii, , drop = FALSE]
    par(mfrow = c(2, 2), mar = c(4, 4.5, 3, 1), oma = c(4, 0, 4, 0))
    preview_draw_panel(p, records[ii], c(400, 2400), "Full spectra: dotted original, solid result")
    use <- p$w >= 400 & p$w <= 2400
    change <- p$after[, use, drop = FALSE] - p$baseline[, use, drop = FALSE]
    ylim <- range(c(0, change))
    if (diff(ylim) == 0) ylim <- c(-0.001, 0.001)
    plot(range(p$w[use]), ylim, type = "n", xlab = "Wavelength (nm)", ylab = "Result minus unscaled baseline", main = "Effect across the spectrum", cex.main = 0.9)
    colors <- grDevices::hcl.colors(nrow(change), "Dark 3")
    blocks <- split(seq_along(p$w), cumsum(c(1L, as.integer(diff(p$w) < 0))))
    for (j in seq_len(nrow(change))) for (bb in blocks) {
      bb <- bb[p$w[bb] >= 400 & p$w[bb] <= 2400]
      if (length(bb)) lines(p$w[bb], p$after[j, bb] - p$baseline[j, bb], col = colors[j], lwd = 1.3)
    }
    abline(h = 0, col = "grey55", lty = 2)
    zooms <- list(c(850, 1150), c(1550, 2050))
    for (j in seq_len(min(2L, length(settings$splice)))) zooms[[j]] <- settings$splice[j] + c(-40, 40)
    for (j in 1:2) {
      preview_draw_panel(p, records[ii], zooms[[j]], paste("Transition", j))
      if (length(settings$splice) >= j) {
        abline(v = settings$splice[j], col = "#333333", lty = 2)
        abline(v = settings$splice[j] + c(-1, 1) * settings$windows[j], col = "grey60", lty = 3)
      }
    }
    mtext(paste(label, material, paste0("n=", length(ii)), sep = " / "), side = 3, outer = TRUE, line = 1.2, cex = 0.8)
    settings_text <- if (settings$flag == "FALSE") "FALSE: no correction applied; dotted and solid traces coincide" else
      paste0("Splices: ", paste(settings$splice, collapse = ", "), " nm; windows: ", paste(settings$windows, collapse = ", "), " nm; fixed detector: ", settings$fixed)
    mtext(settings_text, side = 3, outer = TRUE, line = 0, cex = 0.75)
    mtext("Colors identify scans. Original = dotted; result = solid. Native overlaps remain visible in the original.", side = 1, outer = TRUE, line = 0.5, cex = 0.75)
    mtext("Change panel uses the same detector selection without scaling as its baseline. No resampling or normalization.", side = 1, outer = TRUE, line = 2, cex = 0.7)
  }
}

# Run confirmed detector settings and save plot and support logs.
run_sensor_matching_preview <- function(
    review_file = "analyses/config/instrument_optic_review.csv",
    data_root = "analyses/data/shared-folders",
    output_root = "analyses/outputs/sensor_matching_preview",
    materials = c("pnt1", "pnt2", "pnt3", "pnt4", "tvk", "fab2"),
    max_per_material = 3L) {
  if (!requireNamespace("spectrolab", quietly = TRUE)) stop("Install the spectrolab version used by your QC app")
  h <- preview_load_helpers()
  if (length(max_per_material) != 1L || is.na(max_per_material) || max_per_material < 1 ||
      (!is.infinite(max_per_material) && max_per_material != floor(max_per_material))) stop("Invalid max_per_material")
  review <- h$diag_read_csv(review_file)
  required <- c("source_folder", "metadata_file", "instrument_standard", "optic_standard", "apply_sensor_matching",
    "splice_1_nm", "splice_2_nm", "window_1_nm", "window_2_nm", "fixed_sensor")
  if (!nrow(review) || anyDuplicated(names(review)) || !all(required %in% names(review))) stop("Review table missing settings; run script 04 first")
  for (field in c("source_folder", "metadata_file")) if (any(!nzchar(h$diag_clean(review[[field]])))) stop("Blank ", field)
  data_root <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  out <- tempfile(paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = output_root)
  dir.create(out, recursive = TRUE)
  if (!file.copy(review_file, file.path(out, "instrument_optic_review_snapshot.csv"))) stop("Could not save the settings snapshot")
  # Record the exact original and local method bodies for reproducibility.
  matcher <- preview_load_matcher()
  original <- utils::getS3method("match_sensors", "spectra", envir = asNamespace("spectrolab"))
  dput(original, file = file.path(out, "spectrolab_method_original.R"))
  dput(matcher, file = file.path(out, "spectrolab_method_local.R"))
  writeLines(c("Local patch: apply every calculated detector factor, including detector 3 on overlap data.",
    paste("spectrolab version:", as.character(utils::packageVersion("spectrolab"))),
    "The installed package and its registered S3 method were not modified."), file.path(out, "matching_implementation.txt"))
  writeLines("RUNNING", file.path(out, "RUN_STATUS.txt"))
  log <- summaries <- jumps <- native_values <- list()
  record_log <- function(i, status, filename = "", path = "", note = "") {
    log[[length(log) + 1L]] <<- data.frame(review_row = i, source_folder = review$source_folder[i],
      filename = filename, path = path, status = status, note = note)
  }
  for (i in seq_len(nrow(review))) {
    row <- review[i, , drop = FALSE]
    message("[", i, "/", nrow(review), "] ", row$source_folder)
    settings <- tryCatch(preview_settings(row), error = function(e) {
      record_log(i, "SETTINGS_ERROR", note = conditionMessage(e)); NULL
    })
    if (is.null(settings)) next
    if (settings$flag == "REVIEW") {
      record_log(i, "SKIPPED_REVIEW", note = "Choose TRUE or FALSE in the review CSV")
      next
    }
    tryCatch({
      folder <- normalizePath(file.path(data_root, row$source_folder), winslash = "/", mustWork = TRUE)
      if (!startsWith(folder, paste0(data_root, "/")) || basename(row$metadata_file) != row$metadata_file) stop("Invalid folder or metadata path")
      m <- h$diag_read_csv(file.path(folder, row$metadata_file))
      if (!all(c("fullFilename", "targetClass") %in% names(m)) || !nrow(m) || anyDuplicated(m$fullFilename)) stop("Invalid metadata IDs/columns")
      if (any(!nzchar(h$diag_clean(m$fullFilename))) || any(!nzchar(h$diag_clean(m$targetClass)))) stop("Blank filename or material")
      fields <- intersect(c("herbariumCode", "instrumentModel", "opticalSetupDescription", "measurementAreaDiameter",
        "lensFieldOfView", "distanceTargetToSensor", "angleLightToSensor"), intersect(names(m), names(review)))
      repeated <- sum(review$source_folder == row$source_folder & review$metadata_file == row$metadata_file) > 1L
      if (repeated) {
        if (!length(fields)) stop("Cannot disambiguate review rows")
        keep <- rep(TRUE, nrow(m))
        for (field in fields) keep <- keep & h$diag_clean(m[[field]]) == h$diag_clean(row[[field]])
        m <- m[keep, , drop = FALSE]
      } else if (length(fields) && nrow(unique(m[fields])) > 1L) stop("Multiple configurations in metadata; split review rows first")
      selected <- h$diag_pick_rows(m, materials, max_per_material)
      if (!length(selected)) stop("No selected materials; use materials=NULL if needed")
      # Prefer the accepted scan export when submissions also contain source files.
      good <- file.path(folder, "good_files_full_filenames")
      scan_dir <- if (dir.exists(good)) good else folder
      files <- list.files(scan_dir, recursive = TRUE, full.names = TRUE, ignore.case = TRUE, pattern = "[.](sig|sed|asd|txt)$")
      records <- list()
      for (j in selected) {
        tryCatch({
          hit <- h$diag_find_file(m[j, , drop = FALSE], files)
          z <- h$diag_read_native(hit$path)
          z$material <- sub("^TC", "", m$targetClass[j]); z$fullFilename <- m$fullFilename[j]
          z$path <- hit$path
          records[[length(records) + 1L]] <- z
          record_log(i, "READ", m$fullFilename[j], hit$path, paste("Matched by", hit$matched_by))
        }, error = function(e) record_log(i, "READ_ERROR", m$fullFilename[j], note = conditionMessage(e)))
      }
      if (!length(records)) stop("No readable selected spectra")
      keys <- vapply(records, function(z) paste(sprintf("%.17g", z$w), collapse = ";"), character(1))
      grids <- split(seq_along(records), match(keys, unique(keys)))
      for (g in seq_along(grids)) tryCatch({
        rr <- records[grids[[g]]]
        notices <- character()
        pair <- withCallingHandlers(preview_match_grid(rr, settings), warning = function(w) {
          notices <<- c(notices, conditionMessage(w)); invokeRestart("muffleWarning")
        })
        stem <- sprintf("%02d_%s_grid%02d", i, gsub("[^A-Za-z0-9_-]", "_", row$source_folder), g)
        preview_plot(pair, rr, settings, file.path(out, paste0(stem, ".pdf")),
          paste(row$source_folder, row$instrument_standard, row$optic_standard, sep = " / "))
        saveRDS(list(pair = pair, metadata = rr, settings = settings), file.path(out, paste0(stem, ".rds")))
        for (k in seq_along(rr)) {
          difference <- pair$after[k, ] - pair$baseline[k, ]
          summaries[[length(summaries) + 1L]] <- data.frame(review_row = i, source_folder = row$source_folder,
            fullFilename = rr[[k]]$fullFilename, material = rr[[k]]$material, grid = g,
            matching = settings$flag, rms_change = sqrt(mean(difference^2)), max_absolute_change = max(abs(difference)),
            min_after = min(pair$after[k, ]), max_after = max(pair$after[k, ]), note = paste(unique(notices), collapse = " / "))
        }
        for (j in seq_along(settings$splice)) {
          picks <- preview_window_bands(pair$w, settings$splice[j], settings$windows[j], allow_nearest = TRUE)
          before <- preview_local_jump(pair$w, pair$baseline, settings$splice[j], settings$windows[j], allow_nearest = TRUE)
          after <- preview_local_jump(pair$w, pair$after, settings$splice[j], settings$windows[j], allow_nearest = TRUE)
          jumps[[length(jumps) + 1L]] <- data.frame(review_row = i, source_folder = row$source_folder,
            fullFilename = vapply(rr, `[[`, character(1), "fullFilename"), material = vapply(rr, `[[`, character(1), "material"),
            grid = g, splice_nm = settings$splice[j], window_nm = settings$windows[j],
            n_left_bands = length(picks$left), n_right_bands = length(picks$right),
            left_min_nm = min(pair$w[picks$left]), left_max_nm = max(pair$w[picks$left]),
            right_min_nm = min(pair$w[picks$right]), right_max_nm = max(pair$w[picks$right]),
            used_nearest_band = picks$used_nearest,
            local_right_minus_left_before = before, local_right_minus_left_after = after)
          native_channels <- which(abs(pair$raw_w - settings$splice[j]) <= 10)
          blocks <- cumsum(c(1L, as.integer(diff(pair$raw_w) < 0)))
          if (length(native_channels)) for (k in seq_along(rr)) {
            native_values[[length(native_values) + 1L]] <- data.frame(review_row = i, source_folder = row$source_folder,
              fullFilename = rr[[k]]$fullFilename, material = rr[[k]]$material, grid = g,
              entered_splice_nm = settings$splice[j], native_channel = native_channels,
              native_detector_block = blocks[native_channels], wavelength_nm = pair$raw_w[native_channels],
              original_reflectance = pair$raw[k, native_channels])
          }
        }
        if (any(grepl("NEAREST_BAND", notices, fixed = TRUE))) record_log(i, "WINDOW_NEAREST_BAND", note = paste(unique(notices), collapse = " / "))
        record_log(i, if (settings$flag == "TRUE") "MATCHED_PREVIEW" else "UNCHANGED_FALSE", note = paste(stem, paste(unique(notices), collapse = " / ")))
      }, error = function(e) record_log(i, "MATCH_OR_PLOT_ERROR", note = paste("grid", g, conditionMessage(e))))
    }, error = function(e) record_log(i, "DATASET_ERROR", note = conditionMessage(e)))
  }
  log <- if (length(log)) do.call(rbind, log) else data.frame()
  write.csv(log, file.path(out, "preview_log.csv"), row.names = FALSE, na = "")
  if (length(summaries)) write.csv(do.call(rbind, summaries), file.path(out, "change_summary.csv"), row.names = FALSE, na = "")
  if (length(jumps)) write.csv(do.call(rbind, jumps), file.path(out, "local_transition_summary.csv"), row.names = FALSE, na = "")
  if (length(native_values)) write.csv(do.call(rbind, native_values), file.path(out, "native_transition_values.csv"), row.names = FALSE, na = "")
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  issues <- nrow(log) && any(grepl("ERROR|SKIPPED|NEAREST_BAND", log$status))
  writeLines(if (issues) "COMPLETE_WITH_FLAGS" else "COMPLETE", file.path(out, "RUN_STATUS.txt"))
  writeLines(c("Matching preview only: no resampling, no normalization, no raw-file edits.",
    "Local spectrolab copy applies both calculated adjustments for overlapping three-detector data; installed package unchanged.",
    "Review CSV is unchanged; a snapshot records the exact settings used.",
    "Local right-minus-left differences include genuine slope; these are descriptive, not pass/fail tests.",
    "A smaller discontinuity alone does not establish a better spectrum: inspect full-spectrum changes and preserved absorption features.",
    "READ errors and REVIEW rows are not silently corrected. Inspect preview_log.csv.",
    paste("Materials:", if (is.null(materials)) "ALL" else paste(materials, collapse = ", ")),
    paste("Maximum scans/material:", max_per_material)), file.path(out, "README.txt"))
  message("Preview complete: ", normalizePath(out, winslash = "/"))
  if (issues) warning("Some rows need attention (errors, skipped rows, or nearest-band windows). Inspect preview_log.csv.", call. = FALSE)
  invisible(list(output_dir = normalizePath(out, winslash = "/"), log = log))
}

if (isTRUE(getOption("iherbspec.preview.autorun", TRUE))) {
  sensor_matching_preview_result <- run_sensor_matching_preview()
}
