# From the repository root:
# source("analyses/old_scripts/foreoptic to none.R")
# out <- foreoptic_to_none()
#
# Creates diagnostic copies of supported flagged SEDs using the target/reference
# DN ratio. The None header describes the exported copy. It says nothing about
# which physical optic was mounted. Keep the originals and the audit together.

# Compare saved reflectance with the detector ratio for flagged exports.
foreoptic_to_none <- function(data_root = "analyses/data/shared-folders",
                              output_root = "analyses/outputs/foreoptic_to_none",
                              include_wr = FALSE, write_copies = TRUE,
                              wavelength_range = c(400, 2400)) {
  stopifnot(is.logical(include_wr), length(include_wr) == 1L, !is.na(include_wr),
            is.logical(write_copies), length(write_copies) == 1L, !is.na(write_copies),
            is.numeric(wavelength_range), length(wavelength_range) == 2L,
            all(is.finite(wavelength_range)), diff(wavelength_range) > 0)
  root <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  files <- list.files(root, "[.]sed$", recursive = TRUE, full.names = TRUE,
                      ignore.case = TRUE)
  files <- files[basename(dirname(files)) == "good_files_full_filenames"]
  if (!length(files)) stop("No .sed files under good_files_full_filenames.")

  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  output_root <- normalizePath(output_root, winslash = "/", mustWork = TRUE)
  if (output_root == root || startsWith(output_root, paste0(root, "/"))) {
    stop("Choose an output directory outside the shared-folders input.")
  }
  out <- tempfile("run_", tmpdir = output_root)
  if (!dir.create(out)) stop("Could not create the run directory.")
  dir.create(file.path(out, "by_material"))

  relative <- substring(files, nchar(root) + 2L)
  folders <- sub("/.*$", "", relative)
  dataset_ids <- sprintf("Dataset %02d", match(folders, unique(folders)))
  spectra <- vector("list", length(files))
  audit <- lapply(seq_along(files), function(i) {
    name <- basename(files[i])
    # In shared folders the filenames encode the targetClass from metadata.
    material <- sub("^.*_TC([^_]+)_kit.*$", "\\1", name)
    if (identical(material, name)) material <- NA_character_
    row <- data.frame(source_file = relative[i], dataset = dataset_ids[i],
                      material = material, foreoptic_original = NA_character_,
                      foreoptic_status = NA_character_, wr_original = NA_character_,
                      selected = FALSE, ratio_rmse_pp = NA_real_,
                      ratio_max_abs_delta_pp = NA_real_,
                      median_before_pct = NA_real_, median_after_pct = NA_real_,
                      invalid_ratio_bands = NA_integer_, corrected_file = NA_character_,
                      status = "review", note = NA_character_)

    tryCatch({
      lines <- readLines(files[i], warn = FALSE)
      optic <- grep("^\\s*(Foreoptic:\\s*)+", lines, ignore.case = TRUE, perl = TRUE)
      if (length(optic) != 1L) stop("Missing or ambiguous Foreoptic header.")
      row$foreoptic_original <- sub("^\\s*(Foreoptic:\\s*)+", "", lines[optic],
                                   ignore.case = TRUE, perl = TRUE)
      optics <- trimws(strsplit(row$foreoptic_original, ",", fixed = TRUE)[[1L]])
      if (length(optics) != 2L || any(!nzchar(optics))) stop("Expected two Foreoptic entries.")
      optics_key <- tolower(gsub("[[:space:]]+", " ", optics))
      row$foreoptic_status <- if (all(optics_key == "none {dn}")) {
        "none_dn"
      } else if (optics_key[1L] != optics_key[2L]) {
        "reference_target_mismatch"
      } else {
        "matching_nonstandard"
      }

      wr <- grep("^\\s*Calibrated Reference Correction File:", lines, ignore.case = TRUE, perl = TRUE)
      if (length(wr) > 1L) stop("Ambiguous reference correction header.")
      if (length(wr)) row$wr_original <- trimws(sub("^[^:]+:", "", lines[wr]))
      wr_key <- tolower(row$wr_original)
      has_wr <- !is.na(wr_key) && nzchar(wr_key) && wr_key != "none"
      row$selected <- row$foreoptic_status != "none_dn" || (include_wr && has_wr)
      if (!row$selected) {
        row$status <- if (has_wr) "wr_only" else "standard_header"
        return(row)
      }

      if (is.na(material)) stop("Cannot identify target class from shared-folder filename.")
      if (!any(grepl("^\\s*Measurement:\\s*REFLECTANCE\\s*$", lines,
                     ignore.case = TRUE, perl = TRUE))) stop("Expected a reflectance scan.")
      if (!any(grepl("^\\s*Radiometric Calibration:\\s*DN\\s*$", lines,
                     ignore.case = TRUE, perl = TRUE))) stop("Expected DN radiometric calibration.")
      data_line <- grep("^\\s*Data:\\s*$", lines, ignore.case = TRUE, perl = TRUE)
      if (length(data_line) != 1L || data_line + 1L >= length(lines)) stop("Missing spectral data.")
      columns <- tolower(gsub("[[:space:]]+", "", lines[data_line + 1L]))
      if (columns != "wvlnorm.dn(ref.)norm.dn(target)reflect.%") {
        stop("Expected wavelength, reference DN, target DN and Reflect. % in that order.")
      }
      rows <- seq.int(data_line + 2L, length(lines))
      rows <- rows[nzchar(trimws(lines[rows]))]
      fields <- strsplit(trimws(lines[rows]), "[[:space:]]+")
      if (!length(fields) || any(lengths(fields) != 4L)) stop("Invalid spectral rows.")
      values <- matrix(suppressWarnings(as.numeric(unlist(fields))), ncol = 4, byrow = TRUE)
      w <- values[, 1L]
      if (any(!is.finite(w)) || is.unsorted(w, strictly = TRUE)) stop("Invalid wavelength grid.")
      ref <- values[, 2L]
      target <- values[, 3L]
      before <- values[, 4L]
      after <- rep(NA_real_, length(w))
      valid <- is.finite(ref) & ref > 0 & is.finite(target)
      after[valid] <- 100 * (target[valid] / ref[valid])
      after[!is.finite(after)] <- NA_real_
      row$invalid_ratio_bands <- sum(is.na(after))
      keep <- w >= wavelength_range[1L] & w <= wavelength_range[2L]
      comparable <- keep & is.finite(before) & is.finite(after)
      if (!any(comparable)) stop("No comparable bands in the reporting range.")
      delta <- after - before
      row$ratio_rmse_pp <- sqrt(mean(delta[comparable]^2))
      row$ratio_max_abs_delta_pp <- max(abs(delta[comparable]))
      row$median_before_pct <- median(before[comparable])
      row$median_after_pct <- median(after[comparable])
      spectra[[i]] <<- data.frame(source_file = relative[i], dataset = dataset_ids[i],
                                 material = material, wavelength_nm = w[keep],
                                 reference_dn = ref[keep], target_dn = target[keep],
                                 before_pct = before[keep], after_pct = after[keep],
                                 change_pp = delta[keep])
      if (row$invalid_ratio_bands > 0L || any(!is.finite(before))) {
        stop("Invalid spectral values. See the comparison CSV for valid bands.")
      }
      row$status <- "compared"
      if (write_copies) {
        destination <- file.path("corrected_sed", relative[i])
        path <- file.path(out, destination)
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        lines[optic] <- "Foreoptic: None {DN}, None {DN}"
        prefix <- sub("[^[:space:]]+[[:space:]]*$", "", lines[rows])
        lines[rows] <- paste0(prefix, sprintf("%.6f", after))
        if (length(wr)) {
          lines[wr] <- "Calibrated Reference Correction File: none"
        } else {
          lines <- append(lines, "Calibrated Reference Correction File: none", after = optic)
        }
        writeLines(lines, path, useBytes = TRUE)
        row$corrected_file <- destination
        row$status <- "copy_written"
      }
      row
    }, error = function(e) {
      row$status <- "review"
      row$note <- conditionMessage(e)
      row
    })
  })
  audit <- do.call(rbind, audit)
  write.csv(audit, file.path(out, "foreoptic_audit.csv"), row.names = FALSE)
  spectra <- Filter(Negate(is.null), spectra)
  if (length(spectra)) {
    materials <- vapply(spectra, function(x) x$material[1L], character(1L))
    plots <- split(spectra, materials)
    file_names <- make.unique(gsub("[^A-Za-z0-9._-]", "_", names(plots)), sep = "_")
    colors <- setNames(hcl.colors(length(unique(dataset_ids)), "Dark 3"), unique(dataset_ids))

    grDevices::pdf(file.path(out, "before_after_by_material.pdf"), width = 10, height = 6)
    device <- grDevices::dev.cur()
    tryCatch({
      for (j in seq_along(plots)) {
        scans <- plots[[j]]
        d <- do.call(rbind, scans)
        write.csv(d, file.path(out, "by_material", paste0("before_after_", file_names[j], ".csv")),
                  row.names = FALSE)
        limits <- range(c(d$before_pct, d$after_pct), finite = TRUE)
        if (diff(limits) == 0) limits <- limits + c(-1, 1)
        par(mfrow = c(1, 2), mar = c(4.3, 4.3, 3.0, 0.8), oma = c(2.5, 0, 2.4, 0))
        for (column in c("before_pct", "after_pct")) {
          plot(NA_real_, xlim = wavelength_range, ylim = limits,
               xlab = "Wavelength (nm)", ylab = "Reflectance (%)",
               main = if (column == "before_pct") "Saved reflectance" else "Recalculated DN ratio")
          for (scan in scans) {
            lines(scan$wavelength_nm, scan[[column]], lwd = 0.8,
                  col = adjustcolor(colors[[scan$dataset[1L]]], alpha.f = 0.65))
          }
          if (column == "after_pct") {
            groups <- unique(d$dataset)
            legend("bottomleft", groups, col = colors[groups], lty = 1, bty = "o", bg = "white",
                   cex = 0.8, ncol = max(1L, ceiling(length(groups) / 6)))
          }
        }
        mtext(paste(toupper(names(plots)[j]), "|", length(scans), "scans"), outer = TRUE,
              side = 3, line = 0.6, font = 2)
        mtext("Same scans and axes in both panels. Dataset IDs are listed in the audit.",
              outer = TRUE, side = 1, line = 0.6, cex = 0.85)
      }
    }, finally = grDevices::dev.off(device))
  }
  message(sum(audit$selected), " selected, ", sum(audit$status == "copy_written"),
          " copies written, ", sum(audit$status == "review"), " files need review. Output: ", out)
  invisible(out)
}
