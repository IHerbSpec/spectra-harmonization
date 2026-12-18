# Run from the repository root with Rscript or source this file in R.
# Compare selected kit materials on reflectance and normalized scales.
compare_materials <- function(master_csv, output_dir = NULL, materials = NULL,
                              contrast_sets = NULL) {
  wavelengths <- seq(400, 2400, 5)
  if (is.null(output_dir)) {
    output_dir <- tempfile("material_comparisons_", tmpdir = dirname(master_csv))
  }
  if (dir.exists(output_dir) || file.exists(output_dir)) {
    stop("Choose a new output directory: ", output_dir)
  }
  d <- read.csv(master_csv, check.names = FALSE, colClasses = "character",
                na.strings = c("", "NA"))
  if (!nrow(d)) stop("The master CSV has no scans.")
  setup_cols <- c("dataset_id", "instrument_standard", "optic_standard")
  required <- c("sample_key", "targetClass", setup_cols)
  if (!all(required %in% names(d))) {
    stop("Missing metadata columns: ", paste(setdiff(required, names(d)), collapse = ", "))
  }
  d[required] <- lapply(d[required], trimws)
  if (anyNA(d[required]) || any(unlist(d[required]) == "") || anyDuplicated(d$sample_key)) {
    stop("Required metadata must be complete and sample_key must be unique.")
  }
  if ("vector_normalized" %in% names(d) &&
      !all(toupper(d$vector_normalized) %in% "FALSE")) {
    stop("Use the preprocessed reflectance master CSV.")
  }
  bands <- as.character(wavelengths)
  if (!all(bands %in% names(d)) || anyDuplicated(names(d))) {
    stop("Expected unique, increasing wavelength columns named by wavelength in nm.")
  }
  x <- vapply(d[bands], as.numeric, numeric(nrow(d)))
  # Keep a matrix for single-row inputs too.
  dim(x) <- c(nrow(d), length(bands))
  colnames(x) <- bands
  norm <- sqrt(rowSums(x^2))
  if (any(!is.finite(norm) | norm <= 0)) stop("Spectra must be finite with positive vector norms.")
  vn <- sweep(x, 1, norm, "/")
  if (is.null(materials)) materials <- sort(unique(d$targetClass))
  materials <- unique(materials)
  if (!length(materials) || !all(materials %in% d$targetClass)) {
    stop("Unknown or empty materials selection.")
  }

  # Keep individual datasets distinct even when their standardized labels match.
  key <- unique(d[setup_cols])
  key <- key[do.call(order, key), , drop = FALSE]
  key$setup <- sprintf("S%02d", seq_len(nrow(key)))
  key$color <- grDevices::hcl.colors(nrow(key), "Dark 3")
  key$line_type <- rep(1:4, length.out = nrow(key))
  d$setup <- rep(NA_character_, nrow(d))
  for (i in seq_len(nrow(key))) {
    same <- Reduce(`&`, lapply(setup_cols, function(col) d[[col]] == key[[col]][i]))
    d$setup[same] <- key$setup[i]
  }
  if (!is.null(contrast_sets)) {
    if (!is.list(contrast_sets) || is.null(names(contrast_sets)) ||
        anyNA(names(contrast_sets)) || any(!nzchar(names(contrast_sets))) ||
        anyDuplicated(names(contrast_sets))) stop("contrast_sets must be a uniquely named list.")
    for (ids in contrast_sets) {
      if (length(ids) < 2 || anyDuplicated(ids) ||
          !all(ids %in% key$setup)) stop("Use at least two distinct setup IDs from setup_key.csv.")
    }
  }
  if (!dir.create(output_dir, recursive = TRUE)) stop("Could not create output directory.")
  write.csv(key, file.path(output_dir, "setup_key.csv"), row.names = FALSE)
  d$vector_norm <- norm
  d$vector_normalized <- FALSE
  write.csv(data.frame(d[setdiff(names(d), bands)], x, check.names = FALSE),
            file.path(output_dir, "reflectance.csv"), row.names = FALSE)
  d$vector_normalized <- TRUE
  write.csv(data.frame(d[setdiff(names(d), bands)], vn, check.names = FALSE),
            file.path(output_dir, "vector_normalized.csv"), row.names = FALSE)
  d$vector_normalized <- FALSE
  writeLines(c(paste("Master:", normalizePath(master_csv)),
               paste("Wavelengths:", paste(wavelengths, collapse = ", ")),
               "Repeatability is the median within-setup SD among setups with at least two scans.",
               "Between-setup SD gives each setup mean equal weight.",
               capture.output(sessionInfo())), file.path(output_dir, "analysis_info.txt"))

  # Each figure fits a half-width slide panel. PDF also works without Cairo.
  save_plot <- function(stem, draw, width = 5.8, height = 3.8) {
    render <- function(open_device) {
      open_device()
      on.exit(grDevices::dev.off())
      par(mar = c(3.8, 4.4, 1.1, 0.7), mgp = c(2.5, 0.7, 0), las = 1,
          font.lab = 2, cex.axis = 0.95)
      draw()
    }
    render(function() pdf(paste0(stem, ".pdf"), width, height, useDingbats = FALSE))
    if (capabilities("cairo")) {
      render(function() png(paste0(stem, ".png"), width, height, units = "in",
                            res = 300, type = "cairo"))
    }
  }
  grid_plot <- function(xlim, ylim, xlab, ylab) {
    plot(NA_real_, NA_real_, type = "n", xlim = xlim, ylim = ylim,
         xlab = xlab, ylab = ylab, bty = "l")
    grid(col = "#E4E8E6", lty = 1)
  }
  wave_plot <- function(ylim, ylab) grid_plot(range(wavelengths), ylim, "Wavelength (nm)", ylab)
  setup_legend <- function(styles, position = "topright") {
    legend(position, styles$setup, col = styles$color, lty = styles$line_type,
           lwd = 2, bty = "n", cex = 0.85, ncol = if (nrow(styles) > 6) 2 else 1)
  }
  contrast_log <- list()

  for (m in seq_along(materials)) {
    material <- materials[m]
    folder <- file.path(output_dir, sprintf("%02d_%s", m, gsub("[^a-zA-Z0-9_-]", "_", material)))
    dir.create(folder)
    rows <- which(d$targetClass == material)
    groups <- split(rows, d$setup[rows])
    styles <- key[match(names(groups), key$setup), , drop = FALSE]
    styles$n_scans <- lengths(groups)
    write.csv(styles, file.path(folder, "setup_counts.csv"), row.names = FALSE)
    summarize <- function(fn) {
      vapply(groups, function(g) apply(100 * x[g, , drop = FALSE], 2, fn),
             numeric(length(bands)))
    }
    avg <- summarize(mean)
    lo <- summarize(function(y) if (length(y) >= 2) quantile(y, 0.05) else NA_real_)
    hi <- summarize(function(y) if (length(y) >= 2) quantile(y, 0.95) else NA_real_)
    within <- summarize(sd)
    typical <- apply(within, 1, median, na.rm = TRUE)
    between <- apply(avg, 1, sd)
    write.csv(data.frame(wavelength_nm = wavelengths, between_setup_sd_pp = between,
                         median_within_setup_sd_pp = typical,
                         n_setups = ncol(avg), n_with_repeat_scans = sum(styles$n_scans >= 2)),
              file.path(folder, "variability.csv"), row.names = FALSE)
    summaries <- lapply(seq_along(groups), function(i) {
      data.frame(setup = styles$setup[i], wavelength_nm = wavelengths,
                 n_scans = styles$n_scans[i], mean_percent = avg[, i],
                 q05_percent = lo[, i], q95_percent = hi[, i], sd_pp = within[, i])
    })
    write.csv(do.call(rbind, summaries), file.path(folder, "spectral_summary.csv"), row.names = FALSE)
    save_plot(file.path(folder, "mean_reflectance"), function() {
      wave_plot(range(c(avg, lo, hi), na.rm = TRUE), "Reflectance (%)")
      for (i in which(styles$n_scans >= 2)) {
        polygon(c(wavelengths, rev(wavelengths)), c(lo[, i], rev(hi[, i])),
                col = adjustcolor(styles$color[i], alpha.f = 0.13), border = NA)
      }
      matlines(wavelengths, avg, col = styles$color, lty = styles$line_type, lwd = 2)
      # For crowded figures, use the separate setup key panel.
      if (nrow(styles) <= 6) setup_legend(styles)
    })
    if (any(is.finite(c(between, typical)))) {
      save_plot(file.path(folder, "variability"), function() {
        wave_plot(range(c(0, between, typical), na.rm = TRUE), "Reflectance SD (percentage points)")
        lines(wavelengths, between, col = "#694494", lwd = 2.5)
        lines(wavelengths, typical, col = "#12746D", lwd = 2.5, lty = 2)
        shown <- c(any(is.finite(between)), any(is.finite(typical)))
        legend("topright", c("Between setups", "Repeat scans (median SD)")[shown],
               col = c("#694494", "#12746D")[shown], lty = c(1, 2)[shown],
               lwd = 2.5, bty = "n", cex = 0.85)
      })
    }
    save_plot(file.path(folder, "setup_key"), function() {
      par(mar = rep(0.3, 4))
      plot.new()
      plot.window(xlim = c(0, 1), ylim = c(0, nrow(styles) + 1))
      y <- rev(seq_len(nrow(styles)))
      segments(0.02, y, 0.09, y, col = styles$color, lty = styles$line_type, lwd = 2)
      label <- paste(styles$setup, sub("^SHARE-", "", styles$dataset_id, ignore.case = TRUE),
                     sprintf("(n=%d)", styles$n_scans))
      cex <- min(1, 0.85 / max(strwidth(label)))
      text(0.11, y, label, adj = 0, cex = cex)
    }, width = 5.8, height = max(2.3, nrow(styles) * 0.21 + 0.4))

    # Default contrast uses one observed setup per model, prioritizing scan count.
    # An explicitly supplied list can instead hold fixed setups across targets.
    sets <- contrast_sets
    if (is.null(sets)) {
      pick <- order(-styles$n_scans, styles$setup)
      reps <- pick[!duplicated(styles$instrument_standard[pick])]
      core <- c("HR-1024i", "NaturaSpec", "LabSpec Pro")
      reps <- reps[match(core, styles$instrument_standard[reps], nomatch = 0)]
      if (length(reps) >= 2) sets <- list(selected_models = styles$setup[reps])
      taes <- grepl("TAES", styles$dataset_id, ignore.case = TRUE) &
              styles$instrument_standard == "HR-1024i"
      if (sum(taes) >= 2) sets$TAES_optics <- styles$setup[taes]
    }
    for (j in seq_along(sets)) {
      ids <- sets[[j]]
      idx <- match(ids, styles$setup)
      contrast_log[[length(contrast_log) + 1L]] <- data.frame(
        material = material, contrast = names(sets)[j], reference = ids[1],
        requested = paste(ids, collapse = " "),
        missing = paste(ids[is.na(idx)], collapse = " "))
      if (anyNA(idx)) next
      delta <- sweep(avg[, idx[-1], drop = FALSE], 1, avg[, idx[1]], "-")
      colnames(delta) <- paste(ids[-1], "-", ids[1])
      stem <- file.path(folder, sprintf("contrast_%02d_%s", j,
                                        gsub("[^a-zA-Z0-9_-]", "_", names(sets)[j])))
      write.csv(data.frame(wavelength_nm = wavelengths, delta, check.names = FALSE),
                paste0(stem, ".csv"), row.names = FALSE)
      save_plot(stem, function() {
        wave_plot(range(c(0, delta)), "Reflectance difference (pp)")
        abline(h = 0, col = "grey50", lty = 2)
        matlines(wavelengths, delta, col = styles$color[idx[-1]],
                 lty = styles$line_type[idx[-1]], lwd = 2.4)
        legend("topright", colnames(delta), col = styles$color[idx[-1]],
               lty = styles$line_type[idx[-1]], lwd = 2.4, bty = "n", cex = 0.85)
      })
    }

    # Independently fitted, band-centered PCA for each input and material.
    for (version in c("reflectance", "vector_normalized")) {
      z <- if (version == "reflectance") x else vn
      if (length(rows) < 3) next
      pc <- prcomp(z[rows, , drop = FALSE], center = TRUE, scale. = FALSE, rank. = 2)
      total <- sum(pc$sdev^2)
      if (!is.finite(total) || total == 0) next
      pct <- 100 * pc$sdev[1:2]^2 / total
      xy <- pc$x[, 1:2, drop = FALSE]
      si <- match(d$setup[rows], styles$setup)
      stem <- file.path(folder, paste0("pca_", version))
      write.csv(data.frame(d[rows, c("sample_key", "setup", "targetClass")], xy),
                paste0(stem, "_scores.csv"), row.names = FALSE)
      write.csv(data.frame(wavelength_nm = wavelengths, pc$rotation[, 1:2, drop = FALSE]),
                paste0(stem, "_loadings.csv"), row.names = FALSE)
      write.csv(data.frame(axis = c("PC1", "PC2"), variance_percent = pct),
                paste0(stem, "_variance.csv"), row.names = FALSE)
      save_plot(stem, function() {
        grid_plot(range(xy[, 1]), range(xy[, 2]), sprintf("PC1 (%.1f%%)", pct[1]),
                  sprintf("PC2 (%.1f%%)", pct[2]))
        points(xy, pch = 19, col = adjustcolor(styles$color[si], alpha.f = 0.7))
        if (nrow(styles) <= 6) {
          legend("topright", styles$setup, col = styles$color, pch = 19, bty = "n", cex = 0.85)
        }
      })
      # Quantify relative separation in the full spectral space of each PCA.
      centers <- t(vapply(groups, function(g) colMeans(z[g, , drop = FALSE]), numeric(length(bands))))
      between_rms <- if (nrow(centers) >= 2) sqrt(mean(apply(centers, 2, var))) else NA_real_
      within_rms <- vapply(groups, function(g) {
        if (length(g) < 2) return(NA_real_)
        sqrt(sum(sweep(z[g, , drop = FALSE], 2, colMeans(z[g, , drop = FALSE]))^2) /
             ((length(g) - 1) * length(bands)))
      }, numeric(1))
      repeat_rms <- median(within_rms, na.rm = TRUE)
      write.csv(data.frame(n_setups = length(groups), between_rms = between_rms,
                           median_repeat_rms = repeat_rms,
                           between_to_repeat = if (length(groups) >= 2 &&
                             is.finite(repeat_rms) && repeat_rms > 0) between_rms / repeat_rms else NA_real_),
                paste0(stem, "_separation.csv"), row.names = FALSE)
    }
  }
  if (length(contrast_log)) {
    write.csv(do.call(rbind, contrast_log), file.path(output_dir, "contrast_log.csv"), row.names = FALSE)
  }
  message("Comparison output: ", normalizePath(output_dir))
  invisible(normalizePath(output_dir))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1 || length(args) > 2) {
    stop("Usage: Rscript analyses/old_scripts/07_compare_materials.R MASTER.csv [OUTPUT_DIR]")
  }
  compare_materials(args[1], if (length(args) == 2) args[2] else NULL)
}
