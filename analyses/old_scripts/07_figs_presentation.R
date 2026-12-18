# Source from the repository root, then call presentation_figures().
# Generate the earlier presentation figures from the reflectance master.
presentation_figures <- function(master_csv, output_dir = NULL) {
  wavelengths <- seq(400, 2400, 5)
  bands <- as.character(wavelengths)
  paints <- paste0("pnt", 1:4)
  targets <- c("pnt2", "tvk")
  fields <- c("sample_key", "targetClass", "dataset_id", "herbariumCode",
              "instrument_standard", "optic_standard")
  d <- read.csv(master_csv, check.names = FALSE, colClasses = "character")
  if (anyDuplicated(names(d)) || !all(c(fields, bands) %in% names(d))) {
    stop("Select the Step 06 master CSV with metadata and all 401 wavelength columns.")
  }
  d <- d[which(d$targetClass %in% c(paints, targets)), , drop = FALSE]
  d[fields] <- lapply(d[fields], trimws)
  if (!nrow(d) || anyNA(d[fields]) || any(unlist(d[fields]) == "") ||
      anyDuplicated(d$sample_key)) {
    stop("Selected scans need complete setup metadata and unique sample keys.")
  }
  if ("vector_normalized" %in% names(d) &&
      !all(toupper(trimws(d$vector_normalized)) %in% "FALSE")) {
    stop("Select the reflectance master CSV.")
  }
  x <- as.matrix(data.frame(lapply(d[bands], as.numeric), check.names = FALSE)) * 100
  if (any(!is.finite(x))) stop("Selected scans contain nonfinite reflectance.")

  d$institution <- sub("^(TAES|UAlberta)-.*$", "\\1", d$herbariumCode)
  d$institution[grepl("^SHARE-kit21_RBGE_", d$dataset_id)] <- "RBGE"
  fields_setup <- c("institution", "instrument_standard", "optic_standard", "dataset_id")
  key <- unique(d[fields_setup])
  key <- key[do.call(order, key), , drop = FALSE]
  setup_id <- function(a) do.call(paste, c(a[fields_setup], sep = " / "))
  setup <- match(setup_id(d), setup_id(key))
  key$label <- with(key, paste(institution, instrument_standard, optic_standard, sep = " / "))
  repeated <- duplicated(key$label) | duplicated(key$label, fromLast = TRUE)
  key$label[repeated] <- paste0(key$label[repeated], " [",
    sub("^SHARE-kit[0-9]+_[^_]+_", "", key$dataset_id[repeated], ignore.case = TRUE), "]")
  key$label <- make.unique(key$label)

  palettes <- list(
    "HR-1024i" = c("#164585", "#4698CF"),
    "NaturaSpec" = c("#175A33", "#61A75B"),
    "LabSpec Pro" = c("#943519", "#D97939"),
    "RS-3500" = "#6F4392",
    "NaturaSpec Ultra" = "#A23669"
  )
  key$color <- "#555555"
  key$line_type <- 1L
  for (model in unique(key$instrument_standard)) {
    ids <- which(key$instrument_standard == model)
    palette <- palettes[[model]]
    if (length(palette) == 1L) key$color[ids] <- palette
    if (length(palette) > 1L) key$color[ids] <- colorRampPalette(palette)(length(ids))
    key$line_type[ids] <- rep(c(1L, 2L, 4L, 5L, 6L), length.out = length(ids))
  }

  # Fix the same nine datasets across targets. Change these IDs if folders are renamed.
  primary <- c("SHARE-kit17_ICTB_RS-3500",
               "SHARE-kit16_ALF_LabSpec-Pro-contact-probe",
               "SHARE-kit1_HUH_HR-1024i", "SHARE-Kit24_MAINE_HR-1024i",
               "SHARE-kit11_TAES-HR1024i-LargeSpot",
               "SHARE-kit1_HUH_NaturaSpecUltra", "SHARE-kit1_HUH_NaturaSpec-24594C1",
               "SHARE-kit1_HUH_NaturaSpec-SN25394F6", "SHARE-kit14_MO_NaturaSpec")
  if (any(vapply(primary, function(id) sum(key$dataset_id == id), integer(1)) != 1L)) {
    stop("The nine primary dataset IDs must each match one setup. Check the primary list.")
  }
  primary_ids <- match(primary, key$dataset_id)
  primary_rows <- which(setup %in% primary_ids)
  for (target in targets) {
    missing <- setdiff(primary_ids, setup[primary_rows[d$targetClass[primary_rows] == target]])
    if (length(missing)) stop(target, " is missing from: ", paste(key$label[missing], collapse = ", "))
  }
  if (!all(paints %in% d$targetClass)) stop("The four-paint PCA requires pnt1 through pnt4.")

  if (is.null(output_dir)) {
    output_dir <- tempfile("presentation_figures_", tmpdir = dirname(master_csv))
  }
  if (file.exists(output_dir) || !dir.create(output_dir, recursive = TRUE)) {
    stop("Choose a new output directory: ", output_dir)
  }
  key$primary <- seq_len(nrow(key)) %in% primary_ids
  write.csv(key, file.path(output_dir, "setup_key.csv"), row.names = FALSE)
  write.csv(as.data.frame(table(setup = key$label[setup], target = d$targetClass)),
            file.path(output_dir, "scan_counts.csv"), row.names = FALSE)

  representative <- function(rows) {
    rows <- rows[order(d$sample_key[rows])]
    z <- x[rows, , drop = FALSE]
    median_spectrum <- apply(z, 2, median)
    rows[which.min(rowMeans(sweep(z, 2, median_spectrum)^2))]
  }

  save_figure <- function(stem, ids, draw, extra_label, extra_pch = NA_integer_,
                          extra_lty = 1L) {
    path <- file.path(output_dir, stem)
    two_columns <- length(ids) > 5L
    legend_labels <- c(key$label[ids], extra_label)
    # Wrap long labels using a fixed width so the two legend columns fit.
    legend_labels <- vapply(legend_labels, function(a) {
      paste(strwrap(a, width = if (two_columns) 49 else 90), collapse = "\n")
    }, character(1))
    legend_rows <- ceiling(length(legend_labels) / (1 + two_columns))
    max_lines <- max(lengths(strsplit(legend_labels, "\n", fixed = TRUE)))
    legend_height <- max(0.65, 0.19 * legend_rows * max_lines + 0.15)
    height <- 4.7 + legend_height
    render <- function(device) {
      device()
      on.exit(dev.off())
      layout(matrix(1:2, ncol = 1), heights = c(4.7, legend_height))
      par(mar = c(3.8, 4.4, 2.8, 1), mgp = c(2.45, 0.65, 0), las = 1, bty = "l")
      draw()
      par(mar = rep(0, 4))
      plot.new()
      legend("center", legend_labels, col = c(key$color[ids], rep("#252525", length(extra_label))),
             lty = c(key$line_type[ids], extra_lty), lwd = 2, bty = "n",
             pch = c(rep(NA_integer_, length(ids)), extra_pch),
             cex = 0.76, ncol = 1 + two_columns, y.intersp = max_lines)
    }
    render(function() pdf(paste0(path, ".pdf"), 9.4, height, useDingbats = FALSE))
    if (capabilities("cairo")) {
      render(function() png(paste0(path, ".png"), 9.4, height, units = "in",
                            res = 300, type = "cairo"))
    }
  }

  reflectance <- function(rows, stem, title) {
    if (!length(rows)) {
      warning("No scans for ", stem, call. = FALSE)
      return(invisible(NULL))
    }
    groups <- split(rows, setup[rows])
    ids <- as.integer(names(groups))
    reps <- vapply(groups, representative, integer(1))
    draw <- function() {
      plot(wavelengths, x[rows[1], ], type = "n", ylim = range(x[rows, ]),
           xlab = "Wavelength (nm)", ylab = "Reflectance (%)", main = title)
      grid(col = "grey90")
      for (id in ids) {
        g <- groups[[as.character(id)]]
        matlines(wavelengths, t(x[g, , drop = FALSE]), lty = key$line_type[id],
                 col = adjustcolor(key$color[id], alpha.f = 0.20), lwd = 0.65)
      }
      for (i in seq_along(ids)) {
        lines(wavelengths, x[reps[i], ], col = key$color[ids[i]], lwd = 2.5,
              lty = key$line_type[ids[i]])
      }
    }
    save_figure(stem, ids, draw, "Bold: scan closest to setup median")
    write.csv(d[reps, fields], file.path(output_dir, paste0(stem, "_representatives.csv")),
              row.names = FALSE)
  }

  reflectance(which(d$targetClass == "pnt2"), "00_pnt2_all_setups", "PNT2 | All setups")
  for (i in seq_along(targets)) {
    target <- targets[i]
    rows <- primary_rows[d$targetClass[primary_rows] == target]
    reflectance(rows, sprintf("%02d_%s_primary", i, target),
                paste(toupper(target), "| Nine primary setups"))

    groups <- split(rows, setup[rows])
    ids <- as.integer(names(groups))
    means <- vapply(groups, function(g) colMeans(x[g, , drop = FALSE]), numeric(length(bands)))
    within_var <- vapply(groups, function(g) {
      colMeans(sweep(x[g, , drop = FALSE], 2, colMeans(x[g, , drop = FALSE]))^2)
    }, numeric(length(bands)))
    # Empirical SDs with each setup given equal total weight.
    total <- sqrt(rowMeans(within_var) + rowMeans((means - rowMeans(means))^2))
    within <- sqrt(within_var)
    within[, lengths(groups) < 2L] <- NA_real_
    stem <- sprintf("%02d_%s_primary_sd", i + 2L, target)
    save_figure(stem, ids, function() {
      plot(wavelengths, total, type = "n", ylim = range(c(0, total, within), na.rm = TRUE),
           xlab = "Wavelength (nm)", ylab = "Reflectance SD (percentage points)",
           main = paste(toupper(target), "| Across and within setups"))
      grid(col = "grey90")
      matlines(wavelengths, within, col = key$color[ids], lty = key$line_type[ids], lwd = 1.7)
      lines(wavelengths, total, lty = 3, lwd = 2.5, col = "#252525")
    }, "Overall SD (equal setup weights)", extra_lty = 3L)
    colnames(within) <- key$label[ids]
    write.csv(data.frame(wavelength_nm = wavelengths, overall_sd_pp = total, within,
                         check.names = FALSE),
              file.path(output_dir, paste0(stem, ".csv")), row.names = FALSE)
  }

  for (model in c("HR-1024i", "NaturaSpec")) {
    model_key <- key[key$instrument_standard == model, , drop = FALSE]
    optics_by_site <- tapply(model_key$optic_standard, model_key$institution,
                            function(a) length(unique(a)))
    sites <- names(optics_by_site)[optics_by_site > 1L]
    for (target in targets) {
      rows <- which(d$instrument_standard == model & d$institution %in% sites &
                      d$targetClass == target)
      reflectance(rows, paste("optics", tolower(model), target, sep = "_"),
                  paste(toupper(target), "|", model, "optic configurations"))
    }
  }

  pca_figures <- function(rows, pairs, stem, title, show_targets) {
    groups <- split(rows, interaction(setup[rows], d$targetClass[rows], drop = TRUE))
    reps <- vapply(groups, representative, integer(1))
    ids <- sort(unique(setup[rows]))
    pc <- prcomp(x[rows, , drop = FALSE], center = TRUE, scale. = FALSE,
                 rank. = max(pairs))
    if (!any(pc$sdev > 0)) stop("PCA needs nonzero spectral variance.")
    variance <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    usable <- min(ncol(pc$x), sum(pc$sdev > pc$sdev[1] * sqrt(.Machine$double.eps)))
    write.csv(data.frame(d[rows, fields], representative = rows %in% reps, pc$x),
              file.path(output_dir, paste0(stem, "_scores.csv")), row.names = FALSE)
    write.csv(data.frame(PC = seq_along(variance), variance_percent = variance),
              file.path(output_dir, paste0(stem, "_variance.csv")), row.names = FALSE)
    symbols <- setNames(c(21L, 24L, 22L, 23L), paints)
    pch <- if (show_targets) unname(symbols[d$targetClass[rows]]) else rep(21L, length(rows))
    highlight <- match(reps, rows)
    for (first in pairs) {
      axes <- c(first, first + 1L)
      if (max(axes) > usable) {
        warning(stem, " has insufficient rank for PC", axes[2], call. = FALSE)
        next
      }
      xy <- pc$x[, axes, drop = FALSE]
      axis_labels <- sprintf("PC%d (%.1f%%)", axes, variance[axes])
      draw <- function() {
        plot(xy, type = "n", main = title, xlab = axis_labels[1], ylab = axis_labels[2])
        grid(col = "grey90")
        points(xy, pch = pch, bg = adjustcolor(key$color[setup[rows]], alpha.f = 0.28),
               col = adjustcolor(key$color[setup[rows]], alpha.f = 0.45), cex = 0.9)
        points(xy[highlight, , drop = FALSE], pch = pch[highlight],
               bg = key$color[setup[reps]], col = "#252525", cex = 1.45, lwd = 1.4)
      }
      extra <- c(if (show_targets) toupper(paints), "Large outlined: representative scan")
      save_figure(sprintf("%s_PC%02d_PC%02d", stem, axes[1], axes[2]), ids, draw,
                  extra, c(if (show_targets) unname(symbols), 21L),
                  rep(0L, length(extra)))
    }
  }

  pca_figures(which(d$targetClass %in% paints), 1L, "05_all_paints_pca",
              "PNT1-PNT4 | All setups", TRUE)
  pca_figures(primary_rows[d$targetClass[primary_rows] == "pnt2"], seq(1L, 9L, 2L),
              "06_pnt2_primary_pca", "PNT2 | Nine primary setups", FALSE)
  message("Presentation figures: ", normalizePath(output_dir))
  invisible(normalizePath(output_dir))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1L || length(args) > 2L) {
    stop("Usage: Rscript analyses/old_scripts/07_figs_presentation.R MASTER.csv [OUTPUT_DIR]")
  }
  presentation_figures(args[1], if (length(args) == 2L) args[2] else NULL)
}
