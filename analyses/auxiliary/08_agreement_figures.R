# Run from the repository root. The style CSV is created on the first run.
# Generate repeatability, coverage, optic, and cross-setup agreement outputs.
agreement_figures <- function(master_csv,
                              style_csv = "analyses/config/agreement_figure_styles.csv",
                              output_dir = tempfile("agreement_figures_", tmpdir = dirname(master_csv)),
                              optics_materials = NULL,
                              vector_normalize = FALSE, primary_ids = NULL) {
  # Load and validate the shared wavelength grid, metadata and reflectance scale.
  wl <- seq(400, 2400, 5)
  bands <- as.character(wl)
  d <- read.csv(master_csv, check.names = FALSE, colClasses = "character")
  cols <- c("dataset_id", "kitNumber", "targetClass", "instrument_standard", "optic_standard",
            "herbariumCode", "configurationId")
  if (!nrow(d) || anyDuplicated(names(d)) || !all(c(cols, bands) %in% names(d))) {
    stop("Choose the Step 06 reflectance master CSV with complete metadata and 401 bands.")
  }
  d[cols] <- lapply(d[cols], trimws)
  if (anyNA(d[cols]) || any(unlist(d[cols]) == "")) stop("Required setup metadata is incomplete.")
  flagged <- if ("vector_normalized" %in% names(d)) {
    toupper(trimws(d$vector_normalized))
  } else rep("FALSE", nrow(d))
  if (!all(flagged %in% c("TRUE", "FALSE")) || length(unique(flagged)) != 1L) {
    stop("Use a master CSV with a consistent vector_normalized flag.")
  }
  normalized <- isTRUE(vector_normalize) || all(flagged == "TRUE")
  x <- as.matrix(data.frame(lapply(d[bands], as.numeric), check.names = FALSE))
  if (any(!is.finite(x))) stop("Nonfinite spectral values in master CSV.")
  if (normalized) {
    norm <- sqrt(rowSums(x^2))
    if (any(!is.finite(norm) | norm <= 0)) stop("Vector normalization requires positive finite norms.")
    if (all(flagged == "TRUE") && any(abs(norm - 1) > 1e-6)) {
      stop("The normalized master CSV contains spectra with non-unit L2 norms.")
    }
    x <- sweep(x, 1, norm, "/")
  } else x <- 100 * x
  spectral_axis <- if (normalized) "Vector-normalized reflectance" else "Reflectance (%)"
  error_label <- if (normalized) "RMSE (unit-vector scale)" else "pRMSE"
  # Keep existing reflectance CSV names, and explicitly identify normalized units.
  write.csv <- function(x, ...) {
    if (normalized && is.data.frame(x)) {
      names(x) <- sub("_pp$", "_unit_vector", names(x))
      names(x) <- sub("pRMSE$", "rmse_unit_vector", names(x))
    }
    utils::write.csv(x, ...)
  }

  # Resolve instrument/optic styles and the primary machine comparisons.
  style_fields <- c("instrument_standard", "optic_standard")
  config <- function(a) do.call(paste, c(a[style_fields], sep = " / "))
  model <- d$instrument_standard
  if (is.null(primary_ids)) primary_ids <- c("FieldSpec4", "LabSpec-contactProbe",
                   paste0("Naturaspec-surface-", 1:4), "NaturaSpecUltra",
                   "RS3500", paste0("SVC-large-", 1:5))
  missing_primary <- setdiff(primary_ids, d$configurationId)
  if (length(missing_primary)) warning("Primary configuration IDs absent from master: ",
                                        paste(missing_primary, collapse = ", "), call. = FALSE)
  defaults <- unique(d[style_fields])
  defaults <- defaults[do.call(order, defaults), , drop = FALSE]
  defaults$color <- "#555555"
  defaults$line_type <- 1L
  defaults$line_width <- 0.65
  defaults$alpha <- 0.55
  palettes <- list("HR-1024i" = c("#174581", "#459CCF"),
                   "NaturaSpec" = c("#175B36", "#70A842"),
                   "LabSpec Pro" = c("#A23D19", "#D97838"),
                   "NaturaSpec Ultra" = "#A23669", "RS-3500" = "#694494")
  for (m in names(palettes)) {
    i <- which(defaults$instrument_standard == m)
    if (!length(i)) next
    defaults$color[i] <- if (length(i) == 1L) palettes[[m]][1] else
      colorRampPalette(palettes[[m]])(length(i))
    defaults$line_type[i] <- rep(c(1L, 2L, 4L, 5L, 6L), length.out = length(i))
  }
  if (!file.exists(style_csv)) {
    dir.create(dirname(style_csv), recursive = TRUE, showWarnings = FALSE)
    write.csv(defaults, style_csv, row.names = FALSE)
  }
  style <- read.csv(style_csv, colClasses = "character")
  if (!all(names(defaults) %in% names(style)) || anyDuplicated(config(style))) {
    stop("Style CSV must have one row per instrument and optic, with all original columns.")
  }
  idx <- match(config(defaults), config(style))
  if (anyNA(idx)) {
    added <- defaults[is.na(idx), , drop = FALSE]
    # Keep any extra columns in the existing style table.
    for (field in setdiff(names(style), names(added))) added[[field]] <- ""
    style <- rbind(style, added[names(style)])
    idx <- match(config(defaults), config(style))
    write.csv(style, style_csv, row.names = FALSE)
    message("Added figure styles for: ", paste(config(added), collapse = ", "))
  }
  style <- style[idx, , drop = FALSE]
  for (f in c("line_width", "line_type", "alpha")) style[[f]] <- as.numeric(style[[f]])
  if (anyNA(style[c("line_width", "line_type", "alpha")]) ||
      any(!is.finite(style$line_width) | style$line_width <= 0) ||
      any(!style$line_type %in% 1:6) || any(style$alpha < 0 | style$alpha > 1)) {
    stop("Style requires positive finite widths, line types 1–6, and alpha from 0 to 1.")
  }
  col2rgb(style$color)
  d$style <- match(config(d), config(style))

  # Dataset and kit keep replicate groups intact. Numeric indices are public labels.
  keys <- unique(d[c("dataset_id", "kitNumber", style_fields, "configurationId")])
  keys <- keys[order(keys$configurationId, keys$dataset_id, keys$kitNumber,
                     keys$optic_standard), , drop = FALSE]
  setup_key <- function(a) do.call(paste, c(a[names(keys)[1:5]], sep = " / "))
  d$setup <- match(setup_key(d), setup_key(keys))
  keys$setup <- seq_len(nrow(keys))
  multi <- duplicated(keys$configurationId) | duplicated(keys$configurationId, fromLast = TRUE)
  keys$label <- keys$configurationId
  keys$label[multi] <- sprintf("%s [%d]", keys$configurationId[multi],
                               ave(keys$setup, keys$configurationId, FUN = seq_along)[multi])
  institution_lookup <- unique(d[c("configurationId", "dataset_id", "kitNumber", "herbariumCode")])
  keys$institution <- institution_lookup$herbariumCode[match(
    paste(keys$configurationId, keys$dataset_id, keys$kitNumber),
    paste(institution_lookup$configurationId, institution_lookup$dataset_id, institution_lookup$kitNumber))]
  materials <- if (exists("agreement_material_order", mode = "function")) {
    agreement_material_order(d$targetClass)
  } else sort(unique(d$targetClass))
  if (nrow(keys) < 2L) stop("Agreement figures require at least two setups.")
  if (!dir.create(output_dir, recursive = TRUE)) stop("Choose a new output directory.")
  write.csv(keys, file.path(output_dir, "08_setup_key_private.csv"), row.names = FALSE)
  counts <- table(factor(d$setup, levels = keys$setup), factor(d$targetClass, levels = materials))
  write.csv(data.frame(setup = keys$label, unclass(counts), check.names = FALSE),
            file.path(output_dir, "08_scan_counts.csv"), row.names = FALSE)

  save_plot <- function(stem, draw, width = 9.4, height = 5.7) {
    render <- function(device) {
      device()
      on.exit(dev.off())
      par(mar = c(4.1, 4.7, 2.7, 0.9), las = 1, bty = "l", mgp = c(2.7, 0.7, 0))
      par(oma = c(0, 0, 2.2, 0))
      draw()
      if (exists("agreement_question", mode = "function")) {
        mtext(agreement_question(8), side = 3, outer = TRUE, line = 1.5, font = 2)
      }
    }
    path <- file.path(output_dir, stem)
    render(function() pdf(paste0(path, ".pdf"), width, height, useDingbats = FALSE))
    if (capabilities("cairo")) {
      render(function() png(paste0(path, ".png"), width, height, units = "in",
                            res = 300, type = "cairo"))
    }
  }

  if (is.null(optics_materials)) optics_materials <- materials
  if (!length(optics_materials) || !all(optics_materials %in% materials)) {
    stop("optics_materials must contain targetClass values present in the master CSV.")
  }
  optic_label <- d$configurationId
  # Estimate repeat-scan variance within each dataset and kit, then pool
  # residual sums of squares across those groups for the configuration.
  configurations <- sort(unique(optic_label))
  repeatability <- matrix(NA_real_, length(configurations), length(materials),
                          dimnames = list(configurations, materials))
  scan_n <- group_n <- residual_df <- matrix(0L, nrow(repeatability), ncol(repeatability))
  for (j in seq_along(configurations)) {
    for (k in seq_along(materials)) {
      rows <- which(optic_label == configurations[j] & d$targetClass == materials[k])
      groups <- split(rows, d$setup[rows])
      groups <- groups[lengths(groups) >= 2L]
      df <- sum(lengths(groups) - 1L)
      if (!df) next
      ss <- sum(vapply(groups, function(g) {
        z <- x[g, , drop = FALSE]
        sum(sweep(z, 2, colMeans(z))^2)
      }, numeric(1)))
      repeatability[j, k] <- sqrt(ss / (df * length(wl)))
      scan_n[j, k] <- sum(lengths(groups))
      group_n[j, k] <- length(groups)
      residual_df[j, k] <- df
    }
  }
  write.csv(data.frame(
    configuration = rep(configurations, times = length(materials)),
    material = rep(materials, each = length(configurations)),
    rms_within_scan_sd_pp = as.vector(repeatability),
    n_repeat_scans = as.vector(scan_n), n_repeat_groups = as.vector(group_n),
    residual_df = as.vector(residual_df)),
    file.path(output_dir, "08_material_repeatability.csv"), row.names = FALSE)

  typical <- apply(repeatability, 2, median, na.rm = TRUE)
  coverage <- colSums(is.finite(repeatability))
  order_material <- if (exists("agreement_material_order", mode = "function")) {
    seq_along(materials)
  } else order(typical, -coverage, materials, na.last = TRUE)
  write.csv(data.frame(material = materials[order_material],
    median_rms_sd_pp = typical[order_material],
    n_configurations = coverage[order_material], total_configurations = length(configurations)),
    file.path(output_dir, "08_material_repeatability_ranking.csv"), row.names = FALSE)
  if (any(is.finite(repeatability))) {
    save_plot("08_material_repeatability", function() {
      par(mar = c(6, 20, 3.8, 1.1))
      z <- repeatability[rev(seq_along(configurations)), order_material, drop = FALSE]
      nr <- nrow(z)
      nc <- ncol(z)
      pal <- colorRampPalette(c("#EDF8F4", "#A5D6C4", "#217D75", "#123752"))(48)
      limit <- max(0.01, max(z, na.rm = TRUE))
      plot.new()
      plot.window(xlim = c(0.5, nc + 0.5), ylim = c(0.5, nr + 0.5),
                  xaxs = "i", yaxs = "i")
      for (k in seq_len(nc)) {
        valid <- is.finite(z[, k])
        fraction <- z[valid, k] / limit
        fill <- rep("#E9E9E9", nr)
        fill[valid] <- pal[1L + floor(fraction * (length(pal) - 1L))]
        rect(k - 0.5, seq_len(nr) - 0.5, k + 0.5, seq_len(nr) + 0.5,
             col = fill, border = "white")
        text(k, seq_len(nr)[valid], formatC(z[valid, k], digits = 2, format = "f"),
             col = ifelse(fraction > 0.65, "white", "#17352F"), cex = 0.68)
      }
      axis(1, seq_len(nc), materials[order_material], las = 2, tick = FALSE, cex.axis = 0.75)
      axis(2, seq_len(nr), rev(configurations), las = 2, tick = FALSE, cex.axis = 0.72)
      title("Which materials give the most consistent repeat scans?")
      mtext(paste("RMS within-configuration SD",
                  if (normalized) "(unit-vector scale)." else "(reflectance pp).",
                  "Gray = insufficient repeats."),
            side = 3, line = 0.35, cex = 0.82)
    }, width = max(11, 4.5 + 0.45 * length(materials)),
       height = max(6, 2 + 0.27 * length(configurations)))
  }

  wr <- function(optic) grepl("white[ -]*ref|(^|[^[:alnum:]])WR(correction|[^[:alnum:]]|$)",
                              optic, ignore.case = TRUE)
  relative_sd <- function(z) {
    mu <- colMeans(z)
    cv <- rep(NA_real_, ncol(z))
    valid <- mu > sqrt(.Machine$double.eps) * max(abs(mu))
    if (any(valid)) cv[valid] <- 100 * apply(z[, valid, drop = FALSE], 2, sd) / mu[valid]
    cv
  }
  optics_models <- list(NaturaSpec = c("NaturaSpec", "NaturaSpec Ultra"), SVC = "HR-1024i")
  for (family in names(optics_models)) {
    rows <- which(model %in% optics_models[[family]] & d$targetClass %in% optics_materials)
    if (!length(rows)) {
      warning("No selected scans for ", family, call. = FALSE)
      next
    }
    labels <- sort(unique(optic_label[rows]))
    group <- match(optic_label, labels)
    colors <- setNames(grDevices::hcl.colors(length(labels), "Dark 3"), labels)
    first <- rows[match(labels, optic_label[rows])]
    group_style <- style[d$style[first], , drop = FALSE]
    targets <- materials[materials %in% optics_materials & materials %in% d$targetClass[rows]]
    ncol_plot <- min(3L, length(targets))
    nrow_plot <- ceiling(length(targets) / ncol_plot)
    legend_cols <- if (length(targets) == 1L) 2L else 3L
    legend_height <- max(0.65, 0.29 * ceiling(length(labels) / legend_cols) + 0.35)
    figure_width <- max(10.5, 4.6 * ncol_plot)
    figures <- matrix(seq_len(nrow_plot * ncol_plot), ncol = ncol_plot, byrow = TRUE)
    figures[figures > length(targets)] <- 0L
    figures <- rbind(figures, rep(length(targets) + 1L, ncol_plot))
    relative <- cross_optic <- list()
    for (target in targets) {
      selected <- rows[d$targetClass[rows] == target]
      by_setup <- split(selected, d$setup[selected])
      for (idx in by_setup[lengths(by_setup) >= 2L]) {
        relative[[length(relative) + 1L]] <- data.frame(
          material = target, setup = keys$label[d$setup[idx[1]]],
          configurationId = optic_label[idx[1]], wavelength_nm = wl,
          relative_sd_pct = relative_sd(x[idx, , drop = FALSE]))
      }
      for (instrument in optics_models[[family]]) {
        eligible <- selected[model[selected] == instrument & !wr(d$optic_standard[selected])]
        by_optic <- split(eligible, d$optic_standard[eligible])
        if (length(by_optic) < 2L) next
        optic_means <- vapply(by_optic, function(idx) {
          by_config <- split(idx, optic_label[idx])
          config_means <- vapply(by_config, function(g) {
            means <- vapply(split(g, d$setup[g]), function(j) colMeans(x[j, , drop = FALSE]),
                            numeric(length(wl)))
            rowMeans(means)
          }, numeric(length(wl)))
          rowMeans(config_means)
        }, numeric(length(wl)))
        cross_optic[[length(cross_optic) + 1L]] <- data.frame(
          material = target, instrument_standard = instrument, n_optics = length(by_optic),
          wavelength_nm = wl, relative_sd_pct = relative_sd(t(optic_means)))
      }
    }
    cross_optic <- if (length(cross_optic)) do.call(rbind, cross_optic) else
      data.frame(material = character(), instrument_standard = character(), n_optics = integer(),
                 wavelength_nm = numeric(), relative_sd_pct = numeric())
    cross_models <- unique(cross_optic$instrument_standard)
    cross_lty <- setNames(seq_along(cross_models), cross_models)
    relative <- if (length(relative)) do.call(rbind, relative) else
      data.frame(material = character(), setup = character(), configurationId = character(),
                 wavelength_nm = numeric(), relative_sd_pct = numeric())
    stem <- paste0("08_optics_", tolower(family))
    write.csv(relative, file.path(output_dir, paste0(stem, "_relative_sd.csv")), row.names = FALSE)
    write.csv(cross_optic, file.path(output_dir, paste0(stem, "_cross_optic_sd.csv")),
              row.names = FALSE)
    for (show_sd in c(FALSE, TRUE)) {
      extra <- if (show_sd) cross_models else character()
      legend_size <- legend_height + if (length(extra)) 0.32 else 0
      save_plot(paste0(stem, if (show_sd) "_relative_sd" else ""), function() {
        layout(figures, heights = c(rep(2.75, nrow_plot), legend_size))
        par(oma = c(0, 0, 3.2, 0))
        for (target in targets) {
          selected <- rows[d$targetClass[rows] == target]
          rsd <- relative[relative$material == target, , drop = FALSE]
          between <- cross_optic[cross_optic$material == target, , drop = FALSE]
          limits <- if (show_sd) range(c(0, 0.01, rsd$relative_sd_pct, between$relative_sd_pct),
                                        finite = TRUE) else
            range(x[selected, , drop = FALSE])
          par(mar = c(3.6, 4.1, 2.0, 0.8))
          plot(wl, rep(NA_real_, length(wl)), type = "n", ylim = limits,
               main = toupper(target), xlab = "Wavelength (nm)",
               ylab = if (show_sd) "Relative SD (%)" else spectral_axis)
          grid(col = "grey90")
          if (show_sd) {
            for (z in split(rsd, rsd$setup)) {
              g <- match(z$configurationId[1], labels)
              lines(z$wavelength_nm, z$relative_sd_pct, col = colors[g],
                    lty = group_style$line_type[g], lwd = group_style$line_width[g])
            }
            for (z in split(between, between$instrument_standard)) {
              lines(z$wavelength_nm, z$relative_sd_pct, col = "#202020", lwd = 2.5,
                    lty = cross_lty[z$instrument_standard[1]])
            }
            if (!any(is.finite(c(rsd$relative_sd_pct, between$relative_sd_pct)))) {
              text(mean(wl), mean(limits), "No eligible SD estimates")
            }
          } else for (g in sort(unique(group[selected]))) {
            scans <- selected[group[selected] == g]
            matlines(wl, t(x[scans, , drop = FALSE]), lty = group_style$line_type[g],
                     lwd = group_style$line_width[g],
                     col = adjustcolor(colors[g], group_style$alpha[g]))
          }
        }
        mtext(paste(family, if (show_sd) "within- and across-optic relative SD" else "optic configurations",
                    if (normalized) "(vector normalized)" else "(reflectance)"),
              outer = TRUE, side = 3, line = 0.45, font = 2)
        par(mar = rep(0, 4))
        plot.new()
        legend("center", c(if (length(extra)) paste("Across optics:", extra), labels),
               col = c(rep("#202020", length(extra)), colors),
               lty = c(cross_lty[extra], group_style$line_type),
               lwd = c(rep(2.5, length(extra)), group_style$line_width),
               ncol = legend_cols, cex = 0.72, bty = "n")
      }, width = figure_width, height = 2.75 * nrow_plot + legend_size + 0.65)
    }
  }

  save_plot("08_scan_coverage", function() {
    par(mar = c(6, 21, 3, 1))
    nr <- nrow(counts)
    nc <- ncol(counts)
    image(seq_len(nc), seq_len(nr), t((counts > 0)[nr:1, , drop = FALSE]) * 1,
          zlim = c(0, 1), col = c("#ECEFF0", "#C7E3DA"), axes = FALSE,
          xlab = "", ylab = "", main = "Scan coverage by setup and material")
    axis(1, seq_len(nc), materials, las = 2, tick = FALSE, cex.axis = 0.75)
    axis(2, seq_len(nr), rev(keys$label), las = 2, tick = FALSE, cex.axis = 0.7)
    for (j in seq_len(nc)) text(j, seq_len(nr), counts[nr:1, j], cex = 0.65)
  }, width = max(10, 4 + 0.43 * length(materials)), height = max(6, 2 + 0.24 * nrow(keys)))

  # Calculate cross-scan error and signed bias for same-material setup pairs.
  records <- list()
  curves <- list()
  regions <- list(full = rep(TRUE, length(wl)), VIS = wl < 700,
                  NIR = wl >= 700 & wl < 1000, SWIR = wl >= 1000)
  for (i in seq_along(materials)) {
    material <- materials[i]
    rows <- which(d$targetClass == material)
    present <- sort(unique(d$style[rows]))
    stem <- sprintf("08_reflectance_%02d_%s", i, gsub("[^a-zA-Z0-9_-]", "_", material))
    save_plot(stem, function() {
      layout(matrix(1:2, ncol = 1), heights = c(4.5, 1.6))
      plot(wl, x[rows[1], ], type = "n", ylim = range(x[rows, ]),
           main = paste(toupper(material), "| Individual reflectance scans"),
           xlab = "Wavelength (nm)", ylab = spectral_axis)
      grid(col = "grey90")
      for (g in present) {
        scans <- rows[d$style[rows] == g]
        matlines(wl, t(x[scans, , drop = FALSE]), lty = style$line_type[g],
                 lwd = style$line_width[g], col = adjustcolor(style$color[g], style$alpha[g]))
      }
      par(mar = rep(0, 4))
      plot.new()
      legend("center", config(style)[present], ncol = 2, bty = "n", cex = 0.76,
             col = style$color[present], lty = style$line_type[present],
             lwd = style$line_width[present])
    }, height = max(6.1, 4.5 + 0.25 * ceiling(length(present) / 2)))

    scans <- split(rows, d$setup[rows])
    if (length(scans) < 2L) next
    means <- lapply(scans, function(g) colMeans(x[g, , drop = FALSE]))
    # Empirical variance gives the exact RMS over every cross-setup scan combination.
    variances <- Map(function(g, mu) colMeans(sweep(x[g, , drop = FALSE], 2, mu)^2), scans, means)
    for (pair in combn(seq_along(scans), 2L, simplify = FALSE)) {
      a <- pair[1]
      b <- pair[2]
      ids <- as.integer(names(scans)[pair])
      na <- length(scans[[a]])
      nb <- length(scans[[b]])
      delta <- means[[b]] - means[[a]]
      empirical_noise <- variances[[a]] + variances[[b]]
      curves[[length(curves) + 1L]] <- data.frame(
        material = material, setup_a = keys$label[ids[1]], setup_b = keys$label[ids[2]],
        wavelength_nm = wl, bias_b_minus_a_pp = delta,
        cross_scan_pRMSE = sqrt(empirical_noise + delta^2))
      for (region in names(regions)) {
        use <- regions[[region]]
        ma <- means[[a]][use]
        mb <- means[[b]][use]
        norms <- sqrt(c(sum(ma^2), sum(mb^2)))
        cosine <- if (all(norms > 0)) sum(ma * mb) / prod(norms) else NA_real_
        repeat_rmse <- if (na > 1L && nb > 1L) {
          sqrt(mean(variances[[a]][use] * na / (na - 1L) +
                    variances[[b]][use] * nb / (nb - 1L)))
        } else NA_real_
        records[[length(records) + 1L]] <- data.frame(
          material = material, region = region, setup_a = keys$label[ids[1]],
          setup_b = keys$label[ids[2]], n_a = na, n_b = nb,
          configuration_a = keys$configurationId[ids[1]], configuration_b = keys$configurationId[ids[2]],
          model_a = keys$instrument_standard[ids[1]], model_b = keys$instrument_standard[ids[2]],
          optic_a = keys$optic_standard[ids[1]], optic_b = keys$optic_standard[ids[2]],
          pair_type = if (model[scans[[a]][1]] == model[scans[[b]][1]]) "Same model" else "Different models",
          bias_b_minus_a_pp = mean(delta[use]), mean_abs_bias_pp = mean(abs(delta[use])),
          cross_scan_pRMSE = sqrt(mean(empirical_noise[use] + delta[use]^2)),
          repeat_only_pRMSE = repeat_rmse,
          magnitude_fold_difference = if (all(norms > 0)) max(norms) / min(norms) else NA_real_,
          spectral_angle_deg = acos(pmax(-1, pmin(1, cosine))) * 180 / pi)
      }
    }
  }
  if (!length(records)) stop("No material was measured by two or more setups.")
  # Export pairwise metrics and their detailed wavelength curves.
  metrics <- do.call(rbind, records)
  write.csv(metrics, file.path(output_dir, "08_pairwise_agreement.csv"), row.names = FALSE)
  write.csv(do.call(rbind, curves), file.path(output_dir, "08_pairwise_wavelength_curves.csv"),
            row.names = FALSE)
  full <- metrics[metrics$region == "full", ]
  colors <- c("Same model" = "#176F68", "Different models" = "#674390")
  scatter <- function(xx, yy, xlab, ylab, diagonal = FALSE) {
    keep <- is.finite(xx) & is.finite(yy)
    if (!any(keep)) {
      plot.new()
      text(0.5, 0.5, "No comparisons with sufficient data")
      return(invisible(NULL))
    }
    lim <- c(0, max(c(xx[keep], yy[keep], 0.01)))
    plot(xx[keep], yy[keep], type = "n", xlab = xlab, ylab = ylab,
         xlim = if (diagonal) lim else c(1, max(xx[keep], 1.01)),
         ylim = if (diagonal) lim else c(0, max(yy[keep], 0.01)), asp = if (diagonal) 1 else NA)
    grid(col = "grey90")
    if (diagonal) abline(0, 1, lty = 2, col = "grey35")
    points(xx[keep], yy[keep], pch = 19, cex = 0.72,
           col = adjustcolor(colors[full$pair_type[keep]], 0.42))
    legend("topleft", names(colors), col = colors, pch = 19, bty = "n", cex = 0.8)
    title(sub = sprintf("%d setup-pair × material comparisons", sum(keep)), line = 3.4, cex.sub = 0.8)
  }
  model_pair <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = " / ")
  agreement <- full
  primary <- agreement[agreement$configuration_a %in% primary_ids &
                    agreement$configuration_b %in% primary_ids &
                    agreement$configuration_a != agreement$configuration_b, ]
  # Use the same model-pair key for both within-model and cross-model fits.
  primary$comparison <- model_pair(primary$model_a, primary$model_b)

  optics <- agreement[agreement$model_a == agreement$model_b &
                        agreement$configuration_a != agreement$configuration_b, ]
  optics$comparison <- ifelse(optics$optic_a == optics$optic_b, "Same optic",
    paste(optics$model_a, model_pair(optics$optic_a, optics$optic_b), sep = ": "))

  # If an ID spans multiple datasets or kits, give its eligible setup pairs
  # equal weight in mean squared error, then take the square root.
  collapse_pairs <- function(a) {
    a <- a[is.finite(a$repeat_only_pRMSE) & is.finite(a$cross_scan_pRMSE), ]
    if (!nrow(a)) return(a[c("configuration_a", "configuration_b", "material",
                             "comparison", "repeat_only_pRMSE", "cross_scan_pRMSE")])
    keys <- c("configuration_a", "configuration_b", "material", "comparison")
    group <- do.call(interaction, c(a[keys], list(drop = TRUE)))
    do.call(rbind, lapply(split(a, group), function(z) {
      out <- z[1, keys]
      out$repeat_only_pRMSE <- sqrt(mean(z$repeat_only_pRMSE^2))
      out$cross_scan_pRMSE <- sqrt(mean(z$cross_scan_pRMSE^2))
      out$n_setup_pairs <- nrow(z)
      out
    }))
  }
  primary <- collapse_pairs(primary)
  optics <- collapse_pairs(optics)
  y_max <- max(c(primary$cross_scan_pRMSE, optics$cross_scan_pRMSE, 0.01))
  plot_agreement <- function(a, stem, heading, legend_title, reference) {
    x_max <- max(c(a$repeat_only_pRMSE, 1e-6), na.rm = TRUE)
    write.csv(a, file.path(output_dir, paste0(stem, ".csv")), row.names = FALSE)
    groups <- sort(unique(a$comparison))
    colors <- setNames(grDevices::hcl.colors(max(1, length(groups)), "Dark 3")[seq_along(groups)], groups)
    if ("Same optic" %in% groups) colors["Same optic"] <- "#252525"
    fits <- setNames(lapply(groups, function(g) {
      z <- a[a$comparison == g, , drop = FALSE]
      if (nrow(z) < 3L || length(unique(z$repeat_only_pRMSE)) < 2L) return(NULL)
      list(fit = lm(cross_scan_pRMSE ~ repeat_only_pRMSE, data = z),
           range = range(z$repeat_only_pRMSE))
    }), groups)
    predict_at <- function(fit, x) predict(fit$fit, data.frame(repeat_only_pRMSE = x))
    tagged <- list()
    for (g in setdiff(groups, reference)) {
      fit <- fits[[g]]
      if (is.null(fit)) next
      span <- fit$range
      if (reference == "Same optic") {
        baseline <- fits[[reference]]
        if (is.null(baseline)) next
        span <- c(max(span[1], baseline$range[1]), min(span[2], baseline$range[2]))
        if (span[1] > span[2]) next
      }
      xy <- predict_at(fit, span)
      yy <- if (reference == "Same optic") predict_at(baseline, span) else span
      above <- which(xy > yy & xy >= 0)
      if (length(above)) {
        j <- above[which.max((xy - yy)[above])]
        tagged[[g]] <- c(span[j], xy[j])
      }
    }
    tags <- setNames(seq_along(tagged), names(tagged))
    save_plot(stem, function() {
      layout(matrix(c(1L, 2L), nrow = 1), widths = c(6.5, 4.5))
      par(oma = c(1.4, 0, 2.2, 0), mar = c(4.4, 4.9, 3, 0.5))
      plot(NA_real_, NA_real_, type = "n", xlim = c(0, x_max * 1.04),
           ylim = c(0, y_max * 1.04), xaxs = "i", yaxs = "i",
           main = paste0(heading, if (normalized) " (VN)" else ""),
           xlab = paste("Expected", error_label, "from repeatability"),
           ylab = paste("Observed cross-configuration", error_label))
      grid(col = "grey90")
      abline(0, 1, lty = 2, col = "grey35")
      if (nrow(a)) {
        points(a$repeat_only_pRMSE, a$cross_scan_pRMSE, pch = 19, cex = 0.75,
               col = adjustcolor(colors[a$comparison], 0.32))
        for (group in groups) {
          z <- a[a$comparison == group, , drop = FALSE]
          fit <- fits[[group]]
          if (!is.null(fit)) {
            lines(fit$range, predict_at(fit, fit$range), col = colors[group],
                  lwd = if (group == reference) 3 else 2)
          } else {
            points(median(z$repeat_only_pRMSE), median(z$cross_scan_pRMSE),
                   pch = 23, bg = colors[group], col = colors[group], cex = 1.2)
          }
        }
      } else {
        text(x_max / 2, y_max / 2, "No eligible comparisons")
      }
      if (length(tagged)) {
        positions <- do.call(rbind, tagged)
        # Put labels in a compact right-side stack, linked to the fitted lines.
        order_y <- order(positions[, 2])
        label_y <- positions[order_y, 2]
        for (i in seq_along(label_y)[-1]) {
          label_y[i] <- max(label_y[i], label_y[i - 1] + 0.04 * y_max)
        }
        label_y <- label_y - max(0, max(label_y) - 0.99 * y_max)
        segments(positions[order_y, 1], positions[order_y, 2], x_max * 0.96, label_y,
                 col = adjustcolor(colors[names(tagged)[order_y]], 0.55))
        text(rep(x_max * 0.99, length(order_y)), label_y, tags[order_y],
             col = colors[names(tagged)[order_y]], cex = 0.78, font = 2)
      }
      par(mar = rep(0, 4))
      plot.new()
      labels <- groups
      tagged_group <- groups %in% names(tags)
      labels[tagged_group] <- paste0("[", tags[groups[tagged_group]], "] ", labels[tagged_group])
      labels <- vapply(labels, function(g) paste(strwrap(g, 46), collapse = "\n"), character(1))
      legend("left", c(labels, "Same-machine repeatability (1:1)"),
             title = legend_title, col = c(colors[groups], "grey35"),
             lty = c(rep(1L, length(groups)), 2L), lwd = 2, bty = "n", cex = 0.67,
             y.intersp = 1.08)
      mtext("Each dot is one configuration pair for one material across all 401 bands. Lower observed RMSE means closer agreement.",
            side = 1, outer = TRUE, line = 0.2, cex = 0.73)
    }, width = 11, height = max(6, 0.35 * length(groups) + 1.3))
  }
  plot_agreement(primary, "08a_primary_instrument_agreement",
                 "Primary instrument configurations", "Instrument comparison (most common optic)",
                 "Same-machine repeatability")
  plot_agreement(optics, "08b_within_model_optic_agreement",
                 "Optic agreement within a model", "Optic comparison", "Same optic")
  save_plot("08_magnitude_and_shape", function() {
    scatter(full$magnitude_fold_difference, full$spectral_angle_deg,
            "Vector magnitude ratio (larger / smaller)", "Spectral angle (degrees)")
  })
  invisible(normalizePath(output_dir))
}
