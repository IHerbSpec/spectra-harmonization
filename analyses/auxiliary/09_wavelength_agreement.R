# Plot selected pairs from the Step 08 wavelength-level CSV.
# Plot signed bias and cross-scan RMSE by wavelength for selected pairs.
plot_wavelength_agreement <- function(curves_csv, material, pairs,
                                      rmse_limit_pp = NULL, bias_limit_pp = NULL,
                                      output_stem = file.path(dirname(curves_csv),
                                        paste0("08_wavelength_agreement_",
                                               gsub("[^a-zA-Z0-9_-]", "_", material))),
                                      rmse_limit_vn = NULL, bias_limit_vn = NULL,
                                      figure_label = "Wavelength-level agreement",
                                      comparison_groups = NULL) {
  if (!is.character(material) || length(material) != 1L || is.na(material) || !nzchar(material)) {
    stop("Provide one material code.")
  }
  if (!is.list(pairs) || !length(pairs) ||
      !all(vapply(pairs, function(p) is.character(p) && length(p) == 2L &&
                  !anyNA(p) && all(nzchar(p)) && p[1] != p[2], logical(1)))) {
    stop("Provide pairs as list(c(\"setup A\", \"setup B\"), ...).")
  }
  d <- if (is.data.frame(curves_csv)) curves_csv else
    read.csv(curves_csv, check.names = FALSE, stringsAsFactors = FALSE)
  raw_cols <- c("bias_b_minus_a_pp", "cross_scan_pRMSE")
  vn_cols <- c("bias_b_minus_a_unit_vector", "cross_scan_rmse_unit_vector")
  vn <- all(vn_cols %in% names(d))
  if (vn && any(raw_cols %in% names(d))) stop("Wavelength CSV mixes reflectance and VN columns.")
  metrics <- if (vn) vn_cols else raw_cols
  bias_col <- metrics[1]
  rmse_col <- metrics[2]
  units <- if (vn) "unit-vector scale" else "pp"
  if (vn && (!is.null(rmse_limit_pp) || !is.null(bias_limit_pp))) {
    stop("Use rmse_limit_vn and bias_limit_vn for vector-normalized data.")
  }
  if (!vn && (!is.null(rmse_limit_vn) || !is.null(bias_limit_vn))) {
    stop("Use rmse_limit_pp and bias_limit_pp for reflectance data.")
  }
  rmse_limit <- if (vn) rmse_limit_vn else rmse_limit_pp
  bias_limit <- if (vn) bias_limit_vn else bias_limit_pp
  for (limit in list(rmse_limit, bias_limit)) {
    if (!is.null(limit) && (!is.numeric(limit) || length(limit) != 1L ||
                            !is.finite(limit) || limit <= 0)) {
      stop("Thresholds must be NULL or positive numbers in ", units, ".")
    }
  }
  required <- c("material", "setup_a", "setup_b", "wavelength_nm", metrics)
  if (!all(required %in% names(d))) stop("Use 08_pairwise_wavelength_curves.csv from Step 08.")
  d <- d[d$material %in% material, , drop = FALSE]
  if (!nrow(d)) stop("Material absent from the wavelength table: ", material)
  selected <- lapply(pairs, function(p) {
    forward <- d$setup_a == p[1] & d$setup_b == p[2]
    reverse <- d$setup_a == p[2] & d$setup_b == p[1]
    a <- d[forward | reverse, , drop = FALSE]
    if (!nrow(a)) stop("No curve for ", p[1], " and ", p[2], ". See setup_a and setup_b in the CSV.")
    if (anyDuplicated(a$wavelength_nm)) stop("Duplicate wavelength rows for the selected pair.")
    a[[bias_col]][a$setup_a == p[2]] <- -a[[bias_col]][a$setup_a == p[2]]
    a$setup_a <- p[1]
    a$setup_b <- p[2]
    a <- a[order(a$wavelength_nm), required, drop = FALSE]
    if (any(!is.finite(as.matrix(a[c("wavelength_nm", metrics)])))) stop("Nonfinite wavelength metrics.")
    a
  })
  pair_labels <- vapply(pairs, function(p) paste(p[2], "minus", p[1]), character(1))
  grouped <- !is.null(comparison_groups)
  if (!grouped) comparison_groups <- pair_labels
  if (!is.character(comparison_groups) || length(comparison_groups) != length(pairs) ||
      anyNA(comparison_groups) || any(!nzchar(comparison_groups))) {
    stop("Provide one nonempty comparison group per setup pair.")
  }
  labels <- sort(unique(comparison_groups))
  colors <- setNames(grDevices::hcl.colors(length(labels), "Dark 3"), labels)
  line_colors <- colors[comparison_groups]
  if (grouped) line_colors <- adjustcolor(line_colors, alpha.f = 0.48)
  for (i in seq_along(selected)) selected[[i]]$comparison <- comparison_groups[i]
  plot_data <- do.call(rbind, selected)
  plot_data$rmse_exceeds_limit <- if (is.null(rmse_limit)) NA else
    plot_data[[rmse_col]] > rmse_limit
  plot_data$bias_exceeds_limit <- if (is.null(bias_limit)) NA else
    abs(plot_data[[bias_col]]) > bias_limit
  plot_data[[if (vn) "rmse_limit_vn" else "rmse_limit_pp"]] <- if (is.null(rmse_limit)) NA_real_ else rmse_limit
  plot_data[[if (vn) "bias_limit_vn" else "bias_limit_pp"]] <- if (is.null(bias_limit)) NA_real_ else bias_limit

  dir.create(dirname(output_stem), recursive = TRUE, showWarnings = FALSE)
  write.csv(plot_data, paste0(output_stem, ".csv"), row.names = FALSE)
  draw <- function(device) {
    device()
    on.exit(dev.off())
    layout(rbind(c(1, 2), c(3, 3)), heights = c(4.1, legend_height))
    par(oma = c(0, 0, 3.5, 0), mar = c(3.9, 4.4, 1.8, 0.8),
        las = 1, bty = "l", mgp = c(2.7, 0.7, 0))
    span <- range(plot_data$wavelength_nm)
    panel <- function(column, label, ylim, limits, zero = FALSE) {
      plot(span, c(NA_real_, NA_real_), type = "n", ylim = ylim,
           xlab = "Wavelength (nm)", ylab = label)
      grid(col = "grey90")
      if (zero) abline(h = 0, col = "grey65")
      if (length(limits)) abline(h = limits, lty = 2, col = "#343434", lwd = 1.3)
      for (i in seq_along(selected)) {
        a <- selected[[i]]
        lines(a$wavelength_nm, a[[column]], col = line_colors[i], lwd = if (grouped) 0.85 else 2)
      }
    }
    panel(rmse_col, paste0("Cross-configuration RMSE (", units, ")"),
          range(c(0, 1e-10, plot_data[[rmse_col]], rmse_limit)), rmse_limit)
    lim <- max(c(1e-10, abs(plot_data[[bias_col]]), bias_limit))
    panel(bias_col, paste0("Signed mean bias (", units, ")"), c(-lim, lim),
          if (length(bias_limit)) c(-bias_limit, bias_limit), zero = TRUE)
    if (exists("agreement_question", mode = "function")) {
      mtext(agreement_question(8), outer = TRUE, side = 3, line = 2, font = 2)
    }
    mtext(paste(toupper(material), "|", figure_label), outer = TRUE,
          side = 3, line = 0.7, font = 2)
    par(mar = rep(0, 4))
    plot.new()
    legend("center", c(labels, threshold_label), col = c(colors, rep("#343434", length(threshold_label))),
           lty = c(rep(1, length(labels)), rep(2, length(threshold_label))), lwd = 2,
           bty = "n", cex = 0.75, ncol = legend_cols,
           title = if (grouped) "Instrument comparison (most common optic)" else NULL)
  }
  threshold_label <- c(
    if (length(rmse_limit)) sprintf("RMSE limit: %g (%s)", rmse_limit, units),
    if (length(bias_limit)) sprintf("Bias limits: +/- %g (%s)", bias_limit, units))
  legend_cols <- if (length(labels) > 10L) 3L else if (length(labels) > 5L) 2L else 1L
  legend_height <- max(0.65, 0.23 * ceiling(length(c(labels, threshold_label)) / legend_cols) + if (grouped) 0.42 else 0.15)
  height <- 4.6 + legend_height
  draw(function() pdf(paste0(output_stem, ".pdf"), 10.8, height, useDingbats = FALSE))
  if (capabilities("cairo")) {
    draw(function() png(paste0(output_stem, ".png"), 10.8, height, units = "in",
                        res = 300, type = "cairo"))
  }
  invisible(paste0(output_stem, ".pdf"))
}

# Use the exact configuration pair and model groups exported by Figure 02a.
plot_primary_wavelength_agreement <- function(agreement_dir, material = "pnt2",
                                              output_dir = file.path(agreement_dir, "08_primary"),
                                              ...) {
  read_output <- function(name, required) {
    path <- file.path(agreement_dir, paste0(name, ".csv"))
    if (!file.exists(path)) stop("Missing Step 08 output: ", path)
    d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    if (!all(required %in% names(d))) stop("Missing required columns in ", path)
    d
  }
  config_fields <- c("configuration_a", "configuration_b")
  pair_fields <- c("setup_a", "setup_b")
  primary <- read_output("08a_primary_instrument_agreement",
                         c("material", config_fields, "comparison"))
  repeat_cols <- c("repeat_only_pRMSE", "repeat_only_rmse_unit_vector")
  metrics <- read_output("08_pairwise_agreement",
                         c("material", "region", config_fields, pair_fields))
  repeat_col <- intersect(repeat_cols, names(metrics))
  if (length(repeat_col) != 1L) stop("Expected one Step 08 repeatability column.")
  curves <- read_output("08_pairwise_wavelength_curves", c("material", pair_fields))
  pair_key <- function(d, columns) {
    a <- d[[columns[1]]]
    b <- d[[columns[2]]]
    paste(pmin(a, b), pmax(a, b), sep = "\t")
  }
  all_files <- character()
  for (target in unique(material)) {
    groups <- primary[primary$material == target, , drop = FALSE]
    if (!nrow(groups)) stop("No Figure 02a comparisons for material: ", target)
    scan_pairs <- metrics[metrics$material == target & metrics$region == "full" &
                            is.finite(metrics[[repeat_col]]), , drop = FALSE]
    hit <- match(pair_key(scan_pairs, config_fields), pair_key(groups, config_fields))
    scan_pairs$comparison <- groups$comparison[hit]
    z <- scan_pairs[!is.na(scan_pairs$comparison), , drop = FALSE]
    if (!nrow(z)) stop("No eligible wavelength comparisons for ", target)
    if (all(c("model_a", "model_b") %in% names(z))) {
      reverse <- z$model_a > z$model_b
      earlier <- z$setup_a[reverse]
      z$setup_a[reverse] <- z$setup_b[reverse]
      z$setup_b[reverse] <- earlier
    }
    pairs <- lapply(seq_len(nrow(z)), function(j) unname(unlist(z[j, pair_fields])))
    selected <- curves[curves$material == target &
                         pair_key(curves, pair_fields) %in% pair_key(z, pair_fields),
                       , drop = FALSE]
    stem <- paste0("08_", gsub("[^a-zA-Z0-9_-]", "_", target), "_all_primary_comparisons")
    all_files <- c(all_files, plot_wavelength_agreement(
      selected, target, pairs, output_stem = file.path(output_dir, stem),
      figure_label = sprintf("Primary instrument agreement (%d setup pairs)", nrow(z)),
      comparison_groups = z$comparison, ...))
  }
  invisible(all_files)
}
