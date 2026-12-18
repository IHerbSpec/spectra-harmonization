# Plot one mean spectrum per retained dataset and material on both scales.
plot_preprocessed_mean_spectra <- function(
    data = read_analysis_data(),
    path = file.path(qc_root, "03_mean_spectra_by_instrument.pdf"),
    materials = c("tvk", "pnt2", "fab2", "magmac-ad", "phymac-ad")) {

  # Select the most common retained optic and group scans by dataset and material.
  info <- data$info
  rows <- which(data$primary & info$material %in% materials)
  if (!length(rows)) stop("No processed scans match the figure materials.")
  groups <- split(rows, interaction(info$setup[rows], info$material[rows], drop = TRUE))
  meta <- info[vapply(groups, function(i) i[1], integer(1)), ]
  means <- lapply(data$x, function(x) {
    do.call(rbind, lapply(groups, function(i) colMeans(x[i, , drop = FALSE])))
  })

  # Give each instrument model one color and count the datasets shown.
  models <- sort(unique(meta$model))
  palette <- setNames(instrument_color(models), models)
  n <- vapply(models, function(model) {
    length(unique(meta$setup[meta$model == model]))
  }, integer(1))

  # Draw reflectance above vector normalization with one column per material.
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  pdf(path, width = 17, height = 7.5, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  k <- length(materials)
  legend_panel <- 2L * k + 1L
  layout(rbind(c(seq_len(k), legend_panel), c(k + seq_len(k), legend_panel)),
         widths = c(rep(1, k), 1.3))
  par(oma = c(0.3, 1.4, 4, 0.3), mgp = c(2.2, 0.7, 0), tcl = -0.25)

  for (scale in c("reflectance", "vn")) {
    for (material in materials) {
      i <- which(meta$material == material)
      z <- means[[scale]][i, , drop = FALSE]
      par(mar = c(3.5, 3.7, 2.2, 0.7))
      plot(NA_real_, xlim = range(workflow_bands),
           ylim = if (length(i)) range(z) else c(0, 1),
           main = toupper(material), xlab = "Wavelength (nm)",
           ylab = if (scale == "vn") "Unit-vector amplitude" else "Reflectance (fraction)",
           las = 1, cex.lab = 0.8, cex.axis = 0.78)
      if (material == materials[1]) {
        mtext(if (scale == "vn") "Vector normalized (L2)" else "Reflectance",
              side = 2, line = 4.1, font = 2, cex = 0.88)
      }
      if (length(i)) {
        matlines(workflow_bands, t(z), lty = 1, lwd = 1.1,
                 col = unname(palette[meta$model[i]]))
      } else {
        text(mean(workflow_bands), 0.5, "No retained data", cex = 0.75)
      }
    }
  }

  # Use one shared legend for both rows.
  par(mar = rep(0, 4))
  plot.new()
  legend("center", sprintf("%s (N=%d)", models, n), col = palette,
         lty = 1, lwd = 1.5, bty = "n", cex = 0.8, y.intersp = 1.35,
         title = "Instrument model")
  mtext("Mean spectra by instrument model", side = 3, outer = TRUE,
        line = 2.5, font = 2, cex = 1.2)
  mtext("One line per dataset | Most common retained optic for each model",
        side = 3, outer = TRUE, line = 1.0, cex = 0.88)

  message("Wrote ", path)
  invisible(path)
}
