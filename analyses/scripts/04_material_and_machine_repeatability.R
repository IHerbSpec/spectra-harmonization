# Group repeat scans by machine, kit, and material to avoid treating kit shifts as scan noise.
source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")
data <- read_analysis_data()
info <- data$info
groups <- split(seq_len(nrow(info)), interaction(info$setup, info$kit, info$material, drop = TRUE))
dir.create(agreement_root, recursive = TRUE, showWarnings = FALSE)

# Pool within-kit residual sums of squares by setup/material and report the RMS band SD.
rows <- do.call(rbind, lapply(names(data$x), function(scale) {
  x <- data$x[[scale]]
  if (scale == "reflectance") x <- 100 * x
  parts <- do.call(rbind, lapply(groups, function(i) {
    z <- x[i, , drop = FALSE]
    data.frame(info[i[1], c("setup", "material")], n = length(i), df = length(i) - 1,
               ss = sum(sweep(z, 2, colMeans(z))^2))
  }))
  summed <- aggregate(cbind(n, df, ss) ~ setup + material, parts, sum)
  data.frame(summed[c("setup", "material", "n", "df")], scale = scale,
             rms_sd = sqrt(summed$ss / (ifelse(summed$df > 0, summed$df, NA) * ncol(x))))
}))
write.csv(rows, file.path(agreement_root, "04_material_and_machine_repeatability.csv"), row.names = FALSE, na = "")


# Draw one heatmap per scale with setup and material averages.
pdf(file.path(agreement_root, "04_material_and_machine_repeatability.pdf"), width = 13, height = 8)

tryCatch({
  for (scale in names(data$x)) {
    d <- rows[rows$scale == scale, ]
    setups <- rev(sort(unique(d$setup)))
    materials <- agreement_material_order(d$material)

    # Rows of z are materials (x-axis); columns are setups (y-axis).
    z <- matrix(NA_real_, length(materials), length(setups))
    z[cbind(match(d$material, materials), match(d$setup, setups))] <- d$rms_sd
    # Order the heatmap by its marginal averages.
    material_order <- order(rowMeans(z, na.rm = TRUE), na.last = TRUE)
    # image() draws the first setup at the bottom.
    setup_order <- rev(order(colMeans(z, na.rm = TRUE), na.last = TRUE))
    z <- z[material_order, setup_order, drop = FALSE]
    materials <- materials[material_order]
    setups <- setups[setup_order]

    material_avg <- rowMeans(z, na.rm = TRUE)
    setup_avg <- colMeans(z, na.rm = TRUE)
    display <- rbind(cbind(material_avg, z), c(NA_real_, setup_avg))

    x_labels <- c(materials, "Average")
    y_labels <- c("Average", setups)
    upper <- max(c(z, 1e-8), na.rm = TRUE)
    shade <- sqrt(display / upper)
    units <- if (scale == "vn") "unit-vector scale" else "reflectance pp"

    par(mar = c(7, 18, 3, 1))
    image(seq_along(x_labels), seq_along(y_labels), shade,
          axes = FALSE, col = hcl.colors(100, "YlGnBu", rev = TRUE),
          zlim = c(0, 1), xlab = "", ylab = "",
          main = paste(paste0(agreement_question(4), "\nMaterial and machine repeatability |"), units))
    abline(v = length(materials) + 0.5, h = 1.5, col = "grey35", lwd = 1.5)
    axis(1, seq_along(x_labels), x_labels, las = 2, cex.axis = 0.8)
    axis(2, seq_along(y_labels), y_labels, las = 2, cex.axis = 0.63)

    idx <- which(is.finite(display), arr.ind = TRUE)
    if (nrow(idx)) {
      summary_cell <- idx[, 1] == length(x_labels) | idx[, 2] == 1L
      text(idx[, 1], idx[, 2], formatC(display[idx], format = "g", digits = 2),
           cex = 0.64, font = ifelse(summary_cell, 2, 1),
           col = ifelse(shade[idx] > 0.7, "white", "black"))
    }
  }
}, finally = dev.off())